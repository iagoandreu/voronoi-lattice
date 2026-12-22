"""Lattice engine. Runs OUTSIDE Fusion, in a CPython with numpy, scipy,
trimesh and pyvista (py -3.10 on this machine):

    py -3.10 vl_engine.py job.json out.json

Everything is millimetres. vl_core converts to and from Fusion's centimetres.

Two stages, so the dialog can preview the cheap one:

  graph   strut centrelines. A VOLUME lattice is the 3D Voronoi diagram of
          Lloyd-relaxed seeds, clipped to the region; its skin struts (optional)
          are the same seeds' Voronoi diagram restricted to the surface, so they
          meet the clipped edges where those leave the volume. A SURFACE lattice
          is the restricted Voronoi diagram of seeds placed on the surface.
          Placement offsets every strut-centre point along the outward normal by
          -r (flush), 0 (middle) or +r (external).
  mesh    a watertight triangle mesh of the struts: a distance field to the
          centrelines sampled on a voxel grid, slab by slab, contoured by VTK's
          flying edges, Taubin-smoothed, decimated to the triangle budget.

The cell size comes from vl_plan, then is corrected against the length and
junction count of the graph actually built, until the predicted porosity is
within 1 % of the target. The porosity reported at the end is MEASURED from the
mesh volume, never the target echoed back.

The restricted Voronoi diagram: the surface is subdivided finer than the cells,
every vertex is labelled with its nearest seed, and each triangle edge whose two
ends disagree is cut where it crosses the bisector of the two seeds - exact,
because |x - si|^2 - |x - sj|^2 is linear in x. Triangles with three labels hold
a junction, solved in the triangle's plane. The label boundaries become polylines,
simplified by Douglas-Peucker. For seeds on a SURFACE only seeds facing the same
way count, so a thin wall's two sides do not steal each other's cells.
"""

import hashlib
import itertools
import json
import math
import os
import sys
import time
import traceback

import numpy as np
from scipy.spatial import Voronoi, cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import vl_plan as P                                           # noqa: E402
import vl_form as FORM                                        # noqa: E402

GRAPH_VERSION = 4


class LatticeError(RuntimeError):
    pass


# --------------------------------------------------------------------------- #
# the region
# --------------------------------------------------------------------------- #

def weld(V, F, tol):
    """Merge vertices closer than tol. Fusion tessellates face by face, so a
    selection of faces arrives with every seam vertex duplicated."""
    pairs = cKDTree(V).query_pairs(tol, output_type='ndarray')
    n = len(V)
    if len(pairs):
        g = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])),
                       shape=(n, n))
        _, comp = connected_components(g, directed=False)
    else:
        comp = np.arange(n)
    _, first, inv = np.unique(comp, return_index=True, return_inverse=True)
    V2 = V[first]
    F2 = inv.reshape(-1)[F]
    keep = (F2[:, 0] != F2[:, 1]) & (F2[:, 1] != F2[:, 2]) & (F2[:, 0] != F2[:, 2])
    return V2, F2[keep]


def tri_normals(V, F):
    n = np.cross(V[F[:, 1]] - V[F[:, 0]], V[F[:, 2]] - V[F[:, 0]])
    a = np.linalg.norm(n, axis=1)
    return n / np.maximum(a, 1e-30)[:, None], 0.5 * a


def vertex_normals(V, F):
    n = np.cross(V[F[:, 1]] - V[F[:, 0]], V[F[:, 2]] - V[F[:, 0]])
    vn = np.zeros_like(V)
    for k in range(3):
        np.add.at(vn, F[:, k], n)
    return vn / np.maximum(np.linalg.norm(vn, axis=1), 1e-30)[:, None]


def boundary_edges(F):
    e = np.sort(np.vstack([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]]), axis=1)
    u, c = np.unique(e, axis=0, return_counts=True)
    return u[c == 1]


def prepare(V, F, N, closed):
    """Weld, orient, measure. Orientation matters: placement offsets along the
    OUTWARD normal. A closed region is made to enclose positive volume; an open
    one follows the normals Fusion supplied (the face normals), by majority."""
    import trimesh
    diag = float(np.linalg.norm(V.max(0) - V.min(0)))
    V, F = weld(V, F, max(diag * 1e-7, 1e-6))
    m = trimesh.Trimesh(V, F, process=False)
    trimesh.repair.fix_winding(m)
    V, F = np.asarray(m.vertices), np.asarray(m.faces)
    open_edges = len(boundary_edges(F))
    if closed:
        if open_edges:
            raise LatticeError('the region was reported closed but its mesh has '
                               '%d open edges' % open_edges)
        if m.volume < 0:
            F = F[:, ::-1]
    elif N is not None:
        Vn_given = N
        tn, _ = tri_normals(V, F)
        # the supplied normals belong to the UNWELDED vertices; match by position
        _, idx = cKDTree(Vn_given[:, :3]).query(V[F].mean(1))
        agree = np.einsum('ij,ij->i', tn, Vn_given[idx, 3:])
        if np.sum(agree < 0) > np.sum(agree > 0):
            F = F[:, ::-1]
    tn, ta = tri_normals(V, F)
    vol = 0.0
    if closed:
        vol = float(np.einsum('ij,ij->i', V[F[:, 0]],
                              np.cross(V[F[:, 1]], V[F[:, 2]])).sum() / 6.0)
    return {'V': V, 'F': F, 'area': float(ta.sum()), 'volume': vol,
            'open_edges': open_edges, 'closed': bool(closed), 'diag': diag}


class SignedDistance:
    """Signed distance to a closed triangle mesh, negative inside. VTK's
    vtkImplicitPolyDataDistance, evaluated over an array in one call."""

    def __init__(self, V, F):
        import vtk
        from vtk.util import numpy_support as ns
        self._ns = ns
        self._vtk = vtk
        pts = vtk.vtkPoints()
        pts.SetData(ns.numpy_to_vtk(np.ascontiguousarray(V, dtype=np.float64),
                                    deep=True))
        cells = vtk.vtkCellArray()
        flat = np.hstack([np.full((len(F), 1), 3, np.int64),
                          F.astype(np.int64)]).ravel()
        cells.SetCells(len(F), ns.numpy_to_vtkIdTypeArray(flat, deep=True))
        poly = vtk.vtkPolyData()
        poly.SetPoints(pts)
        poly.SetPolys(cells)
        self._poly = poly
        self._f = vtk.vtkImplicitPolyDataDistance()
        self._f.SetInput(poly)

    def __call__(self, X):
        X = np.ascontiguousarray(X, dtype=np.float64)
        if len(X) == 0:
            return np.zeros(0)
        out = self._vtk.vtkDoubleArray()
        out.SetNumberOfTuples(len(X))
        self._f.FunctionValue(self._ns.numpy_to_vtk(X, deep=True), out)
        return self._ns.vtk_to_numpy(out).copy()


def refine(V, F, max_edge, max_iter=12):
    """Split every edge longer than max_edge at its midpoint until none is left.

    CONFORMING: each edge is split once and both its triangles use that one
    midpoint (1, 2 or 3 split edges per triangle -> 2, 3 or 4 triangles). trimesh's
    subdivide_to_size refines triangle by triangle and returns a soup, so where
    one triangle was split and its neighbour was not, a crack opened - on an open
    STL surface every crack was taken for a border and got a border strut
    (on a clinical test case: 17000 border struts, porosity stuck at 72 % for
    any cell size)."""
    V = np.asarray(V, float)
    F = np.asarray(F, np.int64)
    if max_edge <= 0:
        return V, F
    for _ in range(max_iter):
        E = np.sort(np.stack([F[:, [0, 1]], F[:, [1, 2]], F[:, [2, 0]]], 1), axis=2)
        uE, inv = np.unique(E.reshape(-1, 2), axis=0, return_inverse=True)
        inv = inv.reshape(-1, 3)
        long_ = np.linalg.norm(V[uE[:, 0]] - V[uE[:, 1]], axis=1) > max_edge
        if not long_.any():
            break
        mid = np.full(len(uE), -1, np.int64)
        mid[long_] = len(V) + np.arange(long_.sum())
        V = np.vstack([V, 0.5 * (V[uE[long_, 0]] + V[uE[long_, 1]])])
        M = mid[inv]                                  # midpoint of edge k (v_k, v_k+1)
        S = M >= 0
        ns = S.sum(1)
        out = [F[ns == 0]]
        # one split edge: rotate it to position 0
        f1 = np.nonzero(ns == 1)[0]
        if len(f1):
            k = np.argmax(S[f1], 1)
            r = (np.arange(3)[None, :] + k[:, None]) % 3
            v = F[f1[:, None], r]
            m0 = M[f1, k]
            out += [np.stack([v[:, 0], m0, v[:, 2]], 1), np.stack([m0, v[:, 1], v[:, 2]], 1)]
        # two split edges: rotate so edges 0 and 1 are split, 2 is not
        f2 = np.nonzero(ns == 2)[0]
        if len(f2):
            k = (np.argmin(S[f2], 1) + 1) % 3          # the edge after the unsplit one
            r = (np.arange(3)[None, :] + k[:, None]) % 3
            v = F[f2[:, None], r]
            m0, m1 = M[f2, k], M[f2, (k + 1) % 3]
            out += [np.stack([m0, v[:, 1], m1], 1), np.stack([v[:, 0], m0, m1], 1),
                    np.stack([v[:, 0], m1, v[:, 2]], 1)]
        f3 = np.nonzero(ns == 3)[0]
        if len(f3):
            v, m = F[f3], M[f3]
            out += [np.stack([v[:, 0], m[:, 0], m[:, 2]], 1),
                    np.stack([m[:, 0], v[:, 1], m[:, 1]], 1),
                    np.stack([m[:, 2], m[:, 1], v[:, 2]], 1), m]
        F = np.vstack(out)
    return V, F


# --------------------------------------------------------------------------- #
# region remeshing
# --------------------------------------------------------------------------- #

REMESH_MAX_EDGE_MM = 5.0       # the user's threshold: a CAD tessellation edge past it
REMESH_SLIVER_ASPECT = 10.0    # longest edge / shortest altitude
REMESH_SLIVER_AREA = 0.05      # fraction of the area in slivers that triggers it
REMESH_MAX_TRIS = 600_000      # the target edge grows so the remesh stays below this
REMESH_MODES = ('auto', 'always', 'off')


def region_quality(V, F):
    """Longest edge, and the share of the area in sliver triangles. A CAD body
    tessellated by Fusion is long thin fans across every flat face: edges of
    tens of mm and aspect ratios in the hundreds."""
    e = np.stack([np.linalg.norm(V[F[:, i]] - V[F[:, (i + 1) % 3]], axis=1)
                  for i in range(3)], 1)
    _tn, ta = tri_normals(V, F)
    lmax = e.max(1)
    alt = 2.0 * ta / np.maximum(lmax, 1e-12)
    aspect = lmax / np.maximum(alt, 1e-12)
    area = max(float(ta.sum()), 1e-12)
    return {'max_edge_mm': float(e.max()), 'mean_edge_mm': float(e.mean()),
            'sliver_area': float(ta[aspect > REMESH_SLIVER_ASPECT].sum() / area),
            'triangles': int(len(F))}


def remesh_target(job, R):
    """The edge length the region is remeshed to: the user's, or half a cell
    and never over 5 mm, raised if the region would pass REMESH_MAX_TRIS."""
    want = float(job.get('remesh_edge') or 0.0)
    if want <= 0:
        d = float(job['thickness'])
        try:
            s = (float(job['cell']) if job.get('define', 'porosity') == 'cell'
                 else P.cell_for(job['kind'], float(job['porosity']), d,
                                 job.get('cell_type', 'voronoi')))
        except P.PlanError:
            s = 4.0 * d
        want = min(REMESH_MAX_EDGE_MM, 0.5 * s)
    # an equilateral mesh of edge L has about 2.3 * area / L^2 triangles
    floor = math.sqrt(2.3 * R['area'] / REMESH_MAX_TRIS)
    return max(want, floor)


def remesh_region(V, F, closed, target):
    """Isotropic remesh with MeshLab: edges near `target`, CAD edges (dihedral
    over 30 deg) kept as features, vertices reprojected onto the original. It is
    accepted only if it stays closed (a closed region) and keeps the volume within
    0.5 % / the area within 1 %; otherwise the exact midpoint subdivision is used,
    which bounds the edges but leaves the slivers. Returns V, F, method."""
    import pymeshlab
    ms = pymeshlab.MeshSet()
    ms.add_mesh(pymeshlab.Mesh(np.ascontiguousarray(V, np.float64),
                               np.ascontiguousarray(F, np.int32)))
    try:
        ms.meshing_isotropic_explicit_remeshing(
            iterations=6, targetlen=pymeshlab.PureValue(target),
            featuredeg=30.0, checksurfdist=True,
            maxsurfdist=pymeshlab.PureValue(0.02 * target),
            reprojectflag=True)
        m = ms.current_mesh()
        V2 = m.vertex_matrix().astype(np.float64)
        F2 = m.face_matrix().astype(np.int64)
    except pymeshlab.PyMeshLabException:
        V2 = F2 = None
    if V2 is not None and len(F2):
        _t0, a0 = tri_normals(V, F)
        _t1, a1 = tri_normals(V2, F2)
        ok = abs(a1.sum() - a0.sum()) <= 0.01 * a0.sum()
        if closed:
            vol = lambda X, T: float(np.einsum('ij,ij->i', X[T[:, 0]],
                                               np.cross(X[T[:, 1]], X[T[:, 2]])).sum() / 6.0)
            v0, v1 = vol(V, F), vol(V2, F2)
            ok = ok and not len(boundary_edges(F2)) and abs(v1 - v0) <= 0.005 * abs(v0)
        if ok:
            return V2, F2, 'isotropic'
    V3, F3 = refine(V, F, target)
    return V3, F3, 'subdivided'


def maybe_remesh(job, R, log=None):
    """Remesh the region when its tessellation would distort the lattice (mode
    'auto'), always, or never. Returns the (possibly new) region and a report."""
    mode = job.get('remesh', 'auto')
    q = region_quality(R['V'], R['F'])
    target = remesh_target(job, R)
    rep_ = {'mode': mode, 'before': q, 'target_edge_mm': target, 'done': False}
    need = (q['max_edge_mm'] > min(REMESH_MAX_EDGE_MM, 2.0 * target)
            or q['sliver_area'] > REMESH_SLIVER_AREA)
    rep_['needed'] = bool(need)
    if mode == 'off' or (mode == 'auto' and not need):
        return R, rep_
    if log:
        log('Remeshing the region to %.2f mm edges' % target)
    V2, F2, how = remesh_region(R['V'], R['F'], R['closed'], target)
    R2 = prepare(V2, F2, None, R['closed'])
    rep_.update({'done': True, 'method': how, 'after': region_quality(R2['V'], R2['F'])})
    if R['closed'] and R['volume']:
        rep_['volume_change'] = R2['volume'] / R['volume'] - 1.0
    rep_['area_change'] = R2['area'] / R['area'] - 1.0
    return R2, rep_


# --------------------------------------------------------------------------- #
# seeds
# --------------------------------------------------------------------------- #

def surface_samples(V, F, Vn, M, rng):
    _, A = tri_normals(V, F)
    tid = rng.choice(len(F), int(M), p=A / A.sum())
    u, v = rng.random((2, int(M)))
    flip = u + v > 1.0
    u[flip], v[flip] = 1.0 - u[flip], 1.0 - v[flip]
    w = np.stack([1.0 - u - v, u, v], 1)
    T = F[tid]
    X = np.einsum('mk,mkj->mj', w, V[T])
    N = np.einsum('mk,mkj->mj', w, Vn[T])
    N /= np.maximum(np.linalg.norm(N, axis=1), 1e-30)[:, None]
    return X, N


def nearest_seed(X, seeds, Xn=None, Sn=None):
    """Index of the nearest seed; with normals, the nearest one FACING the same
    way, so a thin wall's other side is never chosen."""
    tree = cKDTree(seeds)
    if Xn is None or len(seeds) == 1:
        _, lab = tree.query(X, workers=-1)
        return lab
    k = min(8, len(seeds))
    _, idx = tree.query(X, k=k, workers=-1)
    ok = np.einsum('nkj,nj->nk', Sn[idx], Xn) > 0.0
    first = np.where(ok.any(1), ok.argmax(1), 0)
    return idx[np.arange(len(X)), first]


def lloyd(seeds, X, iters, Xn=None, Sn=None):
    """Move each seed to the centroid of the samples nearest to it, then snap it
    onto the nearest of those samples - which keeps a seed on the surface, and
    inside a non-convex volume, where the bare centroid might not be."""
    for _ in range(int(iters)):
        lab = nearest_seed(X, seeds, Xn, Sn)
        cnt = np.bincount(lab, minlength=len(seeds)).astype(float)
        live = cnt > 0
        c = np.zeros_like(seeds)
        for k in range(3):
            c[:, k] = np.bincount(lab, weights=X[:, k], minlength=len(seeds))
        c[live] /= cnt[live, None]
        c[~live] = seeds[~live]
        _, near = cKDTree(X).query(c, workers=-1)
        seeds = X[near]
        if Sn is not None:
            Sn = Xn[near]
    return seeds, Sn


def volume_samples(phi, lo, hi, M, rng):
    out = []
    got = 0
    for _ in range(60):
        X = lo + (hi - lo) * rng.random((max(int(M), 20000), 3))
        X = X[phi(X) < 0.0]
        out.append(X)
        got += len(X)
        if got >= M:
            break
    X = np.vstack(out)[:int(M)]
    if len(X) < 8:
        raise LatticeError('the region is too thin for this placement - nothing '
                           'is left inside it once the struts are kept off the '
                           'surface')
    return X


# --------------------------------------------------------------------------- #
# polylines
# --------------------------------------------------------------------------- #

def douglas_peucker(Pts, tol):
    n = len(Pts)
    if n <= 2:
        return np.arange(n)
    keep = np.zeros(n, bool)
    keep[0] = keep[-1] = True
    stack = [(0, n - 1)]
    while stack:
        i, j = stack.pop()
        if j <= i + 1:
            continue
        a, ab = Pts[i], Pts[j] - Pts[i]
        L2 = float(ab @ ab)
        seg = Pts[i + 1:j] - a
        if L2 < 1e-24:
            dist = np.linalg.norm(seg, axis=1)
        else:
            t = np.clip(seg @ ab / L2, 0.0, 1.0)
            dist = np.linalg.norm(seg - t[:, None] * ab, axis=1)
        k = int(np.argmax(dist))
        if dist[k] > tol:
            m = i + 1 + k
            keep[m] = True
            stack.append((i, m))
            stack.append((m, j))
    return np.nonzero(keep)[0]


def chains(n_nodes, E):
    """Split a graph into maximal paths between nodes whose degree is not 2;
    leftover cycles come out as closed chains (first node repeated last)."""
    adj = [[] for _ in range(n_nodes)]
    for k, (a, b) in enumerate(E):
        adj[a].append((b, k))
        adj[b].append((a, k))
    deg = np.array([len(x) for x in adj])
    used = np.zeros(len(E), bool)
    out = []

    def walk(start, nxt, k):
        path = [start, nxt]
        used[k] = True
        prev = start
        cur = nxt
        while deg[cur] == 2:
            (n1, k1), (n2, k2) = adj[cur]
            if not used[k1]:
                step, kk = n1, k1
            elif not used[k2]:
                step, kk = n2, k2
            else:
                break
            used[kk] = True
            path.append(step)
            prev, cur = cur, step
        return path

    for v in range(n_nodes):
        if deg[v] != 2:
            for nb, k in adj[v]:
                if not used[k]:
                    out.append(walk(v, nb, k))
    for k in range(len(E)):
        if not used[k]:
            a, b = E[k]
            out.append(walk(a, b, k))
    return out, deg


def polyline_segments(X, Nrm, paths, tol, shift):
    """Simplify each path, offset its points along the normal, return segments."""
    A, B = [], []
    Y = X + shift * Nrm
    for p in paths:
        p = np.asarray(p)
        closed = len(p) > 2 and p[0] == p[-1]
        if closed:
            half = len(p) // 2
            parts = [p[:half + 1], p[half:]]
        else:
            parts = [p]
        for q in parts:
            kept = q[douglas_peucker(X[q], tol)]
            A.append(Y[kept[:-1]])
            B.append(Y[kept[1:]])
    if not A:
        return np.zeros((0, 3)), np.zeros((0, 3))
    return np.vstack(A), np.vstack(B)


# --------------------------------------------------------------------------- #
# restricted Voronoi diagram on a triangle mesh
# --------------------------------------------------------------------------- #

def restricted_network(V, F, Vn, seeds, lab):
    """Nodes (positions, normals, is_junction) and edges of the label boundaries."""
    nV = len(V)
    la = lab[F]
    ea = F[:, [0, 1, 2]]
    eb = F[:, [1, 2, 0]]
    cross = la[:, [0, 1, 2]] != la[:, [1, 2, 0]]
    t_idx, e_idx = np.nonzero(cross)
    if len(t_idx) == 0:
        return (np.zeros((0, 3)), np.zeros((0, 3)), np.zeros(0, bool),
                np.zeros((0, 2), int), np.zeros(0, np.int64))
    a = ea[t_idx, e_idx]
    b = eb[t_idx, e_idx]
    key = np.minimum(a, b).astype(np.int64) * nV + np.maximum(a, b)
    ukey, inv = np.unique(key, return_inverse=True)
    ua, ub = ukey // nV, ukey % nV
    si, sj = seeds[lab[ua]], seeds[lab[ub]]
    Va, Vb = V[ua], V[ub]

    def f(x):
        return np.einsum('ij,ij->i', x - si, x - si) - np.einsum('ij,ij->i', x - sj, x - sj)

    fa, fb = f(Va), f(Vb)
    den = fa - fb
    t = np.where(np.abs(den) > 1e-30, fa / np.where(den == 0, 1, den), 0.5)
    t = np.clip(t, 0.0, 1.0)[:, None]
    X = Va + t * (Vb - Va)
    Nn = Vn[ua] + t * (Vn[ub] - Vn[ua])
    node = np.full(cross.shape, -1, np.int64)
    node[t_idx, e_idx] = inv.reshape(-1)

    ncross = cross.sum(1)
    two = np.nonzero(ncross == 2)[0]
    E2 = np.sort(node[two], axis=1)[:, 1:]          # the two non -1 entries

    three = np.nonzero(ncross == 3)[0]
    nj = len(three)
    T = F[three]
    s0, s1, s2 = seeds[la[three, 0]], seeds[la[three, 1]], seeds[la[three, 2]]
    tn, _ = tri_normals(V, T) if nj else (np.zeros((0, 3)), None)
    M = np.stack([2.0 * (s1 - s0), 2.0 * (s2 - s0), tn], 1)
    rhs = np.stack([np.einsum('ij,ij->i', s1, s1) - np.einsum('ij,ij->i', s0, s0),
                    np.einsum('ij,ij->i', s2, s2) - np.einsum('ij,ij->i', s0, s0),
                    np.einsum('ij,ij->i', tn, V[T[:, 0]])], 1)
    fallback = X[node[three]].mean(1) if nj else np.zeros((0, 3))
    J = fallback.copy()
    if nj:
        det = np.linalg.det(M)
        good = np.abs(det) > 1e-12 * np.maximum(1.0, np.abs(M).max((1, 2)) ** 3)
        if good.any():
            J[good] = np.linalg.solve(M[good], rhs[good][..., None])[..., 0]
        cen = V[T].mean(1)
        span = np.linalg.norm(V[T] - cen[:, None], axis=2).max(1)
        far = np.linalg.norm(J - cen, axis=1) > 1.5 * span
        J[far] = fallback[far]
    Jn = Vn[T].mean(1) if nj else np.zeros((0, 3))
    base = len(X)
    jid = base + np.arange(nj)
    E3 = np.vstack([np.stack([jid, node[three, k]], 1) for k in range(3)]) if nj \
        else np.zeros((0, 2), np.int64)
    Xall = np.vstack([X, J])
    Nall = np.vstack([Nn, Jn])
    Nall /= np.maximum(np.linalg.norm(Nall, axis=1), 1e-30)[:, None]
    is_j = np.zeros(len(Xall), bool)
    is_j[base:] = True
    E = np.vstack([E2, E3]).astype(np.int64)
    return Xall, Nall, is_j, E, ukey


def grid_network(V, F, Vn, s, center):
    """The cubic counterpart of restricted_network: the surface cut by the
    planes of a grid of pitch s through center. A vertex is labelled by its
    grid cell; an edge between two cells crosses the plane between them, and a
    triangle touching three cells is pierced by a grid line - a junction."""
    nV = len(V)
    ijk = np.floor((V - center) / s).astype(np.int64)
    m0 = ijk.min(0)
    span = ijk.max(0) - m0 + 1
    lab = ((ijk[:, 0] - m0[0]) * span[1] + (ijk[:, 1] - m0[1])) * span[2] + (ijk[:, 2] - m0[2])
    la = lab[F]
    ea = F[:, [0, 1, 2]]
    eb = F[:, [1, 2, 0]]
    cross = la[:, [0, 1, 2]] != la[:, [1, 2, 0]]
    t_idx, e_idx = np.nonzero(cross)
    if len(t_idx) == 0:
        return (np.zeros((0, 3)), np.zeros((0, 3)), np.zeros(0, bool),
                np.zeros((0, 2), int), np.zeros(0, np.int64))
    a = ea[t_idx, e_idx]
    b = eb[t_idx, e_idx]
    key = np.minimum(a, b).astype(np.int64) * nV + np.maximum(a, b)
    ukey, inv = np.unique(key, return_inverse=True)
    ua, ub = ukey // nV, ukey % nV
    ia, ib = ijk[ua], ijk[ub]
    r = np.arange(len(ua))
    k = np.argmax(ia != ib, axis=1)
    plane = center[k] + s * np.maximum(ia[r, k], ib[r, k])
    va, vb = V[ua, k], V[ub, k]
    den = vb - va
    t = np.where(np.abs(den) > 1e-30, (plane - va) / np.where(den == 0, 1, den), 0.5)
    t = np.clip(t, 0.0, 1.0)[:, None]
    X = V[ua] + t * (V[ub] - V[ua])
    Nn = Vn[ua] + t * (Vn[ub] - Vn[ua])
    node = np.full(cross.shape, -1, np.int64)
    node[t_idx, e_idx] = inv.reshape(-1)

    ncross = cross.sum(1)
    two = np.nonzero(ncross == 2)[0]
    E2 = np.sort(node[two], axis=1)[:, 1:]

    three = np.nonzero(ncross == 3)[0]
    nj = len(three)
    T = F[three]
    J = X[node[three]].mean(1) if nj else np.zeros((0, 3))
    if nj:
        # the grid line: the two axes along which the three cells differ
        c3 = ijk[T]
        varies = c3.max(1) != c3.min(1)
        two_ax = varies.sum(1) == 2
        if two_ax.any():
            tn, _ = tri_normals(V, T[two_ax])
            ax = np.argsort(~varies[two_ax], axis=1, kind='stable')[:, :2]
            rr = np.arange(len(ax))
            M = np.zeros((len(ax), 3, 3))
            M[rr, 0, ax[:, 0]] = 1.0
            M[rr, 1, ax[:, 1]] = 1.0
            M[:, 2] = tn
            cmax = c3[two_ax].max(1)
            rhs = np.stack([center[ax[:, 0]] + s * cmax[rr, ax[:, 0]],
                            center[ax[:, 1]] + s * cmax[rr, ax[:, 1]],
                            np.einsum('ij,ij->i', tn, V[T[two_ax, 0]])], 1)
            det = np.linalg.det(M)
            good = np.abs(det) > 1e-9
            Jt = J[two_ax]
            if good.any():
                Jt[good] = np.linalg.solve(M[good], rhs[good][..., None])[..., 0]
            J[two_ax] = Jt
        cen = V[T].mean(1)
        span_t = np.linalg.norm(V[T] - cen[:, None], axis=2).max(1)
        far = np.linalg.norm(J - cen, axis=1) > 1.5 * span_t
        J[far] = X[node[three]].mean(1)[far]
    Jn = Vn[T].mean(1) if nj else np.zeros((0, 3))
    base = len(X)
    jid = base + np.arange(nj)
    E3 = np.vstack([np.stack([jid, node[three, q]], 1) for q in range(3)]) if nj \
        else np.zeros((0, 2), np.int64)
    Xall = np.vstack([X, J])
    Nall = np.vstack([Nn, Jn])
    Nall /= np.maximum(np.linalg.norm(Nall, axis=1), 1e-30)[:, None]
    is_j = np.zeros(len(Xall), bool)
    is_j[base:] = True
    E = np.vstack([E2, E3]).astype(np.int64)
    return Xall, Nall, is_j, E, ukey


def cubic_edges(lo, hi, s, center):
    """Nodes and edges of a cubic grid of pitch s through center, one pitch
    beyond [lo, hi] on every side so every edge that matters is whole."""
    axes = []
    for k in range(3):
        i0 = int(math.floor((lo[k] - center[k]) / s)) - 1
        i1 = int(math.ceil((hi[k] - center[k]) / s)) + 1
        axes.append(center[k] + s * np.arange(i0, i1 + 1))
    n = [len(a) for a in axes]
    nodes = np.stack(np.meshgrid(*axes, indexing='ij'), -1).reshape(-1, 3)
    idx = np.arange(len(nodes)).reshape(n)
    E = np.vstack([np.column_stack([idx[:-1].ravel(), idx[1:].ravel()]),
                   np.column_stack([idx[:, :-1].ravel(), idx[:, 1:].ravel()]),
                   np.column_stack([idx[:, :, :-1].ravel(), idx[:, :, 1:].ravel()])])
    return nodes, E


def _fcc_points():
    return [(0, 0, 0), (0, 2, 2), (2, 0, 2), (2, 2, 0)]


def unit_edges(cell_type):
    """The struts one cubic cell owns, as pairs of integer points in quarter
    cells (the cell is 0..4). Tiled and de-duplicated they give the lattice:
    every node sits on a quarter-cell point, so integer keys weld them exactly.
    Checked against the textbook cells (tests): strut length per cell and node
    valence - BCC 4 sqrt3 s, 8; FCC 6 sqrt2 s, 4 and 12; octet 12 sqrt2 s, 12;
    diamond 4 sqrt3 s, 4; Kelvin (truncated octahedra) 6 sqrt2 s, 4."""
    E = []
    if cell_type == 'bcc':
        E = [((2, 2, 2), c) for c in itertools.product((0, 4), repeat=3)]
    elif cell_type == 'fcc':
        # face diagonals, split at the face centre
        for ax in range(3):
            c = [2, 2, 2]
            c[ax] = 0
            for u, v in itertools.product((0, 4), repeat=2):
                q = [u, v]
                q.insert(ax, 0)
                E.append((tuple(c), tuple(q)))
    elif cell_type == 'octet':
        # every FCC point to its 12 nearest neighbours (s / sqrt2 away)
        nb = [p for p in itertools.product(range(-2, 7, 2), repeat=3) if sum(p) % 4 == 0]
        for a in _fcc_points():
            for b in nb:
                if sum((x - y) ** 2 for x, y in zip(a, b)) == 8:
                    E.append((a, b))
    elif cell_type == 'diamond':
        for a in _fcc_points():
            for dv in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)):
                E.append((a, tuple(x + y for x, y in zip(a, dv))))
    elif cell_type == 'kelvin':
        # truncated octahedra on the BCC points: vertices at the permutations
        # of (0, +-1, +-2) quarter cells, edges a quarter-cell diagonal long
        perms = set()
        for p in itertools.permutations((0, 1, 2)):
            for sg in itertools.product((1, -1), repeat=3):
                perms.add(tuple(g * x for g, x in zip(sg, p)))
        perms = sorted(perms)
        for c in ((0, 0, 0), (2, 2, 2)):
            vs = [tuple(x + y for x, y in zip(c, p)) for p in perms]
            for a, b in itertools.combinations(vs, 2):
                if sum((x - y) ** 2 for x, y in zip(a, b)) == 2:
                    E.append((a, b))
    else:
        raise LatticeError('no unit cell for %r' % cell_type)
    return np.array(E, np.int64)


def regular_edges(cell_type, lo, hi, s, center):
    """Nodes and edges of a regular lattice of cubic cells of side s with a cell
    corner at center, one cell beyond [lo, hi] on every side."""
    if cell_type == 'cubic':
        return cubic_edges(lo, hi, s, center)
    U = unit_edges(cell_type)
    rng = []
    for k in range(3):
        i0 = int(math.floor((lo[k] - center[k]) / s)) - 1
        i1 = int(math.ceil((hi[k] - center[k]) / s)) + 1
        rng.append(np.arange(i0, i1 + 1))
    off = np.stack(np.meshgrid(*rng, indexing='ij'), -1).reshape(-1, 3) * 4
    P = (U[None] + off[:, None, None]).reshape(-1, 3)
    keys, inv = np.unique(P, axis=0, return_inverse=True)
    E = np.sort(inv.reshape(-1, 2), axis=1)
    E = np.unique(E, axis=0)
    return center + keys * (0.25 * s), E


def lattice_frame(job, V):
    """Rows = the cubic grid's X, Y, Z in model space, and a grid node.

    No orient: the design axes, a node at the region's bbox centre. With an
    orient {point, dir, align, spin_deg}: the grid is turned so that the picked
    axis runs through opposite corners of the cells (align 'diagonal', the cell
    diagonal (1,1,1)/sqrt3 along it) or along a cell edge (align 'edge'), spun
    spin_deg about it, with a node on the axis line nearest the region."""
    center = 0.5 * (V.min(0) + V.max(0))
    o = job.get('orient')
    if not o:
        return np.eye(3), center
    a = np.asarray(o['dir'], float)
    a /= np.linalg.norm(a)
    p = np.asarray(o['point'], float)
    ref = np.array([0.0, 0.0, 1.0]) if abs(a[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    u = ref - (ref @ a) * a
    u /= np.linalg.norm(u)
    v = np.cross(a, u)
    th = math.radians(float(o.get('spin_deg', 0.0)))
    if o.get('align', 'diagonal') == 'edge':
        e1 = math.cos(th) * u + math.sin(th) * v
        axes = np.array([e1, np.cross(a, e1), a])
    else:
        c = math.sqrt(2.0 / 3.0)
        axes = np.array([a / math.sqrt(3.0) + c * (math.cos(th + k * 2 * math.pi / 3) * u
                                                   + math.sin(th + k * 2 * math.pi / 3) * v)
                         for k in range(3)])
    node = p + ((center - p) @ a) * a
    return axes, node


def border_segments(V, Vn, paths, ukey, X, Nn, tol, shift):
    """The border strut, THROUGH the points where the cell net meets the
    boundary: those are crossing nodes on boundary edges, so inserting them
    makes border and net share their end points exactly - a junction, not two
    loose ends side by side (which a mesh would fuse but a Form cannot)."""
    nV = len(V)
    A, B = [], []
    for path in paths:
        pts, nrm, forced = [], [], []
        for i in range(len(path) - 1):
            u, v = path[i], path[i + 1]
            pts.append(V[u])
            nrm.append(Vn[u])
            forced.append(False)
            key = min(u, v) * nV + max(u, v)
            j = int(np.searchsorted(ukey, key))
            if j < len(ukey) and ukey[j] == key:
                pts.append(X[j])
                nrm.append(Nn[j])
                forced.append(True)
        pts.append(V[path[-1]])
        nrm.append(Vn[path[-1]])
        forced.append(False)
        P_, N_ = np.asarray(pts), np.asarray(nrm)
        Y = P_ + shift * N_
        cut = [0] + [i for i, f in enumerate(forced) if f] + [len(pts) - 1]
        cut = sorted(set(cut))
        for i0, i1 in zip(cut[:-1], cut[1:]):
            idx = np.arange(i0, i1 + 1)
            kept = idx[douglas_peucker(P_[idx], tol)]
            A.append(Y[kept[:-1]])
            B.append(Y[kept[1:]])
    if not A:
        return np.zeros((0, 3)), np.zeros((0, 3))
    return np.vstack(A), np.vstack(B)


def border_paths(V, F):
    be = boundary_edges(F)
    if len(be) == 0:
        return []
    paths, _ = chains(len(V), be)
    return paths


# --------------------------------------------------------------------------- #
# 3D Voronoi, clipped
# --------------------------------------------------------------------------- #

def ghost_box(lo, hi, s):
    """A shell of points around the region, so every cell that matters is
    bounded and its vertices are finite."""
    pad = 2.0 * s
    a, b = lo - pad, hi + pad
    axes = [np.linspace(a[k], b[k], max(2, int(math.ceil((b[k] - a[k]) / s)) + 1))
            for k in range(3)]
    g = np.stack(np.meshgrid(*axes, indexing='ij'), -1).reshape(-1, 3)
    on = np.zeros(len(g), bool)
    for k in range(3):
        on |= np.isclose(g[:, k], a[k]) | np.isclose(g[:, k], b[k])
    return g[on]


def voronoi_edges(seeds, lo, hi, s):
    n = len(seeds)
    vor = Voronoi(np.vstack([seeds, ghost_box(lo, hi, s)]))
    rp = vor.ridge_points
    pairs = []
    for k, rv in enumerate(vor.ridge_vertices):
        if rp[k, 0] >= n and rp[k, 1] >= n:
            continue
        if -1 in rv:
            continue
        m = len(rv)
        for i in range(m):
            pairs.append((rv[i], rv[(i + 1) % m]))
    E = np.unique(np.sort(np.asarray(pairs, np.int64), axis=1), axis=0)
    return vor.vertices, E


def clip_edges(Vv, E, phi):
    """Keep the parts of the edges inside phi < 0; return segments and the
    indices (into the segment list) of ends that lie on the boundary."""
    used = np.unique(E)
    ph = np.full(len(Vv), np.inf)
    ph[used] = phi(Vv[used])
    ins = ph < 0.0
    a, b = E[:, 0], E[:, 1]
    both = ins[a] & ins[b]
    one = ins[a] ^ ins[b]
    A = [Vv[a[both]]]
    B = [Vv[b[both]]]
    pi = np.where(ins[a[one]], a[one], b[one])
    pe = np.where(ins[a[one]], b[one], a[one])
    Xi, Xe = Vv[pi], Vv[pe]
    lo_t, hi_t = np.zeros(len(pi)), np.ones(len(pi))
    for _ in range(16):
        mid = 0.5 * (lo_t + hi_t)
        inside = phi(Xi + mid[:, None] * (Xe - Xi)) < 0.0
        lo_t = np.where(inside, mid, lo_t)
        hi_t = np.where(inside, hi_t, mid)
    Xc = Xi + lo_t[:, None] * (Xe - Xi)
    A.append(Xi)
    B.append(Xc)
    A, B = np.vstack(A), np.vstack(B)
    ends = np.arange(int(both.sum()), len(A))           # B of these is on the skin
    return A, B, ends


# --------------------------------------------------------------------------- #
# the graph
# --------------------------------------------------------------------------- #

def prune(A, B, r, min_len):
    """Drop strut groups that touch nothing else and are shorter than min_len -
    a clipped edge's stub on a sharp corner, a sliver of a cell. Two struts are
    joined when their axes come within r of each other: fused, in the mesh."""
    L = np.linalg.norm(B - A, axis=1)
    if len(A) == 0:
        return A, B, 0
    step = max(0.5 * r, 1e-3)
    n = np.maximum(1, np.ceil(L / step).astype(int))
    sid = np.repeat(np.arange(len(A)), n + 1)
    off = np.concatenate([[0], np.cumsum(n + 1)[:-1]])
    t = (np.arange(len(sid)) - off[sid]) / n[sid]
    S = A[sid] + t[:, None] * (B - A)[sid]
    pairs = cKDTree(S).query_pairs(r, output_type='ndarray')
    if len(pairs):
        g = coo_matrix((np.ones(len(pairs)), (sid[pairs[:, 0]], sid[pairs[:, 1]])),
                       shape=(len(A), len(A)))
        nc, comp = connected_components(g, directed=False)
    else:
        nc, comp = len(A), np.arange(len(A))
    tot = np.bincount(comp, weights=L, minlength=nc)
    keep = tot[comp] >= min_len
    return A[keep], B[keep], int(np.sum(tot < min_len))


def junction_count(A, B):
    pts = np.round(np.vstack([A, B]) * 1e6).astype(np.int64)
    _, c = np.unique(pts, axis=0, return_counts=True)
    return int(np.sum(c >= 3))


def traced_surface(R, edge):
    """The region refined for tracing, kept between the porosity loop's builds:
    the cell size moves a few per cent per build and the refinement with it, and
    redoing it was 4 s of a 23 s graph. A cached one is reused while it is fine
    enough and not wastefully finer."""
    c = R.get('_trace')
    if c is not None and 0.6 * edge <= c[3] <= edge * 1.0001:
        return c
    Vf, Ff = refine(R['V'], R['F'], edge)
    R['_trace'] = (Vf, Ff, vertex_normals(Vf, Ff), edge)
    return R['_trace']


def cached_volume_samples(R, phi, shift, lo, hi, M, rng):
    """Points inside the region, kept between builds and topped up only when a
    build needs more. Rejection sampling is the expensive part of a build -
    VTK's distance holds the GIL, so it runs on one core - and on a thin-walled
    part most candidates fall outside."""
    pool = R.setdefault('_vsamples', {})
    X = pool.get(shift)
    if X is None or len(X) < M:
        more = volume_samples(phi, lo, hi, M - (0 if X is None else len(X)), rng)
        X = more if X is None else np.vstack([X, more])
        pool[shift] = X
    return X[:M]


def skin_ties(ends, Jp, sA, sB, r, s):
    """Struts from free ends on the skin to the skin itself. An end within a
    strut radius of a skin strut already touches it; one near a skin junction
    goes to the junction; any other end gets a short strut, along the skin, to
    the nearest point of the nearest skin strut (within half a cell)."""
    step = 0.5 * r
    L = np.linalg.norm(sB - sA, axis=1)
    n = np.maximum(2, np.ceil(L / step).astype(int) + 1)
    seg = np.repeat(np.arange(len(sA)), n)
    t = np.concatenate([np.linspace(0.0, 1.0, k) for k in n])
    pts = sA[seg] + t[:, None] * (sB - sA)[seg]
    dd, k = cKDTree(pts).query(ends, workers=-1)
    tA, tB = [], []
    if len(Jp):
        dj, kj = cKDTree(Jp).query(ends, workers=-1)
    else:
        dj = np.full(len(ends), np.inf)
        kj = np.zeros(len(ends), int)
    for i in range(len(ends)):
        if dd[i] <= r:
            continue
        if dj[i] < 0.25 * s:
            tA.append(ends[i])
            tB.append(Jp[kj[i]])
        elif dd[i] < 0.5 * s:
            tA.append(ends[i])
            tB.append(pts[k[i]])
    if not tA:
        return np.zeros((0, 3)), np.zeros((0, 3))
    return np.array(tA), np.array(tB)


ENDS = ('skin', 'open', 'cut')


def ends_of(job):
    """How a volume lattice meets its surface. skin: struts along the surface
    close the cut cells. open: no skin and no flat trim - each strut ends in a
    round cap tangent to the surface from inside. cut: no skin, struts
    trimmed flat at the surface. Jobs from
    before 'ends' carry only the skin flag."""
    e = job.get('ends')
    if e:
        return e
    return 'skin' if job.get('skin', True) else 'cut'


def build_graph(R, job, s, rng_seed):
    """Centrelines for cell size s. R is the prepared region."""
    rng = np.random.default_rng(int(rng_seed))
    d = float(job['thickness'])
    r = 0.5 * d
    kind = job['kind']
    shift = P.shift_for(job['placement'], d)
    if job.get('flip') and not R['closed']:
        shift = -shift
    iters = int(job.get('regularity', 5))
    V, F = R['V'], R['F']
    # the surface mesh the cells are traced on: finer than a cell and than a strut
    edge = min(s / 8.0, max(r, s / 30.0))
    edge = max(edge, math.sqrt(R['area'] / 2.5e6))
    Vf, Ff, Vn, edge = traced_surface(R, edge)
    # chords may leave the traced curve by tol: keep it a small part of a strut
    tol = min(0.1 * r, 0.05 * s)
    info = {'cell_mm': s, 'trace_edge_mm': edge}
    parts_A, parts_B = [], []
    # a regular grid is built in its own frame (design X, Y, Z through the
    # region's centre, or turned onto a picked axis) and carried back to model
    # space; its skin is traced along the cube walls whatever the cell
    cell_type = job.get('cell_type', 'voronoi')
    regular = cell_type in P.REGULAR
    Rf, origin = lattice_frame(job, V)
    zero = np.zeros(3)

    def grid_net(Vf, Ff, Vn):
        X, Nn, is_j, Es, ukey = grid_network((Vf - origin) @ Rf.T, Ff, Vn @ Rf.T, s, zero)
        return X @ Rf + origin, Nn @ Rf, is_j, Es, ukey
    info['cell_type'] = cell_type
    if regular and job.get('orient'):
        info['frame'] = {'axes': Rf.tolist(), 'node': origin.tolist()}

    if kind == 'volume':
        if '_sdf' not in R:
            R['_sdf'] = SignedDistance(V, F)
        sdf = R['_sdf']

        op = R.get('_open')
        if op is None:
            def phi(X):
                return sdf(X) - shift
        else:
            # OPEN faces: a strut that leaves through one simply ends there, its
            # centreline a radius inside, so its round cap is tangent to the face
            # - no skin, no cut pore, no flat trim. The other faces keep the
            # placement unless fuse_mm is given: the centreline then runs fuse_mm
            # past them, into a part the lattice is built against (0 = full
            # section at the face). fuse < r, or a strut could pass outside an
            # open face's rim.
            fuse = job.get('fuse_mm')
            fuse = shift if fuse is None else min(float(fuse), 0.9 * r)

            def phi(X):
                return np.maximum(sdf(X) - fuse, r - op(X))

        lo, hi = V.min(0) - abs(shift), V.max(0) + abs(shift)
        if regular:
            Vl = (V - origin) @ Rf.T
            Vv, E = regular_edges(cell_type, Vl.min(0) - abs(shift),
                                  Vl.max(0) + abs(shift), s, zero)
            Vv = Vv @ Rf + origin
            info['grid_nodes'] = len(Vv)
        else:
            env = P.envelope('volume', job['placement'], d, R['volume'], R['area'])
            n = max(4, int(round(env / s ** 3)))
            Xs = cached_volume_samples(R, phi, shift, lo, hi,
                                       min(max(30 * n, 30000), 3_000_000), rng)
            seeds = Xs[rng.choice(len(Xs), min(n, len(Xs)), replace=False)]
            seeds, _ = lloyd(seeds, Xs, iters)
            Vv, E = voronoi_edges(seeds, lo, hi, s)
            info['seeds'] = len(seeds)
        A, B, ends = clip_edges(Vv, E, phi)
        if op is not None:
            info['open_ends'] = int(len(ends))
        if ends_of(job) == 'skin' and op is None:
            if regular:
                X, Nn, is_j, Es, _ = grid_net(Vf, Ff, Vn)
            else:
                lab = nearest_seed(Vf, seeds)
                X, Nn, is_j, Es, _ = restricted_network(Vf, Ff, Vn, seeds, lab)
            paths, _ = chains(len(X), Es)
            sA, sB = polyline_segments(X, Nn, paths, tol, shift)
            # a clipped edge leaves the volume at a triple point of the skin;
            # land it exactly on the skin junction it is aiming at
            Jp = X[is_j] + shift * Nn[is_j]
            if cell_type in ('voronoi', 'cubic'):
                if len(Jp) and len(ends):
                    dd, k = cKDTree(Jp).query(B[ends], workers=-1)
                    hit = dd < 0.4 * s
                    B[ends[hit]] = Jp[k[hit]]
            elif len(ends) and len(sA):
                # the other cells' struts leave the volume anywhere in a skin
                # window: tie each end to the skin it meets
                cA, cB = skin_ties(B[ends], Jp, sA, sB, r, s)
                parts_A.append(cA)
                parts_B.append(cB)
                info['skin_ties'] = len(cA)
            parts_A.append(sA)
            parts_B.append(sB)
            info['skin_struts'] = len(sA)
        parts_A.insert(0, A)
        parts_B.insert(0, B)
    else:
        if regular:
            X, Nn, is_j, Es, ukey = grid_net(Vf, Ff, Vn)
        else:
            n = max(3, int(round(R['area'] / s ** 2)))
            Xs, Xn = surface_samples(Vf, Ff, Vn, min(max(40 * n, 40000), 3_000_000), rng)
            pick = rng.choice(len(Xs), min(n, len(Xs)), replace=False)
            seeds, Sn = lloyd(Xs[pick], Xs, iters, Xn, Xn[pick])
            lab = nearest_seed(Vf, seeds, Vn, Sn)
            X, Nn, is_j, Es, ukey = restricted_network(Vf, Ff, Vn, seeds, lab)
            info['seeds'] = len(seeds)
        paths, _ = chains(len(X), Es)
        A, B = polyline_segments(X, Nn, paths, tol, shift)
        parts_A.append(A)
        parts_B.append(B)
        if not R['closed'] and job.get('border', True):
            bA, bB = border_segments(Vf, Vn, border_paths(Vf, Ff), ukey, X, Nn,
                                     tol, shift)
            parts_A.append(bA)
            parts_B.append(bB)
            info['border_struts'] = len(bA)

    A = np.vstack([a for a in parts_A if len(a)]) if any(len(a) for a in parts_A) \
        else np.zeros((0, 3))
    B = np.vstack([b for b in parts_B if len(b)]) if any(len(b) for b in parts_B) \
        else np.zeros((0, 3))
    short = np.linalg.norm(B - A, axis=1) > 1e-9
    A, B = A[short], B[short]
    A, B, dropped = prune(A, B, r, max(1.5 * s, 3.0 * d))
    if len(A) == 0:
        raise LatticeError('no struts came out - the cells are larger than the '
                           'region; lower the cell size or raise the porosity')
    L = float(np.linalg.norm(B - A, axis=1).sum())
    info.update({'struts': len(A), 'length_mm': L, 'junctions': junction_count(A, B),
                 'dropped_groups': dropped, 'shift_mm': shift})
    return A, B, info


def target_solid(job, R):
    d = float(job['thickness'])
    phi = float(job.get('porosity', 0.5))
    env = P.envelope(job['kind'], job['placement'], d, R['volume'], R['area'])
    if job['kind'] == 'volume':
        return (1.0 - phi) * env, env
    return (1.0 - phi) * env * math.pi * d / 4.0, env


def porosity_from(job, R, vol):
    """Volume lattice: void fraction of the envelope. Surface lattice: open
    fraction of the surface, 1 - 4 V / (pi d A) - the footprint of struts of
    diameter d holding volume V."""
    d = float(job['thickness'])
    _, env = target_solid(job, R)
    if job['kind'] == 'volume':
        return 1.0 - vol / env
    return 1.0 - 4.0 * vol / (math.pi * d * env)


class Measure:
    """The volume of what each output will actually be, for the porosity loop:
    the mesh output's own field (organic blend and flush trim included), or the
    Form's Catmull-Clark limit surface. Neither is a model."""

    def __init__(self, job, R):
        self.job, self.R = job, R
        self.d = float(job['thickness'])
        self.h = self.d / P.RESOLUTION[job.get('resolution', 'medium')]
        self.organic = float(job.get('organic', 1))
        self.trim = self.near = None
        if job['placement'] == 'flush' and R['closed'] and R.get('_open') is None \
                and ends_of(job) != 'open':
            self.trim = SignedDistance(R['V'], R['F'])
            # the trim is only evaluated near the surface; "near" is judged
            # against points no further apart than a strut, NOT the region's own
            # vertices - a box has eight, and its faces went untrimmed
            self.near = refine(R['V'], R['F'], r_near(self.d))[0]

    def field(self, A, B):
        mo = P.mesh_organic(self.organic, self.d)
        return StrutField(A, B, self.d, self.h, mo['blend'], self.trim, self.near)

    def volume(self, A, B, output, levels=2):
        if output == 'form':
            V, Fc, ci = FORM.build_cage(A, B, self.d, self.organic)
            Pl, T = FORM.limit_mesh(V, Fc, levels)
            return FORM.mesh_volume(Pl, T), (V, Fc, ci, Pl)
        return self.field(A, B).solid_volume(), None


def graph_for(job, R, log=None, measure=None):
    """Build the graph and correct the cell size until the porosity of what
    will be BUILT is within 1.5 % of the target (porosity mode), or once
    (cell-size mode). A Form that cannot be built falls back to a mesh, and the
    reason travels with the result."""
    log = log or (lambda _m: None)
    d = float(job['thickness'])
    kind = job['kind']
    M = measure or Measure(job, R)
    output = job.get('output', 'mesh')
    fallback = None
    by_cell = job.get('define', 'porosity') == 'cell'
    s = float(job['cell']) if by_cell else P.cell_for(kind, float(job['porosity']), d,
                                                      job.get('cell_type', 'voronoi'))
    # A regular lattice's porosity is its unit cell's: a quoted "80 %" is the
    # cell, and a trimmed part's own figure jumps with how many planes fit (a 20 mm
    # box: 75.6 % or 82.8 %, nothing between). So the cell is solved exactly from
    # the model and built once; the part's measured porosity is still reported.
    if job.get('cell_type', 'voronoi') in P.REGULAR:
        by_cell = True
    want, _ = target_solid(job, R)
    best = None
    hist = []
    for it in range(8):
        try:
            A, B, info = build_graph(R, job, s, job.get('seed', 1))
        except LatticeError:
            # a step overshot into cells larger than the region: what was built
            # before is still the closest there is, and the report says so
            if best is None:
                raise
            log('Cell size %.3f mm leaves no struts; keeping %.3f mm'
                % (s, best[2]['cell_mm']))
            best[2]['porosity_unreached'] = True
            break
        try:
            vol, extra = M.volume(A, B, output)
        except FORM.CageError as exc:
            if output != 'form':
                raise
            fallback = str(exc)
            output = 'mesh'
            log('No Form possible - building a mesh: %s' % fallback)
            vol, extra = M.volume(A, B, output)
        if job.get('cell_type', 'voronoi') in P.REGULAR:
            info['porosity_unit_cell'] = P.porosity_of(kind, s, d, job['cell_type'])
        info.update({'iterations': it + 1, 'output': output,
                     'volume_predicted_mm3': vol,
                     'porosity_predicted': porosity_from(job, R, vol)})
        if fallback:
            info['form_failed'] = fallback
        if extra is not None:
            info['cage'] = extra[2]
        if by_cell:
            return A, B, info
        q = vol / want
        info['predicted_over_target'] = q
        log('Cell size %.3f mm: porosity %.1f %%'
            % (s, 100.0 * info['porosity_predicted']))
        if best is None or abs(q - 1.0) < abs(best[2]['predicted_over_target'] - 1.0):
            best = (A, B, info)
        if abs(q - 1.0) < 0.015:
            break
        # V ~ s^-k: k = 2 for a volume lattice, 1 for a surface one - until the
        # nodes swell (organic webs scale with the node count, ~1/s^2 per area)
        # and a fixed k stalls: 86 % for 80 % at organic 10. So once two builds
        # exist, k is measured off them (a secant step in log-log).
        hist.append((math.log(s), math.log(vol)))
        k = 2.0 if kind == 'volume' else 1.0
        if len(hist) >= 2 and abs(hist[-1][0] - hist[-2][0]) > 1e-6:
            k = -(hist[-1][1] - hist[-2][1]) / (hist[-1][0] - hist[-2][0])
            k = min(max(k, 0.5), 4.0)
        s *= q ** (1.0 / k)
    return best


# --------------------------------------------------------------------------- #
# the mesh
# --------------------------------------------------------------------------- #

K_CAND = 6
K_BLEND = 16
# Flying edges puts its triangles on chords INSIDE a convex surface, so a strut
# came out 5 % light at 4 voxels per diameter. Contouring at +0.11 h^2/r (a
# fraction of the chord sagitta h^2/8r) brings it within +-1 % at 3, 4 and 6
# voxels per diameter, smoothing included - measured on struts of 0.4 and 1 mm
# in random directions (tests/test_engine.py keeps it honest).
ISO_BIAS = 0.11


def strut_samples(A, B, step, with_ids=False):
    L = np.linalg.norm(B - A, axis=1)
    n = np.maximum(1, np.ceil(L / step).astype(int))
    sid = np.repeat(np.arange(len(A)), n + 1)
    off = np.concatenate([[0], np.cumsum(n + 1)[:-1]])
    t = (np.arange(len(sid)) - off[sid]) / n[sid]
    S = A[sid] + t[:, None] * (B - A)[sid]
    return (S, sid) if with_ids else S


def chain_ids(A, B):
    """One id per strut as the eye sees it: segments joined end to end through
    a point no third segment touches share it. A curved strut is a polyline,
    and blending its own segments into each other swelled every bend."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    n = len(A)
    _u, v = np.unique(np.vstack([A, B]).round(6), axis=0, return_inverse=True)
    v = v.ravel()
    deg = np.bincount(v)
    seg = np.concatenate([np.arange(n), np.arange(n)])
    o = np.argsort(v, kind='stable')
    vs, ss = v[o], seg[o]
    pair = (vs[1:] == vs[:-1]) & (deg[vs[1:]] == 2)
    G = coo_matrix((np.ones(int(pair.sum())), (ss[:-1][pair], ss[1:][pair])), shape=(n, n))
    return connected_components(G, directed=False)[1]


def r_near(d):
    return 0.5 * d


class StrutField:
    """Distance field to the struts: the EXACT distance to the nearest strut
    axis, minus r. A KD-tree over samples taken every h along the axes only
    proposes candidates: the K nearest samples name their segments, and the true
    point-to-segment distance is taken over those. (Using the sample distance
    itself - a union of spheres - scallops the surface by ~3 % of r between
    samples and made a strut 4 % too thin.)

    blend > 0 is ORGANIC: a smooth union of the strut distances that only acts
    where two struts come within `blend` of each other - at the junctions. Past
    that every strut is its own exact cylinder. (An exponential union reached
    every strut nearby and every bend of a curved one, and swelled struts into
    beads at organic > 1.) The two-strut case is the quadratic smooth minimum,
    min - k/4 h^2; more struts barely add to it.
    trim, if given, is a signed distance (negative inside) the field is cut to,
    so a flush lattice cannot poke through the surface it is flush with.

    The mesher and the porosity loop both read this one field, so the volume the
    cell size is solved for is the volume that gets meshed."""

    def __init__(self, A, B, d, h, blend=0.0, trim=None, surf_pts=None, iso=None):
        self.A, self.B = A, B
        self.r = 0.5 * d
        self.h = h
        self.far = 2.0 * h
        self.blend = float(blend)
        self.iso = ISO_BIAS * h * h / self.r if iso is None else iso
        S, self.sid = strut_samples(A, B, h, with_ids=True)
        self.chain = chain_ids(A, B) if self.blend > 0 else None
        self.tree = cKDTree(S)
        self.AB = B - A
        self.AB2 = np.maximum(np.einsum('ij,ij->i', self.AB, self.AB), 1e-30)
        self.K = K_CAND if self.blend <= 0 else K_BLEND
        self.reach = self.r + self.far + h + 3.0 * self.blend
        self.trim = trim
        self.surf_tree = (cKDTree(surf_pts)
                          if (trim is not None and surf_pts is not None) else None)
        pad = self.r + 3.0 * h + 3.0 * self.blend
        self.lo = np.minimum(A.min(0), B.min(0)) - pad
        self.hi = np.maximum(A.max(0), B.max(0)) + pad

    def axis_distance(self, X):
        dist, j = self.tree.query(X, k=self.K, distance_upper_bound=self.reach,
                                  workers=-1)
        E_ = np.full(dist.shape, np.inf)
        S_ = np.full(dist.shape, -1, np.int64)
        for c in range(self.K):
            ok = np.isfinite(dist[:, c])
            if not ok.any():
                continue
            seg = self.sid[j[ok, c]]
            Xa = X[ok] - self.A[seg]
            t = np.clip(np.einsum('ij,ij->i', Xa, self.AB[seg]) / self.AB2[seg],
                        0.0, 1.0)
            E_[ok, c] = np.linalg.norm(Xa - t[:, None] * self.AB[seg], axis=1)
            S_[ok, c] = seg if self.chain is None else self.chain[seg]
        if self.blend <= 0:
            return E_.min(1)
        # each strut counted ONCE - two samples or two segments of one strut
        # would fatten it
        order = np.argsort(S_, axis=1)
        S_ = np.take_along_axis(S_, order, 1)
        E_ = np.take_along_axis(E_, order, 1)
        dup = np.zeros(S_.shape, bool)
        dup[:, 1:] = (S_[:, 1:] == S_[:, :-1]) & (S_[:, 1:] >= 0)
        for c in range(self.K - 1, 0, -1):         # keep the closest of a run
            run = dup[:, c]
            E_[run, c - 1] = np.minimum(E_[run, c - 1], E_[run, c])
        E_[dup] = np.inf
        e0 = E_.min(1)
        fin = np.isfinite(e0)
        out = np.full(len(X), np.inf)
        k = self.blend
        x = np.clip(1.0 - (E_[fin] - e0[fin, None]) / k, 0.0, None)
        # the other struts' terms combined as a 3-norm, not summed: a sum
        # swelled a six-strut node into a ball. Two struts: exactly k/4 h^2
        x4 = np.sort(x, axis=1)[:, :-1] ** 2          # drop the nearest (x = 1)
        out[fin] = e0[fin] - 0.25 * k * ((x4 ** 3).sum(1)) ** (1.0 / 3.0)
        return out

    def value(self, X):
        val = np.minimum(self.axis_distance(X) - self.r, self.far)
        if self.trim is not None:
            near = val < self.far
            if self.surf_tree is not None:
                ds, _ = self.surf_tree.query(X[near],
                                             distance_upper_bound=2 * self.r + 4 * self.h,
                                             workers=-1)
                sub = np.nonzero(near)[0][np.isfinite(ds)]
            else:
                sub = np.nonzero(near)[0]
            if len(sub):
                # the contour is taken at +iso and then smoothed, which would
                # leave a flush cut ~0.02 mm proud: cut a little inside
                val[sub] = np.maximum(val[sub],
                                      self.trim(X[sub]) + self.iso + 0.15 * self.h)
        return val

    def active_blocks(self, origin, shape, Bk):
        """Indices of the Bk-voxel blocks of a grid that can hold solid."""
        bi, bj, bk = (np.arange(0, n, Bk) for n in shape)
        BI = np.stack(np.meshgrid(bi, bj, bk, indexing='ij'), -1).reshape(-1, 3)
        cen = origin + (BI + 0.5 * (Bk - 1)) * self.h
        dd, _ = self.tree.query(cen, distance_upper_bound=self.reach
                                + math.sqrt(3) * Bk * self.h / 2, workers=-1)
        return BI[np.isfinite(dd)]

    def solid_volume(self, n=800000, seed=0):
        """Monte Carlo volume of what the mesher will produce - the contour
        level +iso, sampled only in blocks near a strut so most samples count.
        Measured against the finished mesh: +1.8 %, +0.8 %, -0.1 % at organic 1,
        5, 10 (the zero level read 2-3 % low: in the concave crotches of a
        junction the contour sits outside the design surface). Two seeds agree
        to ~0.5 %."""
        Bk = 8
        shape = (np.ceil((self.hi - self.lo) / self.h).astype(int) + 1)
        act = self.active_blocks(self.lo, shape, Bk)
        if len(act) == 0:
            return 0.0
        rng = np.random.default_rng(seed)
        pick = act[rng.integers(0, len(act), n)]
        X = self.lo + (pick + rng.random((n, 3)) * Bk) * self.h
        inside = self.value(X) < self.iso
        return float(inside.mean() * len(act) * (Bk * self.h) ** 3)


def _slab_field(spec):
    """The strut field on one slab of the grid (planes k0..k1 inclusive), in its
    own process - the numpy-heavy half of the meshing."""
    (A, B, d, h, blend, trimVF, near, iso, k0, k1) = spec
    trim = SignedDistance(*trimVF) if trimVF is not None else None
    F = StrutField(A, B, d, h, blend, trim, near, iso)
    lo, far = F.lo, F.far
    nx, ny, _nz = (np.ceil((F.hi - lo) / h).astype(int) + 1)
    snz = k1 - k0 + 1
    Bk = 6
    off = np.stack(np.meshgrid(np.arange(Bk), np.arange(Bk), np.arange(Bk),
                               indexing='ij'), -1).reshape(-1, 3)
    fld = np.full((nx, ny, snz), far, np.float32)
    origin = lo + np.array([0, 0, k0]) * h
    act = F.active_blocks(origin, (nx, ny, snz), Bk)
    for c0 in range(0, len(act), 8000):
        idx = (act[c0:c0 + 8000, None, :] + off[None]).reshape(-1, 3)
        ok = (idx[:, 0] < nx) & (idx[:, 1] < ny) & (idx[:, 2] < snz)
        idx = idx[ok]
        fld[idx[:, 0], idx[:, 1], idx[:, 2]] = F.value(origin + idx * h)
    return k0, k1, fld


def _chunk_decimate(spec):
    """Quadric decimation of one chunk of a CONTINUOUS mesh, its cut edges held:
    MeshLab's collapse with preserveboundary leaves those vertices where they
    are, so the chunks fit back together exactly. VTK's decimate_pro on the same
    7 M-triangle lattice left 2206 non-manifold edges (the raw contour had none)
    and took 5.7 % off the volume; this kept it closed and within 0.3 %."""
    pts, fac, keep = spec
    if keep >= 1.0 or len(fac) < 200:
        return pts, fac
    try:
        import pymeshlab
    except ImportError:
        import pyvista as pv
        pc = pv.PolyData(pts, np.hstack([np.full((len(fac), 1), 3), fac]).ravel())
        pc = pc.decimate_pro(1.0 - keep, preserve_topology=True, feature_angle=60.0,
                             splitting=False, boundary_vertex_deletion=False)
        return (np.asarray(pc.points, np.float64),
                np.asarray(pc.faces).reshape(-1, 4)[:, 1:].astype(np.int64))
    ms = pymeshlab.MeshSet()
    ms.add_mesh(pymeshlab.Mesh(pts, fac.astype(np.int32)))
    ms.meshing_decimation_quadric_edge_collapse(
        targetfacenum=max(4, int(len(fac) * keep)), preserveboundary=True,
        boundaryweight=1000.0, preservetopology=True, preservenormal=True,
        optimalplacement=True, autoclean=False)
    m = ms.current_mesh()
    return m.vertex_matrix().astype(np.float64), m.face_matrix().astype(np.int64)


MAX_GRID_VOXELS = 600_000_000      # ~2.4 GB of float32; beyond it, serial slabs
PARALLEL_MIN_VOXELS = 10_000_000


def mesh_struts(A, B, d, h, trim=None, surf_pts=None, log=None, iso=None,
                blend=0.0, field=None, trimVF=None, smooth=0, max_tris=None,
                workers=None):
    """The strut field contoured into a watertight surface, using every core.

    Serial, a 60 x 40 x 20 mm part took 21 s for the field and contour, then
    31 s to smooth and decimate its 7 million triangles, plus 10 s of pyvista
    clean(). Now: the FIELD is computed slab by slab in parallel processes and
    assembled into one grid; that grid is contoured ONCE (so there is no seam
    to stitch - contouring the slabs separately left slits a vertex long on the
    cut planes); it is smoothed once; and only the decimation, the slow part,
    is split again, into chunks of the continuous mesh whose cut edges are held
    fixed, so they fit back exactly."""
    import pyvista as pv
    from concurrent.futures import ProcessPoolExecutor
    Fd = field or StrutField(A, B, d, h, blend, trim, surf_pts, iso)
    lo = Fd.lo
    nx, ny, nz = (np.ceil((Fd.hi - lo) / h).astype(int) + 1)
    ncpu = workers or max(1, min(28, (os.cpu_count() or 2) - 2))
    if nx * ny * nz > MAX_GRID_VOXELS or nx * ny * nz < PARALLEL_MIN_VOXELS:
        # too big to hold whole, or too small to be worth starting processes
        # (each one pays ~2 s to start and import VTK)
        ncpu = 1
    Bk = 6
    want = max(Bk, int(math.ceil((nz - 1) / (2.0 * ncpu) / Bk)) * Bk)
    cuts = list(range(0, nz - 1, want)) + [nz - 1]
    slabs = [(cuts[i], cuts[i + 1]) for i in range(len(cuts) - 1) if cuts[i + 1] > cuts[i]]
    specs = [(A, B, d, h, Fd.blend, trimVF, surf_pts, Fd.iso, k0, k1) for k0, k1 in slabs]
    if log:
        log('Struts field: %d slabs on %d processes' % (len(slabs), min(ncpu, len(slabs))))
    grid_f = np.empty((nx, ny, nz), np.float32)
    if ncpu > 1 and len(slabs) > 1:
        with ProcessPoolExecutor(max_workers=min(ncpu, len(slabs))) as ex:
            for k0, k1, fld in ex.map(_slab_field, specs):
                grid_f[:, :, k0:k1 + 1] = fld
    else:
        for sp in specs:
            k0, k1, fld = _slab_field(sp)
            grid_f[:, :, k0:k1 + 1] = fld
    solid_vox = int(np.sum(grid_f < 0))
    grid = pv.ImageData(dimensions=(nx, ny, nz), spacing=(h, h, h), origin=tuple(lo))
    grid.point_data['f'] = grid_f.ravel(order='F')
    del grid_f
    surf = grid.contour([Fd.iso], scalars='f', method='flying_edges', compute_scalars=False)
    del grid
    if not surf.n_cells:
        raise LatticeError('the struts produced no surface')
    surf = surf.triangulate()
    raw = surf.n_cells
    if smooth:
        surf = surf.smooth_taubin(n_iter=int(smooth), pass_band=0.1)
    pts = np.asarray(surf.points, np.float64)
    fac = np.asarray(surf.faces).reshape(-1, 4)[:, 1:].astype(np.int64)
    keep = 1.0 if not max_tris else min(1.0, float(max_tris) / max(len(fac), 1))
    if keep < 1.0:
        # Compact 3D blocks (by triangle centroid), each decimated with its cut
        # edges held and welded back on those same vertices. Not thin z slabs:
        # 28 slabs cut every strut into short tubes with held ends, and the
        # collapse narrowed them - 11 % of the volume gone and 37 % over the
        # triangle budget. 12 blocks (3 x 2 x 2) kept it within 0.4 %, on budget.
        nchunk = max(1, min(max(ncpu, 1 if len(fac) < 1_500_000 else 12), 12,
                            len(fac) // 200000))
        cen = pts[fac].mean(1)
        ext = cen.max(0) - cen.min(0)
        split = [1, 1, 1]
        while split[0] * split[1] * split[2] < nchunk:
            ax = int(np.argmax(ext / np.array(split)))
            split[ax] += 1
        cid = np.zeros(len(fac), np.int64)
        mul = 1
        for ax in range(3):
            if split[ax] > 1:
                e = np.quantile(cen[:, ax], np.linspace(0, 1, split[ax] + 1)[1:-1])
                cid += np.searchsorted(e, cen[:, ax]) * mul
            mul *= split[ax]
        cspecs = []
        for c in np.unique(cid):
            fc = fac[cid == c]
            used, inv = np.unique(fc, return_inverse=True)
            cspecs.append((pts[used], inv.reshape(-1, 3), keep))
        if log:
            log('Decimating %d triangles to %d in %d chunks' % (len(fac), max_tris, nchunk))
        nchunk = len(cspecs)
        if nchunk > 1:
            with ProcessPoolExecutor(max_workers=min(ncpu, nchunk)) as ex:
                parts = list(ex.map(_chunk_decimate, cspecs))
        else:
            parts = [_chunk_decimate(cspecs[0])]
        pl, fl, base = [], [], 0
        for pp, ff in parts:
            pl.append(pp)
            fl.append(ff + base)
            base += len(pp)
        # the held cut vertices are bit-identical copies: weld them
        pts, fac = weld(np.vstack(pl), np.vstack(fl), 1e-6 * h)
    surf = pv.PolyData(pts, np.hstack([np.full((len(fac), 1), 3), fac]).ravel())
    return surf, {'grid': [int(nx), int(ny), int(nz)], 'voxel_mm': h,
                  'voxel_volume_mm3': solid_vox * h ** 3, 'slabs': len(slabs),
                  'processes': min(ncpu, len(slabs)), 'raw_triangles': int(raw)}


# clean() by default turns a collapsed triangle into a line, and one line makes
# vtkMassProperties refuse the whole mesh
TRIS_ONLY = dict(lines_to_points=False, polys_to_lines=False)


def finish_mesh(surf, max_tris, smooth=10, done=False):
    """Specks out, and the topology measured. With done=True the smoothing and
    decimation already happened slab by slab (mesh_struts)."""
    import pyvista as pv
    raw = surf.n_cells
    if not done:
        if smooth:
            surf = surf.smooth_taubin(n_iter=int(smooth), pass_band=0.1)
        if surf.n_cells > max_tris:
            surf = surf.decimate_pro(1.0 - max_tris / surf.n_cells, preserve_topology=True,
                                     feature_angle=60.0, splitting=False,
                                     boundary_vertex_deletion=False)
        surf = surf.clean(**TRIS_ONLY).triangulate()
    conn = surf.connectivity('all')
    reg = np.asarray(conn.cell_data['RegionId'])
    sizes = np.bincount(reg)
    small = np.nonzero(sizes < max(30, 1e-4 * surf.n_cells))[0]
    if len(small):
        conn = conn.extract_cells(~np.isin(reg, small)).extract_surface(algorithm='dataset_surface')
        surf = pv.PolyData(conn).clean(**TRIS_ONLY).triangulate()
    edges = surf.extract_feature_edges(boundary_edges=True, non_manifold_edges=True,
                                       feature_edges=False, manifold_edges=False)
    return surf, {'raw_triangles': int(raw), 'triangles': int(surf.n_cells),
                  'open_or_nonmanifold_edges': int(edges.n_cells),
                  'components': int(len(sizes) - len(small)),
                  'specks_removed': int(len(small))}


def signed_volume(surf):
    pts = np.asarray(surf.points, float)
    f = np.asarray(surf.faces).reshape(-1, 4)[:, 1:]
    return float(np.einsum('ij,ij->i', pts[f[:, 0]],
                           np.cross(pts[f[:, 1]], pts[f[:, 2]])).sum() / 6.0)


def outward(surf):
    """Flying edges winds its triangles towards the LOWER field value - the
    inside here - so the raw lattice is inside-out: Fusion read -790 mm3.
    vtkMassProperties reports |V| and hides it; the signed sum does not."""
    if signed_volume(surf) < 0:
        f = np.asarray(surf.faces).reshape(-1, 4).copy()
        f[:, 1:] = f[:, [3, 2, 1]]
        surf.faces = f.ravel()
    return surf


def write_stl(surf, path):
    pts = np.asarray(surf.points, dtype=np.float32)
    faces = np.asarray(surf.faces).reshape(-1, 4)[:, 1:]
    tri = pts[faces]
    n = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
    n /= np.maximum(np.linalg.norm(n, axis=1), 1e-30)[:, None]
    rec = np.zeros(len(faces), dtype=[('n', '<f4', 3), ('v', '<f4', (3, 3)),
                                      ('a', '<u2')])
    rec['n'] = n
    rec['v'] = tri
    tmp = path + '.part'
    with open(tmp, 'wb') as fh:
        fh.write(b'Lattice'.ljust(80, b' '))
        fh.write(np.uint32(len(faces)).tobytes())
        fh.write(rec.tobytes())
    os.replace(tmp, path)


# --------------------------------------------------------------------------- #
# job
# --------------------------------------------------------------------------- #

GRAPH_KEYS = ('kind', 'cell_type', 'placement', 'flip', 'skin', 'border', 'define', 'porosity',
              'cell', 'thickness', 'regularity', 'seed', 'closed', 'organic',
              'output', 'resolution', 'remesh', 'remesh_edge', 'orient', 'fuse_mm', 'ends')

FUSION_FORM_S_PER_FACE = 0.0042    # measured: 2195 faces 9.3 s ... 10097 faces 42 s


def load_region(job):
    m = job['mesh']
    V = np.fromfile(m['coords'], dtype='<f8').reshape(-1, 3)
    F = np.fromfile(m['tris'], dtype='<i4').reshape(-1, 3).astype(np.int64)
    N = None
    if m.get('normals') and os.path.exists(m['normals']):
        nn = np.fromfile(m['normals'], dtype='<f8').reshape(-1, 3)
        if len(nn) == len(V):
            N = np.hstack([V, nn])
    return V, F, N


def load_open(job):
    """The open faces, if any, as an unsigned distance (they need not close)."""
    m = job['mesh']
    if not m.get('open_coords'):
        return None
    V = np.fromfile(m['open_coords'], dtype='<f8').reshape(-1, 3)
    F = np.fromfile(m['open_tris'], dtype='<i4').reshape(-1, 3).astype(np.int64)
    sd = SignedDistance(V, F)
    return lambda X: np.abs(sd(X))


def graph_key(job):
    m = job['mesh']
    h = hashlib.sha1()
    for k in ('coords', 'tris', 'open_coords', 'open_tris'):
        if not m.get(k):
            continue
        with open(m[k], 'rb') as fh:
            h.update(fh.read())
    h.update(json.dumps([GRAPH_VERSION] + [job.get(k) for k in GRAPH_KEYS],
                        default=str).encode())
    return h.hexdigest()[:20]


def validate(job):
    d = float(job.get('thickness', 0))
    if d <= 0:
        raise LatticeError('strut thickness must be positive')
    if job['kind'] not in ('volume', 'surface'):
        raise LatticeError('choose a volume or a surface lattice')
    ct = job.get('cell_type', 'voronoi')
    if ct not in P.CELL_TYPES:
        raise LatticeError('the cell must be one of ' + ', '.join(P.CELL_TYPES))
    if job['kind'] == 'surface' and ct not in P.SURFACE_TYPES:
        raise LatticeError('a %s cell fills a volume; on a surface use Voronoi or '
                           'Cubic' % ct)
    if job['kind'] == 'volume' and not job.get('closed'):
        raise LatticeError('a volume lattice needs a closed region')
    if ends_of(job) not in ENDS:
        raise LatticeError('ends must be skin, open or cut')
    if job['placement'] not in P.PLACEMENTS:
        raise LatticeError('placement must be flush, middle or external')
    o = job.get('orient')
    if o:
        if o.get('align', 'diagonal') not in ('diagonal', 'edge'):
            raise LatticeError('align must be diagonal or edge')
        if np.linalg.norm(np.asarray(o['dir'], float)) < 1e-9:
            raise LatticeError('the lattice axis has no direction')
    if job.get('remesh', 'auto') not in REMESH_MODES:
        raise LatticeError('remesh must be auto, always or off')
    if float(job.get('remesh_edge') or 0.0) < 0:
        raise LatticeError('the remesh edge length cannot be negative')
    if job.get('output', 'mesh') not in ('form', 'mesh'):
        raise LatticeError('output must be form or mesh')
    if not 1.0 <= float(job.get('organic', 1)) <= 10.0:
        raise LatticeError('organic must be between 1 and 10')
    if job.get('define', 'porosity') == 'cell':
        if float(job['cell']) <= d:
            raise LatticeError('the cell size must be larger than the strut '
                               'thickness, or the pores close')
        if ct in P.FRACTION and P.porosity_of(job['kind'], float(job['cell']), d, ct) < 0.02:
            raise LatticeError('a %.3g mm %s cell with %.3g mm struts is solid - '
                               'raise the cell size' % (float(job['cell']), ct, d))
    elif not 0.0 < float(job['porosity']) < 1.0:
        raise LatticeError('porosity must be between 0 and 100 %')


def run(job, log=None):
    t0 = time.time()
    log = log or (lambda _m: None)
    validate(job)
    V, F, N = load_region(job)
    R = prepare(V, F, N, bool(job.get('closed')))
    R, remesh = maybe_remesh(job, R, log)
    op = load_open(job)
    if op is not None:
        if job['kind'] != 'volume':
            raise LatticeError('open faces apply to a volume lattice')
        R['_open'] = op
    timing = {'prepare_s': time.time() - t0}
    M = Measure(job, R)
    cache = None
    if job.get('cache_dir'):
        os.makedirs(job['cache_dir'], exist_ok=True)
        cache = os.path.join(job['cache_dir'], 'graph_%s.npz' % graph_key(job))
    if cache and os.path.exists(cache):
        z = np.load(cache, allow_pickle=False)
        A, B = z['A'], z['B']
        info = json.loads(str(z['info']))
        info['cached'] = True
    else:
        log('Tracing the cells')
        A, B, info = graph_for(job, R, log, M)
        if cache:
            np.savez(cache, A=A, B=B, info=json.dumps(info))
    timing['graph_s'] = time.time() - t0 - timing['prepare_s']
    d = float(job['thickness'])
    _, env = target_solid(job, R)
    output = info.get('output', 'mesh')
    out = {'region': {'closed': R['closed'], 'area_mm2': R['area'],
                      'volume_mm3': R['volume'], 'envelope': env, 'remesh': remesh},
           'graph': info, 'timing': timing, 'output': output,
           'porosity_predicted': info['porosity_predicted']}
    if 'cage' in info:
        out['fusion_form_s'] = info['cage']['cage_faces'] * FUSION_FORM_S_PER_FACE
    if job.get('mode') == 'graph':
        cap = int(job.get('max_preview_segments', 60000))
        k = np.arange(len(A))
        if len(k) > cap:
            k = np.linspace(0, len(A) - 1, cap).astype(int)
        out['segments'] = np.hstack([A[k], B[k]]).round(5).tolist()
        out['timing']['total_s'] = time.time() - t0
        return out

    t1 = time.time()
    if output == 'form':
        log('Building the Form cage')
        Vc, Fc, ci = FORM.build_cage(A, B, d, float(job.get('organic', 1)))
        Pl, T = FORM.limit_mesh(Vc, Fc, 3)
        vol = FORM.mesh_volume(Pl, T)
        ci['volume_mm3'] = vol
        if M.trim is not None:
            # a Form cannot be trimmed: report how far its hubs bulge past the
            # surface it is meant to sit flush inside
            ci['protrudes_mm'] = max(0.0, float(M.trim(Pl).max()))
        out['porosity_measured'] = porosity_from(job, R, vol)
        out['form'] = ci
        out['fusion_form_s'] = ci['cage_faces'] * FUSION_FORM_S_PER_FACE
        tmp = job['out_tsm'] + '.part'
        with open(tmp, 'w', encoding='utf-8') as fh:
            fh.write(FORM.write_tsm(Vc, Fc))
        os.replace(tmp, job['out_tsm'])
        out['tsm'] = job['out_tsm']
        timing['form_s'] = time.time() - t1
        timing['total_s'] = time.time() - t0
        return out

    mo = P.mesh_organic(float(job.get('organic', 1)), d)
    surf, mi = mesh_struts(A, B, d, M.h, log=log, field=M.field(A, B),
                           trimVF=(R['V'], R['F']) if M.trim is not None else None,
                           smooth=job.get('smooth', mo['smooth']),
                           max_tris=int(job.get('max_tris', 1_500_000)),
                           workers=job.get('workers'))
    timing['field_s'] = time.time() - t1
    t1 = time.time()
    log('Finishing %d triangles' % surf.n_cells)
    surf, fi = finish_mesh(surf, int(job.get('max_tris', 1_500_000)),
                           job.get('smooth', mo['smooth']), done=True)
    fi['raw_triangles'] = mi.get('raw_triangles', fi['raw_triangles'])
    timing['finish_s'] = time.time() - t1
    mi.update(fi)
    surf = outward(surf)
    vol = signed_volume(surf)
    mi['volume_mm3'] = vol
    mi['blend_mm'] = mo['blend']
    out['porosity_measured'] = porosity_from(job, R, vol)
    out['mesh'] = mi
    log('Writing %d triangles' % surf.n_cells)
    write_stl(surf, job['out_stl'])
    out['stl'] = job['out_stl']
    timing['total_s'] = time.time() - t0
    return out


def main(argv):
    jp, op = argv[1], argv[2]
    logp = op + '.log'

    def log(m):
        with open(logp, 'a', encoding='utf-8') as fh:
            fh.write('%8.2f  %s\n' % (time.time() - T0, m))

    try:
        with open(jp, encoding='utf-8') as fh:
            job = json.load(fh)
        res = {'ok': True, 'result': run(job, log)}
    except LatticeError as exc:
        res = {'ok': False, 'error': str(exc), 'user_error': True}
    except FORM.CageError as exc:
        res = {'ok': False, 'error': str(exc), 'user_error': True}
    except P.PlanError as exc:
        res = {'ok': False, 'error': str(exc), 'user_error': True}
    except Exception:
        res = {'ok': False, 'error': traceback.format_exc()}
    tmp = op + '.part'
    with open(tmp, 'w', encoding='utf-8') as fh:
        json.dump(res, fh)
    os.replace(tmp, op)
    return 0 if res['ok'] else 1


T0 = time.time()

if __name__ == '__main__':
    raise SystemExit(main(sys.argv))
