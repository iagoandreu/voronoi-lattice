# Lattice status

Updated 2026-12-22. Installed add-in = main (49814df, PR #3).

## Where it stands
- Organic no longer swells the struts. Away from the nodes the strut radius stays
  near d/2 (d 0.6 mm):
  - Form: organic 7 gives 0.32 and organic 10 gives 0.36 (was 0.53).
  - Mesh: organic 7 gives 0.31 and organic 10 gives 0.32 (was 0.46).
- How:
  - Form: a neck ring one neck length past each hub ring.
  - Mesh: a compact smooth-min that acts only at the junctions, combined as a
    3-norm, with struts merged into chains.
- Offline tests all pass (`py -3.10 tests/test_engine.py`).

## Pending
- [ ] The user has not yet seen the new organic live in Fusion. Wait for their
      visual confirmation on a real part, for both Form and Mesh output.
- [ ] At organic 10, close skin struts still join with a web on the surface
      lattice. If the user dislikes it, cap the blend radius by the distance
      between neighbouring chains.
- [ ] The live suite (`py -3.10 tools/livetest.py`) has not been run since this
      change.

## Next step
Run the live suite and check the user's verdict on the organic look.
