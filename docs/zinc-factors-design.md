# Interaction check for the linked zinc case

In [the histidine follow-up](histidines.md), the top pose missed
the Zn–N1 criterion in one setting with the combined tree. The
isolated nitrogen patch retained that contact. A diagnostic class
substitution on that single input recovered the combined output
with LigandPose, InteractionDistanceStatistics, SmoothingSplineInterpolator
and DistanceRule on the nitrogen build. Some partial substitutions
could not be run because dependent classes differed. This screen
selects factors only. It cannot establish causality or compatibility.

Rebuild the source changes on 4a80692d. Test all 32 subsets of
docking-019, docking-007, docking-018, interaction-group-006 and
selforganizer-group-004. Include every file of each change. Keep the
3HS4 mmCIF input, linked zinc, anionic ligand, IdoScore and zero
perturbations. Repeat with twelve perturbations, and run both JVM
assertion modes. Keep the four poses and compare the same two distances.
Compare the full five-patch run with a clean Maven build. Require
recovery of the prior parent, nitrogen-only and two combined observations
before attributing the original difference to these factors.
These exploratory comparisons describe one input and deterministic
settings. A change in a search result alone does not show a software error.
