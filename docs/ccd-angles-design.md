# Angular terms in MMFF94

Use the same structures, insertion orders and missing-coordinate
policy as the [pair study](vdw-grid.md). Enumerate unordered pairs
of distinct neighbors around each central atom. Obtain MMFF94
parameters and reference lengths independently with RDKit 2025.09.3.
Reverse the neighbor order to cross-check the coupling orientation.
Require equality of discrete fields and absolute error below 2e−11
for all numerical parameters. Exclude linear centers from stretch–bend.
Require at least one absolute coupling above 1e−4 to include a term.
Use the independently assigned triple-bond carbon (type 4) as linear
in this panel, checking that linearity agrees with an equilibrium of
180 degrees.

Measure the angle using atan2 of cross product norm and dot product.
Use the [isolated terms](mmff-inputs.md) and the cosine potential
143.9325 k (1 + cos θ) at linear centers. Differentiate the angle
by rotating each unit vector about their mutual normal and dividing
by the corresponding length. Handle zero sine for the linear cosine
potential directly. Reject singular nonlinear cases. Require heavy
and total energies and every accumulated Cartesian component within
2e−10 times the larger of one and the absolute contribution sum.
Compare all available parameters even for incomplete geometries.
Retain and isolate disagreements.
