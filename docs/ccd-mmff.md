# MMFF atom types and charges on neutral acyclic CCD molecules

## Development plan

Use only the pinned CCD development reference rows. Select all connected
trees containing carbon and at least one explicit hydrogen. Limit the
elements to H, C, N, O, F, Cl and Br. Require no isotope labels, neutral
atoms, integral bond orders one through three and exact valences
1, 4, 3, 2, 1, 1 and 1 respectively. Exclude charge separation, cycles
and salts so that the charge-sum and indexing tests can be evaluated
separately from aromaticity and ionization conventions. Coordinates are
irrelevant to this test. Do not filter on either toolkit's predictions.

For each record keep source indices, process heavy atoms before hydrogen
and require all H to remain explicit. Reverse the indices within each
partition and independently reverse edge order and direction. All four
variants should give the same MMFF types and charges after mapping back.
Require agreement of formal charges exactly, atom types exactly and
partial charges within 1e-12 elementary charge per atom. Require the
sum of each charge vector to be zero within 1e-10. These bounds allow
summation roundoff on the selected small organic structures. Reject
nonfinite values.

Use the same input graph to calculate an independent comparison with
RDKit 2025.09.3, MMFF94. Report every typing failure and residual. A
cross-tool difference requires investigation. Agreement is supporting
evidence and cannot establish physical accuracy. The comparison does
not change the accepted reference or authorize access to reserved rows.
