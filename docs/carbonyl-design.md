# Carbonyl group counts in public structures

Use all 359,715 development records from the [initial PubChem
interval](pubchem.md). Set the eligibility rules before Java collection.
Keep molecules of at most 96 atoms, explicit hydrogens included. Admit
H, C, N, O, F, S, Cl, Br and I with neutral conventional valences
1, 4, 3, 2, 1, 2, 1, 1 and 1. Exclude radicals. Allow isotopes.
Keep disconnected records. Require single, double or triple bonds.

Read the written V2000 graph and count C=O groups using leaves 0280
through 029F of ClassificationData. The oxygen must be terminal. Two
single-bonded heteroatoms identify the unordered pair family. One
heteroatom leaves either C or H on the other side. Distinguish whether
the bridging atom also attaches to a different atom bearing a double
bond to a heteroatom. If neither neighbour is a heteroatom there is
no counted leaf. Keep empty maps as negative controls. Validate a
second implementation with RDKit using the same written orders and
all explicit hydrogen atoms retained. No tautomer or salt normalization.

Require exact multiplicities for the selected IDs, including absent
IDs. Preserve failures. Compare the pin, master and integrated changes
with both assertion modes. Compare the original graph and copies with
reversed atom order. The leaf numbers are dictionary conventions. The
local environments and counts come from the input graph independently
of the Java classifier.
