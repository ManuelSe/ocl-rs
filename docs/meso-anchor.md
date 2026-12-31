# ESR groups linked through meso fragments

`MesoAnchorTest` uses two or three distinguishable components CH3–(CHX)4–CH3
with X = F, Cl and optionally Br, plus the asymmetric centre I–CH(OH)–CH3.
Within each chain the SMILES markers read abba. Each centre has distinct
ligand paths. Chain reversal exchanges predecessor and successor at every
centre, so it complements both a and b. The only chain symmetry besides
identity is reversal and the halogens prevent component exchange. The
absolute identity is therefore one bit a XOR b per chain plus one bit for
the external hand. All-absolute controls span all 8 and 16 identities.

A groups the external centre with the outer F pair. B links the inner F
pair to the outer Cl pair. In the longer case C links the inner Cl pair
to the outer Br pair. The final inner pair is absolute. A whole group
inversion toggles adjacent bits on the path from the external hand to
the last chain. These n independent edges generate every even-weight
change to the n + 1 absolute bits. Hence two disjoint classes of 4 or 8
alternatives are expected within each size and each homogeneous ESR type.
AND and OR are tested separately. No equivalence between types is assumed.

For each input the decoded local parities are expressed in input neighbour
order using the canonical atom map. The two members of each pair must
remain alike in hand and ESR membership. Every decoded group inversion
combination is enumerated and reduced under chain reversal. The resulting
set must equal the independent parity class. Cyclic group relabelling and
ID round trips must preserve the ID and different classes cannot collide.

The 160 all-absolute and 896 grouped inputs pass the set checks on the
pin, isolated canonical-010 and combined review build. On the pin, flipping
B from the all-@ input (word 0 to 6) changes the ID while flipping A does
not. Per ESR type, 4 and 8 IDs represent the two classes. With canonical-010
both sizes give exactly two IDs and B inversion preserves identity. This
extends the existing relative-parity discrepancy. No new defect is inferred.

Disabling second-anchor detection permits 8 alternatives in place of 4
on the two-chain all-@ AND input. Disabling extension through the free
middle group permits 16 in place of 8 on the three-chain counterpart.
These controls demonstrate sensitivity to the decoded alternatives
regardless of the group numbering chosen by the encoder.
