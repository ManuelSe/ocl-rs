# Mapped substituted double bonds in reaction records

Reuse the [grant source](grant-stereo.md), development split,
lexical vocabulary and size ceilings. Select mapped carbon double
bonds with two external positions at each end. Count an H as map
zero. Require all other neighbors to be mapped, one or both ends
to have two non-H substituents and removal of the double bond to
disconnect its endpoints. Exclude direction marks on ring closures.
Require an explicit direction at each end with no contradictory pair.
Resolve external differences only by distinct elements or by
unequal hydrogen counts on tied neutral tetravalent carbons.
Require identical local map sets on the two sides.

Use the larger external map at each end as reference. Derive same
or opposite sides independently on the two sides of the reaction
from written directions. Do not infer a mechanism or rely on a
CIP label. Compare with a separate RDKit reading and with OCL after
CIP preparation, mapped SMILES replay and native reaction codes.
Reverse all direction marks together as a metamorphic control.
Keep both encodings with coordinates and mapping-only cases.
Check bond parity relative to the lower internal atom index on
each end, accounting for implicit hydrogen. Record every failure
and keep the original selection. Do not pool with earlier panels.
