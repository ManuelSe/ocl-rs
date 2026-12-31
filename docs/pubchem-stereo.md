# Wedge directions and configuration in PubChem

This [development study](pubchem.md) tests a local assignment rule
against three builds, the pin, upstream 46b34fc3 and combined tree
45124585. The [Java probe](../validation/differential/PubchemCentres.java)
uses the hydrogen map to locate the original carbon. Request CIP helpers
and measure its label before and after IDCode decoding, following the
canonical index. Capture only atom indices and observations. Keep the
predicted label and ligand priorities out of Java inputs.

## Selection before evaluation

The [selector](../scripts/pubchem_centres.py) counts 196,232 carbons
at the narrow end of an up or down single wedge. Keep four explicit
neighbours on single bonds with one stereo mark. Use records with
H, C, N, O, F, S, Cl, Br or I only, zero z, no isotope or charge codes
and no extra property lines. Rank the four ligands by atomic number.
Resolve ties by the descending list of atomic numbers attached to
each immediate neighbour, omitting the central carbon. Repeat entries
for multiple bonds. All immediate neighbours in the resulting panel
have complete conventional valences. Stop before any deeper tie.

| Outcome in selection order | Sites |
| --- | ---: |
| Different coordination, order or multiple markings | 34 |
| Record outside field or element scope | 26,155 |
| Unresolved local priority | 46,772 |
| Four different first neighbours | 3,878 |
| Resolved in the second shell | 119,393 |

The resulting 123,271 sites belong to 36,673 records. These are
assignments at individual sites. No absolute configuration for every
centre of any record follows from this selection.

## Two models of a drawing

The initial prediction set z to +1 on an up wedge, −1 on a down wedge
and zero otherwise. With neighbours in priority order take the
determinant of the first three positions relative to the fourth.
Positive predicts S and negative R. This gave 122,946 agreements and
325 disagreements. It assumes the length of a drawn bond is a physical
projection. Changing just one drawn length can reverse the triangle of
the three unwedged endpoints without exchanging their directions.

The [angular check](../scripts/pubchem_angles.py) was added after these
disagreements. It uses cyclic order around the central carbon. Put the
wedged neighbour last and order the other three counterclockwise.
If this sequence is an even permutation of priority order, a wedge
pointing away gives S. Reverse the label for an odd permutation or
a wedge pointing toward the viewer. The calculation is invariant to
positive rescaling of individual bonds. Controls change direction,
exchange two priorities and superpose two rays. This is a diagnostic
geometric reading of the [drawings](https://iupac.qmul.ac.uk/drawing/stereo.html).
Keep both comparisons. The second analysis used the same records and
is exploratory.

In the deposited units of 0.0001, rounding each coordinate to the
nearest unit permits an error of one unit per component in a difference.
For two rays (x,y) and (u,v) pointing in similar directions, bound the
possible change in xv−yu by |x|+|y|+|u|+|v|+2. A positive dot product and
an absolute cross product within this bound flag uncertain ordering.
This bound is a warning, with no change to the comparison.

| Angular reading | Count | RDKit CIP label |
| --- | ---: | --- |
| Distinct directions | 123,146 | Same as OCL |
| Distinct, close directions | 3 | Unassigned |
| Within rounding bound, unequal directions | 121 | Unassigned |
| Exactly coincident directions | 1 | Unassigned |

RDKit 2025.09.3 ran without sanitization and with explicit H retained,
a non-strict property cache update and rdCIPLabeler on the selected
atoms. Its overlap warnings are retained. OCL agreed with all 123,270
defined angular readings. All 123,271 OCL assignments were stable
through decoding and across builds and assertion modes. OCL assigned
S to zero-based site 22 in CID 180928. Its two flat rays (1,0) and
(0.62,0) have exactly the same direction. The three close pairs outside
the rounding band are in CID 178321 at site 7 and CIDs 316845 and
457159 at site 14. Each separation is below 0.4°. Keep all 125 cases
visible without deciding the intended stereo.

## Redundant source field

The [V2000 atom table](https://www.daylight.com/meetings/mug05/Kappler/ctfile.pdf#page=11)
marks atom parity as ignored on input. Compare this field separately
as a consistency check. Each selected record has chiral flag 1. Of
the parity fields, 67,842 are odd and 55,429 even. At all 108,314
sites bearing H, that atom already has the highest neighbour index.
The [field comparator](../scripts/pubchem_parity.py) starts with R
for odd and S for even and flips the designation for an odd permutation
from atom index to priority order.

The tag agrees with OCL for 123,195 sites. Of the 76 differences,
68 are in the rounding band. At the other eight RDKit agrees with
OCL. Five of these eight tags agree with the radial model. For the
remaining three, both geometric models agree with OCL. This leaves
source inconsistencies without establishing a parser defect.

A separate automated review recomputed directions from triangle areas
after normalizing the flat bond vectors, checked immediate valences
and repeated the parity comparison. This provides a cross-check of
the arithmetic. Scientific disposition remains open.
