# Bracket hydrogens on aromatic rings

`AromaticHydrogenTest` isolates the four aromatic read failures from
[reaction SMILES](reaction-smiles.md). No writer or atom mapping is needed
to reproduce **smiles-008**, which is pending upstream review.

## Evidence

A benzene carbon with two single bonds to ring neighbours and one to H
has one valence unit left. Three alternating double bonds complete the
ring. Writing any subset of the six sites as `[cH]` leaves the molecule
C₆H₆. The explicit H option should expand each such count into one H atom.

* `benzene` enumerates all 64 masks, both parser settings and a Kekulé
  control. The default reader passes. On the pin, expanding any nonempty
  mask removes aromaticity. Each bracketed carbon gains a second H and
  each odd run of remaining carbons contributes one radical site. Fully
  bracketed benzene gives C₆H₁₂ with six single ring bonds.
* `heterocycles` distinguishes pyridine and pyridinium from five-membered
  rings with two double bonds. In particular, protonated pyridine N can
  still participate in a double bond, whereas pyrrole N already has
  three single bonds. `fused` checks ten carbons, eleven ring bonds, five
  double bonds and eight hydrogens in naphthalene.
* `mapped` checks both sides of an identity reaction for a single ¹³C,
  its map, six distinct carbon labels and cyclic adjacency. The isotope
  and labels survive even when the bond orders change.
* `aromaticQuery` runs the fully bracketed SMARTS against four targets.
  With expansion the pin accepts cyclohexane and rejects benzene. Both
  results reverse with the proposal. Toluene and pyridine stay negative.
  This checks those matches only. Explicit H in SMARTS can encode a
  minimum H count where the non-expanded form encodes an exact count.
* `controls` covers cyclohexane, explicitly alternating bonds, separate
  H and D tokens, pyrrole and the cyclopentadienyl anion.

## Cause and proposed correction

In `SmilesParser.parse`, both the molecule and query branches add the
bracket H atoms and bonds before aromatic bond assignment when
`MODE_MAKE_HYDROGEN_EXPLICIT` is enabled. The temporary count is still
present in the atom label. `ExtendedMolecule.getOccupiedValence` includes
all attached ordinary H bonds. Subtracting the label count again from
`getFreeValence` in `SmilesParser.qualifiesForPi` excludes these sites.
The proposed guard skips that subtraction only when expansion is enabled.
No change is proposed to other parser modes or hydrogen query policy.

## Verification

The six methods ran on 8b796f0e, release 2026.12.2, 4a80692d and the
combined review build through wave 188. With the test-local `PIN` set
to false in a separate copy, exactly the first five methods above failed
on each unchanged build. All six passed with the isolated fix and again
with smiles-005 to 008 together. The reverse checks switched exactly
those five methods. The standalone Java 8 example printed 12 and false
before, 6 and true afterwards. All 492 mapped round trips from the
reaction study passed with the four changes together on each build.

On the pin and isolated candidate, 76 adjacent and focused checks passed
on each. The offline Maven run on the pin passed 39 checks across this
class, ReactionSmilesTest, SmilesAuditTest and AromaticSmilesTest.

A supplementary comparison used 22 structures including diazines,
pyridinium, fused rings and both hands of a benzylic stereocentre.
Each subset of neutral aromatic CH sites was temporarily mapped to
force bracket output in RDKit 2025.09.3. Map numbers were removed and
RDKit canonical identities checked against the original inputs. The
888 placements gave 524 distinct input pairs after duplicate removal.
All 524 preserved the original identity in OCL default mode. With H
expansion 503 disagreed on the pin and none with the isolated change.
These comparisons supplement the independent valence and formula checks.
