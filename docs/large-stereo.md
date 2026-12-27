# Large molecule identity and stereo

## Atom counts, map indices and remote centres

`LargeStereoTest.peptide` uses linear glycine/alanine peptides of 127,
128, 255, 256, 511 and 512 non-H atoms. For r residues, replacing g
alanines with glycines gives 5r + 1 − g heavy atoms. Direct checks cover
every backbone and side-chain bond, elements, hydrogen counts on N,
alpha C, methyl C and terminal O, map positions and stereocentres. At
alanine, N outranks carbonyl carbon, which outranks methyl carbon. In
`N[C@@H](C)C(=O)` the carbon ligands are swapped relative to priority
order, hence S. Every third residue uses the opposite marker when chiral.

IDCode plus encoded coordinates and mapping must recover the manual and
automatic map flags. Mapped SMILES carries the numbers only. Swapping
the first and last atom and bond must preserve the graph and canonical
serialization. No map exceeds 512.

`remoteOxygen` moves the same ring centre from index 1 to 64, 128 or
256 and uses closure labels 0, %10 and %99. Opposite carbon paths reach
oxygen at different distances. F ranks first and the shorter path second.
The two spellings differ by an even ligand permutation, so both give R.
Inverting the marker gives a distinct S molecule. With equal arms in
`equivalentPaths`, the centre disappears. These are graph tests, with
no assumption about the accessible conformations of long rings.

## Macrocycle drawing and inventor-001

In a monosubstituted alkene at each end of the double bond the carbon
outranks H. For a 32-membered cycloalkene, `C1/C=C/` followed by
29 carbons and the closing 1 therefore gives E. Both adjacent ring
carbons are tested against the same oriented double-bond axis using
signed triangle areas. Opposite signs give E. The pin instead draws
both neighbours on the same side and assigns Z when CIP is calculated.
The two isomers receive identical IDCodes.

`MacrocycleGeometryTest.invention` isolates the stage. With coordinate
creation disabled, the parser sets E correctly even at a %99 closure.
The original parity is still present immediately after
`CoordinateInventor.invent`, but the new drawing encodes Z.
`macrocycle` checks ordinary parsing and SMILES readback, and
`independentSites` distinguishes the four E/Z choices of two mapped
double bonds 32 positions apart. `controls` includes shorter rings,
Z isomers and noncyclic E chains.

In `createLargeRingFragment` the highest constraint bit is computed as
`1 << ringSize`. At size 32 this wraps to 1 and the following shift
discards it. The regular polygon fallback also uses integer masks to
select individual sites. The candidate uses BitSets for both, preserving
integer masks only for templates of at most 25 atoms. The existing turn
and displacement rules are retained. No parser or CIP policy is changed.

`nearlyLinear` separates drawing orientation from the existing
`EZHalfParity` cutoff. At 126 atoms 2π/n first falls below 0.05 radians.
The candidate puts the neighbours on opposite sides for E, but the
near-straight angle still yields unknown parity. Stereo round trips at
that limit remain unresolved.

## Verification

The five geometry methods ran on 8b796f0e, 2026.12.2, 4a80692d and the
combined build through wave 192. Switching the temporary test copy to
`PIN = false` reversed exactly four outcomes per build with the isolated
change. The shorter controls passed throughout. The Java 8 example
printed false before and true afterwards on each. The independent large
stereo suite passed on the pin, corrected pin and snapshot. Offline
Maven passed 47 focused tests. The pin and corrected pin each passed
84 adjacent and focused checks.

A supplementary pin sweep took each size 8–125, E and Z at three chain
positions and a closure, and from size 10 all four diene assignments
at separations 3, 4, half the ring rounded down and 32 where room
permitted. Cases include repeated spacings. Of 2,240 cases at 32–125,
748 passed both signed geometry and CIP before, and 2,240 after.
Coordinates remained identical for all prior passes and all 456
shorter cases. Two shorter closure cases at 15 and 25 atoms still
failed and are being checked separately along with 21-atom templates.
The sweep does not establish general behaviour on fused rings.
