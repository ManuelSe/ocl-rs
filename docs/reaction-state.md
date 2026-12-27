# Reaction participants, layout and stereo

ReactionStateTest exercises mutable participants, insertion at explicit
positions, clear, copying, merging and map assignment on both sides.
The array constructor retains references. Reaction copies own the molecules.
A merged copy joins participants within each side and omits catalysts.
The projection check requests every combination of nullable center outputs.
An unmapped terminal neighbor is included with the flagged mapped atom.

## State and layout

- reaction-010. The isFragment documentation gives participant flags
  priority while any reactant or product exists. Check an explicit empty
  flag, changes through the molecules, copies and construction from arrays.
  The pin combines both sources with OR. Clearing preserves the name and
  explicit state. Catalysts do not determine this flag.
- reaction-011. Two axis-aligned closed rectangles touch or overlap when
  their projections overlap on both axes. A pair of separated horizontal
  unit segments should retain its layout. Test contact, overlap, disjoint
  projections, reversed order, empty bounds and unequal widths. Preserve
  the separate heuristic for adjacent bounds more than five average bond
  lengths apart. The average is weighted by bond counts on the two sides.
- reaction-012. After reading the maximum map 2, raise both oxygen labels
  to 6 via retained molecules. The stale maximum can cause an out-of-range
  center lookup, even after CIP preparation. Clearing the participant maps
  directly can leave an overestimate. The fix in PR 204 covers reaction
  methods only. Rescanning costs one pass over participant atoms per lookup.

## Stereochemical oracle

For an alkene or an allene, independently exchange the two terminal
substituents on either side and reverse the winding. One exchange inverts
configuration and two preserve it. Compare all 64 ordered pairs for each
family with neighbor, parity and CIP helpers. Check canonical identity as
a separate metamorphic control. The expected flags come from the parity
of the exchanges. They are independent of the Java IDCode.

For reaction-013 only the two double-bond carbons at maps 2 and 4 are
expected for inversion. For reaction-014 only the central allene atom at
map 7 is expected. The pin and the later snapshot miss inversion and
misidentify retention for odd terminal exchanges. The earlier tetrahedral
change in PR 205 explicitly skipped central allenes. The proposed changes
compare assigned stereo in mapping order. Incomplete mappings, axial
single bonds and enhanced stereo groups are outside the demonstrated scope.
