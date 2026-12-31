# Development selection for ring-labelled reaction SMILES

Use all grant reaction rows and the original methine grammar, size
and map filters, product composition partition and exact duplicate
policy. Select a mapped CH with the same three locally distinguishable
neighbours on both sides and at least one ring label on that atom on
either side. Allow a first-atom marker on either side. Check both
orientations of a ring label. Count cases with a label on both sides
and separately record whether the first atom rule applies. Overlap
with the other grant panels is allowed. Keep reserved compositions
excluded and individual strings local.

The ring partner occupies the position of the digit on each written
atom. A virtual H at an initial atom precedes all three neighbours.
Moving that H to the end is an odd permutation. At a noninitial atom
the previous atom comes first, so the two remaining neighbours are
passed in an even permutation. Use integer map ordering as in the
methine study and check every site with RDKit before collecting Java.
Compare separated reading, mapped SMILES round trip and default
reading on both sides. Require all map labels and all site parities
exactly, including agreement between assertion modes. Count and
preserve all discrepancies.
