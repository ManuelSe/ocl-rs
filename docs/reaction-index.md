# Reaction indexing

ReactionIndexTest exercises the two constructors, getKeys, getFoundKeys,
getKeysString for Reaction and byte[], getKeysFromString, getKeyName, hasKeys
and debug. The command-line demonstration reads files and is outside this
suite. The chem.reaction.ReactionIndexer class is separate from the reaction
classifier and search indexes.

## Counting oracle

Index a mapped heavy-atom pair by its unordered endpoints. A missing edge
is a deletion, a new edge a creation and a change of multiplicity an order
change. Each contributes once to its total and at most once per applicable
subtype. For an unmapped terminal neighbor the observable label is element
and bond type. Subtract multiset counts at each mapped atom. No pairing of
distinct repeated atoms is assumed.

The tests compare the complete 59-position array and check reuse and
ownership. They cover 25 chlorine multiplicity pairs, F and Br repetitions,
mixed halogens and mapped controls, formation and cleavage for five typed
and three untyped pairs, plus 22 directed bond-order and identity cases
for carbon bonded to C, N and O. These are graph changes. No feasibility
of a synthesis or elemental balance of implicit H is assumed.

- reactionindex-001 pairs the first unmapped product neighbor repeatedly.
  With a chlorinated carbon on both sides, the pinned counts correspond
  to consuming one product chlorine for any positive reactant count.
- reactionindex-002 increments the generic creation total twice when there
  is no subtype. O–O formation gives two and its reverse gives one deletion.
- reactionindex-003 formats integer fields as decimal text while decoding
  one character per count relative to ASCII zero. Test saturation at 127,
  counts through 128, and Arabic digits with the format locale restored.
  The proposed inverse encoder keeps the reader unchanged. Some high values
  correspond to control characters. Review storage requirements before
  accepting a representation for counts above nine.
- reactionindex-004 shares a debug flag between instances. Redirect stdout
  only for the two debug calls and restore it in a finally block.

Aromatic systems, malformed and incomplete mappings, explicit H and
concurrent use remain outside these assertions. A stored index may need
rebuilding if the counting semantics are corrected.
