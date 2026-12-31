# End exchange in linear alditols

[AlditolTest](../validation/java/src/test/java/AlditolTest.java) uses
HOCH₂–(CHOH)ₙ–CH₂OH. All n internal carbons carry a traversal marker.
A marker may be redundant when its two arms are identical. No name
or measured configuration is assigned to any particular sugar.

## Independent count

The two possible directions of the carbon path are the only
possibilities for matching all heavy atoms, since each oxygen is
attached to a single carbon. In each direction read the neighbours
of an internal carbon as predecessor, OH, successor and H. Reversal
interchanges two neighbours. Thus the reversed marker sequence must
also be complemented. For a word w let T(w) be this transformation.

- With no isotope, expect one identity per orbit of T. Each orbit
  contains one or two words. For odd n no word is fixed because its
  middle bit cannot be its own complement. For even n the first n/2
  bits determine a fixed word, so there are 2^(n/2) fixed words.
  The expected count is half of the sum of 2^n and the fixed count.
- Reflection complements every bit. It preserves an identity exactly
  when the original word is palindromic.
- At the middle of an odd chain, identical arms make that site
  nonstereogenic exactly when w and T(w) differ only at the middle bit.
  Other sites have unequal arm lengths. This is a structural test,
  independent of OCL's use of pseudo parity.
- A single terminal carbon-13 fixes the traversal direction. Expect
  2^n identities, each obtainable in both directions by exchanging the
  labelled end and applying T. Removing the isotope from the populated
  molecule must return the original class, including when a centre
  disappears. Check CIP helpers, count, absolute groups, binary
  parities at actual centres, and identity and label after decoding.

## Execution

The ordinary tests take n through seven without isotope and through
five with both labelled ends. Run the class main with the test classes,
JUnit and the desired OCL jar on the class path for the larger panel.
Use both -ea and -da. No raw observations are promoted.

At n from one through ten the predicted unlabelled counts are 1, 3,
4, 10, 16, 36, 64, 136, 256 and 528. Each full run checked 2,046
marker words, 4,092 labelled molecules, 4,092 removals and 10,230
decodes. All checks passed on the pin, upstream 46b34fc3 and combined
tree 45124585 in both assertion modes. The panel concerns constitution
and stereochemical identity. It does not establish conformer populations.
