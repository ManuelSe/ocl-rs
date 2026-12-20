# Transformation encoding and composition

[TransformAuditTest](../validation/java/src/test/java/TransformAuditTest.java)
uses exact integer or dyadic inputs, coordinates in one common length unit
and dimensionless scale factors. Run `python3 scripts/project.py test-java`
on pin 8b796f0e. The three discrepancies below remain under review.

## Independent controls

Translate (3,4,−2) by (1,−3,2), turn by a positive right-handed quarter
turn about z, double and translate once more. This gives (−1,5,2).
Exchanging the first translation and turn gives (−5,−3,2).
Reverse order, negate translations, halve and transpose the orthogonal
matrix to undo the operation. Compare array and point overloads. Check
both atoms of an O–H fragment in a molecule and its separate conformer.
The translation array remains shared while a Coordinates argument is
copied. Rotation retains the supplied matrix. A zero scale collapses
the point and a negative factor reverses it.

## transform-001 · Standalone decoding

Independent DataOutputStream binary64 bytes and standard Base64 predict
the translation, rotation rows and scale. The individual decoders receive
only payloads inside a sequence. In contrast, Transformation.decode passes
the type and separating space into those same decoders. All three standalone
encoder outputs throw IllegalArgumentException at the space. Removing the
prefix at dispatch restores exact round trips. The concrete payload-only
decoders stay unchanged.

## transform-002 · Empty sequence

The empty list acts as identity. Its encoder removes the opening brace
instead of a trailing comma, leaving a lone closing brace. The generic
decoder returns null. Nesting this entry before a translation ends the
outer sequence prematurely. The decoded point remains (3,4,−2) instead
of (4,1,0). Inserting separators only between entries preserves both
braces and the nonempty format. The change does not repair previously
malformed strings.

## transform-003 · Non-unit quaternion

For q = (w,u), the rotated vector is
v + 2(w(u × v) + u × (u × v)) / (w² + u · u). Nonzero scalar multiples
must give the same result. In particular, q = (2,0,0,0) is identity and
(1,0,0,1) or (2,0,0,2) sends (3,4,−2) to (−4,3,−2).
The constructor applies an inverse squared norm correction. Earlier
matrix diagonals included that norm. Compiling just Quaternion and
TransformationSequence over the pinned JAR on each side of
[4ddba5af](https://github.com/Actelion/openchemlib/commit/4ddba5af)
gave the expected results at 28ca8fec. From 4ddba5af the matrix assumes
unit input. The correction shrinks the identity result fourfold, and
the two quarter turns give (−5.5,1,−1) and (−6.625,−0.5,−0.25).

The candidate normalizes a copy before matrix construction and retains
the scaling step with factor one for normalized input. The caller's
quaternion remains unchanged. PheSAAlignment uses a rotor from an
exponential map. No alignment failure is claimed for that unit-input
path. A zero quaternion represents no rotation mathematically and
remains invalid with infinite output components in this example.
Extreme magnitudes with underflow or overflow remain outside this check.
Allow 1e−14 absolute component error for binary64 normalization, matrix
products and cancellation on these bounded vectors. A separate diagnostic
used Java Random seed 123, 1,024 sets of four components drawn as
2 × nextDouble() − 1 and factors 1/8, −1, 1, 2 and 8. The largest
component error against the vector expression was 4.45e−15 or less
after the combined changes.

## Verification

Eight methods passed on 8b796f0e, 24c640de and 45b1a43f.
Separate corrected expectations passed five of eight on each original
build, six with any single change and all eight with all three changes.
Changed classes were compiled with javac --release 8 and placed ahead of
each JAR. No tests were skipped. No general parser robustness, extreme
floating-point behavior or arbitrary affine inverse claim is made.
