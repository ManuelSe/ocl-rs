# Descriptor encoding, similarity and copies

[DescriptorAuditTest](../validation/java/src/test/java/DescriptorAuditTest.java)
uses synthetic counts and hand-written molecule SMILES. Run
`python3 scripts/project.py test-java` after integration. Focused Maven tests
select `-Dtest=DescriptorAuditTest` and pass the absolute jar via `-Docl.jar`.
All ten methods passed with zero skips at 8b796f0e and 2d39ecf3. The latter
jar has SHA-256 `a7e5a3e6b892b1958384072eb8ee9dacaa92b258d3f3a56c124f1a079c7ece73`.
Three methods characterize failures pending review. Each has a separate
control. No production descriptor configuration or reference data changed.

## Independent checks

- IntegerVector 1.0 with correction factor 1 gives weighted Jaccard similarity,
  the sum of coordinate minima divided by the sum of maxima. Swapping arguments
  or applying a common permutation or positive integer scale preserves this
  ratio. For [1, 1] and [1, 3] it is exactly 1/2. With factor 1/2, the model
  formula gives 1 − (1 − √(1/2))² = √2 − 1/2. Compare directly after conversion
  to float. Cosine checks use the 3–4–5 triangle, an orthogonal direction,
  positive rescaling, negation and the undefined zero-vector case.
- In the binary codec, every position of a signed 64-bit word is tested
  against the equivalent high and low 32-bit words. Counts span the six-bit
  range and long repeated runs. Pair IDs and counts reach 32767. Ragged
  arrays include an empty row and the largest signed integer. Require exact
  decoding and distinguish null input from encoded failure.
- In SkelSpheres 1.1 each carbon of an n-carbon unbranched chain reaches
  the whole graph after the larger distance to its two ends. Include radius
  zero. Each root contributes at most four full-element and five skeleton
  counts. Sum over roots for n = 1 through 12. Counts must agree exactly
  for this unsaturated range even when fragments share a bin.
- In SphereFp 2.1 and SkelSpheres 1.1, alternative traversals of aspirin,
  ibuprofen with unspecified configuration, and a fully substituted
  tetrahedral carbon must preserve the complete descriptor. Use SMILES
  parsing with coordinate invention so stereo bonds are available.
  Require exact recovery and self-similarity. The lactic acid enantiomers
  give distinct SphereFp words and a symmetric similarity below one.
  F[C@](Cl)(Br)I and F[C@@](Cl)(Br)I have distinct IDCodes but equal
  fingerprints in these builds. This initially failed an overly general
  distinction check. Both complete fragments were traced to the same
  hash bin. Keep the observed collision as a control against treating
  fingerprint equality as proof of molecular identity.

## Pending discrepancies

All three cases use the public [integer vector handler](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/descriptor/DescriptorHandlerIntVector.java).
Each candidate was compiled separately against 2d39ecf3 and checked
with corrected assertions, its paired control and the six other healthy
methods. These checks are local and do not constitute independent review.

| ID | Reproduction and observation | Candidate check |
|---|---|---|
| descriptor-001 | Scaling both count vectors by 2²⁹ gives a union of 2³¹. The signed sum overflows and the score becomes zero. | With long accumulators both argument orders give 0.5. Repeated maximum integer counts were also checked. |
| descriptor-002 | A worker receives getThreadSafeCopy() with factor 1. After the original is set to 0.5, the worker score also changes from 0.5 to 0.91421354. This violates the [deep copy contract](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/descriptor/ISimilarityCalculator.java#L42-L46). | A new handler retaining the configured factor preserves the worker score. Changing the copy separately leaves the original unchanged. |
| descriptor-003 | Encoding a null or empty vector returns the failure marker. Decoding it as either a string or UTF-8 bytes throws ArrayIndexOutOfBoundsException. | Recognizing the marker before decoding returns the empty failure object. Null inputs remain null and normal round trips pass. |

These tests cover nonnegative equal-length counts. They leave malformed
binary streams, concurrent reconfiguration during copying, broad collision
statistics and external chemical similarity benchmarks open.
