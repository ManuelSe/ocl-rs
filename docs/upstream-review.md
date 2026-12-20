# OpenChemLib review queue · 2026-12-20

All [38 characterizations](../validation/deviations/open.json) remain
pending on the reference pin. Merge and submission status are recorded per finding.
A passing characterization records what happened. Each must
be reviewed when its result changes.

| ID | Observation and expected result | Follow-up |
|---|---|---|
| graph-001 | Stale bond order after upgrading an existing bond. Count four H on ethene. | [PR 188](https://github.com/Actelion/openchemlib/pull/188) merged |
| graph-002 | Cached sulfur IDCode depends on when abnormal valence is set. Require fresh identity. | [PR 189](https://github.com/Actelion/openchemlib/pull/189) merged |
| search-001 | Switching isotope or charge mode on a reused searcher can retain earlier matches. Match the fresh result. | [PR 190](https://github.com/Actelion/openchemlib/pull/190) merged · [Controls](search.md) |
| reaction-001 | A validated atom bijection fails the perfect mapping predicate. Allow the highest assigned key. | [PR 191](https://github.com/Actelion/openchemlib/pull/191) merged · [Controls](search.md) |
| shape-001 | Pure shape Tanimoto is zero for identical carbon volumes without points. Expect one. | [PR 192](https://github.com/Actelion/openchemlib/pull/192) merged · [Controls](shape.md) |
| shape-002 | A decoded simple donor loses its center and type. Preserve both. | [PR 193](https://github.com/Actelion/openchemlib/pull/193) merged · [Controls](shape.md) |
| depiction-001 | Carbon foreground matches an opaque highlight. Require distinguishable fills. | [PR 194](https://github.com/Actelion/openchemlib/pull/194) merged · [Controls](depiction.md) |
| axial-001 | Recomputing helpers changes axial OR to ABS. Preserve group membership. | [PR 195](https://github.com/Actelion/openchemlib/pull/195) merged · [Controls](axial.md) |
| rxn-001 | A truncated RXN V3000 record succeeds despite missing declared products. Reject incomplete input. | [PR 196](https://github.com/Actelion/openchemlib/pull/196) merged · [Controls](reaction-files.md) |
| reaction-002 | The maximum map remains 8 after compaction or removal. Recompute it as 2 or 0 respectively. | [PR 204](https://github.com/Actelion/openchemlib/pull/204) merged · [Controls](reaction-audit.md) |
| reaction-003 | Swapping two ligands reverses retention and inversion flags. Compare configuration in mapped neighbor order. | [PR 205](https://github.com/Actelion/openchemlib/pull/205) open · [Controls](reaction-audit.md) |
| reaction-004 | An extracted reactant IDCode includes the first product. Stop at the side delimiter. | [PR 206](https://github.com/Actelion/openchemlib/pull/206) open · [Controls](reaction-audit.md) |
| force-001 | Two MMFF position gradients omit the spring constant. Scale the derivative by k. | [PR 197](https://github.com/Actelion/openchemlib/pull/197) merged · [Controls](model-audit.md) |
| force-002 | The external restraint writes at offset a. Accumulate at offset 3a. | [PR 198](https://github.com/Actelion/openchemlib/pull/198) merged · [Controls](model-audit.md) |
| shape-003 | A thread copy loses the single-pose mode and similarity settings. Preserve the configured behavior. | [PR 207](https://github.com/Actelion/openchemlib/pull/207) open · [Controls](model-audit.md) |
| io-001 | Both MOL writers lose the minimum of three hydrogens and V2000 shifts the map. Preserve the query and map. | [PR 199](https://github.com/Actelion/openchemlib/pull/199) merged · [Controls](io-audit.md) |
| io-002 | V3000 input silently drops element 17 of an allowed list. Preserve the full list or reject unsupported input. | [PR 200](https://github.com/Actelion/openchemlib/pull/200) merged · [Controls](io-audit.md) |
| io-003 | A V3000 DAT label moves from carbon to oxygen after atom IDs are permuted. Resolve file IDs for labels as for bonds. | [PR 201](https://github.com/Actelion/openchemlib/pull/201) merged · [Controls](io-audit.md) |
| matrix-001 | A nonpositive matrix produces a positive maximum. Return the greatest input value. | [PR 202](https://github.com/Actelion/openchemlib/pull/202) merged · [Controls](matrix-audit.md) |
| matrix-002 | Subset means use the full matrix height. Divide by the number of selected rows. | [PR 203](https://github.com/Actelion/openchemlib/pull/203) merged · [Controls](matrix-audit.md) |
| descriptor-001 | The similarity drops from 0.5 to 0.0 when both count vectors are scaled by 2^29. Scaling both vectors by the same positive factor should preserve 0.5. | [Controls](descriptor-audit.md) · [PR 208](https://github.com/Actelion/openchemlib/pull/208) open |
| descriptor-002 | Changing the original handler also changes the score returned by an existing copy. A thread-safe copy should retain the correction factor it had when created. | [Controls](descriptor-audit.md) · [PR 209](https://github.com/Actelion/openchemlib/pull/209) open |
| descriptor-003 | Both decode overloads throw ArrayIndexOutOfBoundsException on the handler’s own failure marker. The decoded marker should be recognized by calculationFailed(). | [Controls](descriptor-audit.md) · [PR 210](https://github.com/Actelion/openchemlib/pull/210) open |
| interaction-001 | The HBTerm oxygen x gradient at 2.3 Å is −22.5 and metal gradients also reverse for two neighbours. The oxygen x derivative is +7.5 and each metal gradient must agree with finite differences. | [Controls](interaction-audit.md) · [PR 211](https://github.com/Actelion/openchemlib/pull/211) open |
| interaction-002 | At 95 degrees both metal terms give an unweighted carbon x derivative of about +4.72. The carbon x derivative of the metal score should be approximately −28.30. | [Controls](interaction-audit.md) · [PR 211](https://github.com/Actelion/openchemlib/pull/211) open |
| smiles-001 | The SMARTS writer changes a nitrogen and oxygen exclusion into an inclusion list. The query must match carbon and reject nitrogen and oxygen after a round trip. | [Controls](smiles-audit.md) · local review |
| smiles-002 | Mapped SMARTS output drops bond order alternatives and ring restrictions. Atom maps must be preserved without changing which bonds match. | [Controls](smiles-audit.md) · local review |
| smiles-003 | A sign-only SMARTS query is written with two charge signs and read as a charge of magnitude two. The writer's existing unit-charge approximation must emit one sign. | [Controls](smiles-audit.md) · [PR 212](https://github.com/Actelion/openchemlib/pull/212) open |
| alignment-001 | One extra unmapped point shifts four already matching atoms by 1 Å. The mapped RMSD should remain zero when an unmapped point is added. | [Controls](alignment-audit.md) · local review |
| alignment-002 | Multiplying the identity by a 90° rotation gives squared norm 0.75. The unit rotation should be unchanged by the identity. | [Controls](alignment-audit.md) · local review |
| alignment-003 | A 270° rotation around positive z sends the unit x vector to positive y. A 270° rotation should send the unit x vector to negative y. | [Controls](alignment-audit.md) · local review |
| pdb-001 | Both oxygen atoms in terminal glycine receive the name, serial and coordinates of O. The single-bonded oxygen should use the supplied OXT record. | [Controls](pdb-audit.md) · local review |
| pdb-002 | Methanol with a shared carbon and alternate oxygen positions is reduced to carbon alone. One oxygen position and the shared carbon should both be retained. | [Controls](pdb-audit.md) · local review |
| pdb-003 | Cysteine lookup returns null and the peptide link after cysteine is missing in Cys–Gly. The template should resolve for all three spellings and preserve SG, OXT and backbone connectivity. | [Controls](pdb-audit.md) · local review |
| pdb-004 | Extraction throws NoSuchElementException when only ligand or water records are present. Ligand and water groups should be returned without requiring a protein. | [Controls](pdb-audit.md) · local review |
| prediction-001 | A reused predictor returns the previous molecule’s fragment details after a no-match result or cancellation. No previous fragments should be returned when the latest calculation has no details. | [Controls](prediction-audit.md) · local review |
| prediction-002 | A single point is assigned globularity 1, and an exactly collinear unit pair has positive thickness. The existing zero-width guard should return NaN for a point, and a unit line should have zero thickness. | [Controls](prediction-audit.md) · local review |
| pdb-005 | A terminal glycine with four records and no OXT is assembled with five atoms and two copies of the same oxygen. Each supplied atom should occur once, while internal residues should still support peptide bonds. | [Controls](pdb-audit.md) · local review |

## Additional upstream check

On [upstream master at 9cb9923f](https://github.com/Actelion/openchemlib/commit/9cb9923fa12d12cf5bf4cbf466fcb8e04b927f23)
the unmodified build SHA-256 was
f7ee077f46f31777583820544e8f0d2fa6c534a94f3c71b0eb14b87528d59017.
Using this JAR in place of the pin in a separate headless JVM, all 20
SearchReactionTest, DepictionTest and ShapeTest methods passed with no skips.
This reproduces the five new findings. The independent Refute.java probe
also reproduced 16 stale mode switches and 16 rejected bijections.

Scratch copies of the five characterization tests were changed to require
the expected behaviour. Exactly those five failed against master. All 20
then passed with five experimental classes compiled into a temporary
classpath overlay. The changes invalidated both search feature sets when
the mode changed, allowed equality to the highest map number, reset the
depictor color cache after setting RGB, skipped empty-point normalization
and returned the static simple-point decoder result. These combined
experiments establish plausible causes. The five changes were subsequently built and
tested separately and submitted as PRs 190–194. The reaction fix also
rejects zero explicitly. Each PR changes one Java file.

An initial byte equality check on the complete re-encoded volume failed.
AtomicGaussian encodes coordinates at precision 13. The revised scratch
probe retained exact donor encoding, type and center through two cycles
and required atomic coordinate drift below 4/8192 Å over two encodings.
This is exploratory evidence. The pinned tests and tolerances are unchanged.

## Review required

The maintainer or independent scientific reviewer should assess each
contract, impact and scope against the pin, examine the paired controls,
and record a decision with the [review input hashes](../validation/review-inputs.json).
Keep the expected chemistry and the exact historical observation separately.
A merge requires replay on both revisions. It cannot promote an observation
or change the reference lock on its own.

## Additional challenges

The first experimental change to the reaction upper bound exposed a second
condition. If zero is allowed, both unmapped methane and a partial map
with one shared zero are incorrectly accepted. SearchReactionTest now
rejects both. A revised scratch guard also rejected zero. The combined
overlay again passed 20 tests. Direct mapping probes rejected [0], [0,1]
and [1,1] while accepting [1], [1,2] and [7,11]. Exclusion groups and
hydrogen-specific semantics still require review.

Independent headless rendering with librsvg 2.58.0 at 320 by 200 pixels
confirmed that removing the highlighted C changed zero pixels. Recoloring
only that C black changed 113. Removing O changed 148. This confirms the
C was invisible in that rendering.

A separate PheSA replay used two identical four-carbon volumes translated
to their centers of mass. Both had empty point lists. All four fixed-pose
outputs were zero at weights 0 and 0.5. A simple acceptor at (1,2,3) also
lost its center via fromString even with a non-null molecule.

## Replay after merges through PR 204

The [upstream revision after 17 merges](https://github.com/Actelion/openchemlib/commit/ba479e53e5814c38c7c94320ea79e4d56567d33d)
passed 185 portable JUnit methods with corrected assertions for the merged
changes only. The additional local fixes for 17 findings in six domains
were then tested together with corresponding corrected expectations.
All 185 passed again. The test checking the pinned JAR path was excluded.
Both runs reproduced the 36 pilot responses and 52 state traces. This
comparison used local OpenJDK 21 Maven builds. Library changes also
compiled against the Java 8 API. These overlays remain separate from
the reference suite. After the missing OXT case was expanded to all 20 standard amino acids,
a joint patch for pdb-001, pdb-003 and pdb-005 replaced the earlier
two candidates. The same checks passed again on both builds. The joint
build SHA-256 was 27eb549f88425c89c4441b82c2367e00f5837f5d8f5f72beb8639c88e902fa96.

The first two approvals from the local review queue created PRs 208 and
209, 84 seconds apart. The submitted titles, bodies, head commits,
changed paths and blob IDs were checked against the approved copies.
