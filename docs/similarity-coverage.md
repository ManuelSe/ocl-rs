# Similarity and comparison coverage

The hosted artifact from run 52504958092 at 7daa8f1 replayed all
2,701 JUnit outcomes and 127 mutants. The reach and domain mutation
reports were identical. The scope report differed in two domains.
A fresh worktree of 7daa8f1 running `python3 scripts/project.py coverage-java`
reproduced the original local scope report byte for byte. Comparing
JaCoCo method and source-line counters narrowed the differences to
these two branches.

| Pinned Java source | Hosted | Local repeat |
| --- | --- | --- |
| SimilarityMulticore.java 309–310 | Both branches, including sleep | No null poll |
| IdentifiedObject.java 136–137 | No greater-than result | Both branches |

Two similarity workers may both see a nonempty queue before one takes
the last item. The second worker can then enter the empty poll branch.
The final matrix and the multiset of returned pairs are tested. Worker
scheduling is not a scientific expectation.

DescriptorGridTest shuffles three distinct IDs before sorting. One of
the six orders can be sorted by comparisons that never see the first
argument greater than the second. The output order and membership are
checked independently. Method coverage matched. Opposite changes to
the totals would have cancelled in a project-wide report.

Run 52507749815 at c0ac853 replayed 2,757 tests with matching method
entry and mutation reports. The only source counter difference was
IdentifiedObject line 136. This time the hosted run took the greater-than
branch and the local one did not.
