# Carbon-13 edits on rooted carbon trees

A terminal oxygen or nitrogen fixes a root. A single marked carbon then
distinguishes some sites while leaving others interchangeable. This gives
an independent way to check isotope edits, simple symmetry, protonation
and canonical identity in the same experiment.

## Independent counts

Each carbon has one bond to its parent and zero to three unordered
children. Let A count nonempty rooted carbon trees by number of carbons,
B count zero to two unordered children and D count trees with one mark.
Write A2 and A3 for A evaluated at x² and x³. Counting fixed tuples under
permutations of two or three children gives

```text
B = 1 + A + (A² + A2)/2
A = x (B + (A³ + 3 A A2 + 2 A3)/6)
D = A + x D B
```

The mark is either at the root or in a unique child with up to two
unmarked siblings. At size n the number of edits per terminal state is
n times the coefficient in A. The number of distinct structures is the
coefficient in D. These recurrences check the enumerator independently.
For site equivalence the [generator](../scripts/labelled_trees.py)
sorts the child words recursively and distinguishes marked carbon from
ordinary carbon. The expected words contain no OCL ranks or IDCodes.

## Experiment

The [Java probe](../validation/regression/LabelledTrees.java) compares
the simple symmetry partition of the neutral parent with the word
partition before any edits. For every site it installs carbon-13 and
checks both terminal states of each element, OH and O⁻, NH₂ and NH₃⁺.
It compares the edited object with a reversed fresh build after CIP
preparation. Decoding without inventing coordinates must recover the
marked word, elements, valences, charge, mass and implicit hydrogen
counts. Re-encoding, restoring the charge and removing the label must
each recover the corresponding identity.

Within each size, every word and terminal state must have exactly one
IDCode and vice versa. Tests inject missing, extra and reordered records,
split equivalent sites and collapse different sites or terminal states.

## Reproduction

After building the reference JAR, run from the project environment.

```sh
python3 scripts/test_labelled_trees.py
python3 scripts/labelled_trees.py --carbons 14
cmp reports/labelled-trees.json reports/local/labelled-trees.json
```

| Maximum carbons | Edits | Distinct structures | Scope |
| ---: | ---: | ---: | --- |
| 9 | 12,204 | 10,308 | Routine CI |
| 12 | 233,692 | 199,996 | Extended CI |
| 14 | 1,708,416 | 1,470,276 | Local development |

Both assertion modes on 8b796f0e gave the same [per-size
digests](../reports/labelled-trees.json). A separate assertions-enabled
replay on the combined proposals at tree 18becf9a matched all 14 digests.
The run covers saturated acyclic structures without assigned stereo.
It makes no prediction about stereoisotopic discrimination, equilibrium
protonation or canonical byte stability across library versions.
