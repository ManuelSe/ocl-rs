# MMFF charge assignment and charge balance

[ChargeAssignmentTest](../validation/java/src/test/java/ChargeAssignmentTest.java)
extends the [original charge audit](parameters.md) from pair increments
to molecular charge assignment. Run `python3 scripts/project.py test-java`
after setup. All charges below are in elementary charge units.

## Independent checks

Use SMILES traversal order for heavy atoms. Add explicit H, prepare CIP
helpers and verify zero implicit H. Specify the heavy-atom MMFF type
sequence, assign H types by their parent and environment, and check
each element and coordination against the raw
[MMFF94 tables](../upstream/openchemlib/src/main/resources/resources/forcefield/mmff94).
For all three variants, verify every atomic parameter pair in pbci.csv
and every row and first-type search boundary in bci.csv. The previous
pairwise lookup audit remains separate.

For 91 structures containing 629 atoms, use a sum over **bonds** to
predict the partial charges. Start with a formal vector assigned by
group and charge state. Transfer the signed increment from the lower
type to the higher type, using the exact row for the specified bond
class or the higher minus lower atom parameter for a missing row.
Check both bond typing overloads and both endpoint orders. The
conjugated single bonds in acrolein and glyoxal and the inter-ring
bond in phenylpyridine are explicit class-1 controls.

For this panel, the negative sites distribute half their formal charge
equally among their neighbors. The raw adjustment is 0.5 for terminal
types 32, 35 and 72 and 0.25 for two-coordinate types 62 and 76.
This gives a pairwise transfer calculation independent of the
[Java atom-wise calculation](../upstream/openchemlib/src/main/java/com/actelion/research/chem/forcefield/mmff/type/Charge.java).
Each transfer conserves charge by construction. The sum of the initial
formal vector must therefore be checked independently against the
molecular charge. Check individual formal values to 1e−15 and partial
values and totals to 1e−12. Also check input charge preservation and
fresh results after overwriting a returned array.

The original implementation conserves charge on 79 of these inputs,
covering 561 atoms. Examples include the 13 isolated ion types 87–99,
zwitterionic glycine, ammonium, hydroxide, diazonium and isonitrile
nitrogen, protonation series of phosphate and sulfate, sulfonamides,
perchlorate, guanidinium and five-membered anionic N rings. For
nitrate three equivalent oxygens share −1. Four terminal phosphate
oxygens share −3. A dication with two connected guanidinium groups
has five participating N atoms sharing +2. The resulting +0.4 per
N tests the implementation's conjugation convention. This does not
establish a unique physical allocation of partial charges.

## Mixed terminal groups and force-008

Thioacetate `CC(=O)[S-]` has net charge −1. The heavy types are
1, 3, 7 and 72. The Java formal vector assigns −0.5 to sulfur and
zero elsewhere. Both terminal O and S are counted in the divisor,
but the [atom typing rules](../upstream/openchemlib/src/main/java/com/actelion/research/chem/forcefield/mmff/type/Atom.java)
classify the carbonyl oxygen as type 7. It never receives the other
half. The resulting partial vector also sums to −0.5.

For the three heavy bonds, the signed increments are −0.061,
−0.570 and −0.485. The last is the fallback difference
−0.580 − (−0.095). C–H has zero increment. The carbonyl carbon
therefore has −0.061 + 0.570 + 0.485 before the transfer from sulfur.

| Atom | Pin formal | Pin partial | Proposed formal | Proposed partial |
| --- | ---: | ---: | ---: | ---: |
| Methyl carbon | 0 | 0.061 | 0 | 0.061 |
| Carbonyl carbon | 0 | 0.744 | 0 | 0.494 |
| Oxygen | 0 | −0.570 | 0 | −0.570 |
| Sulfur | −0.5 | −0.735 | −1 | −0.985 |
| Each methyl H | 0 | 0 | 0 | 0 |

**The net charge loss is demonstrated. The allocation is a proposal.**
The candidate follows the local comment that anionic terminal sulfur
can carry a localized charge. Where carbon has a mixture of terminal
types inside and outside the 32/72 assignment, sum the input charges
of just those participating atoms and distribute that sum among them.
This preserves the existing types and tables. The published parameter
values alone do not establish this choice.

The 12 affected checks include three traversals of thioacetate,
a sodium counterion, other carbonyl substituents and mixed carbonate
derivatives. The candidate restores the input totals for all 12.
The alternative representation `CC(=S)[O-]` uses types 1, 3, 16 and
35. Its negative formal charge already resides on oxygen and its
individual charges remain unchanged. No equivalence of the mapped
partial vectors across resonance representations is assumed. Acetate,
dithioacetate, neutral thioacids, thiolate and thiosulfinate also
retain their original results.

## Other applicability limits

Four additional cases probe model scope. Iodide and carbonate
`O=C([O-])[O-]` fail typing. Two other ions or charge-separated
structures receive types but violate charge conservation.

| Input | Relevant types | Input charge | Assigned total |
| --- | --- | ---: | ---: |
| Free azide `[N-]=[N+]=[N-]` | 8, 53, 8 | −1 | 0 |
| Nitrile oxide `CC#[N+][O-]` | 1, 4, 61, 35 | 0 | −1 |

The azide terminal N atoms have no assigned formal charge in this
typing. Type 61 has an explicit positive assignment with a type-42
diazonium neighbor. The nitrile oxide lacks that neighbor. These
unresolved cases are retained separately. No parameter-supported
retyping or charge allocation has been established for them.

## Cross-check and regression evidence

The following optional replay uses the existing
[RDKit comparator](../scripts/charges.py) after the Java build and
tests. It reads the panel from this test source. At the pin the two
captures agreed. RDKit 2025.09.3 matched all 93 typed inputs and 639
atoms, including atom order, H parents, formal charges and the
nonconserving cases. The largest absolute partial charge difference
was zero. Agreement across implementations does not resolve the
balance defects.

```sh
PYTHONPATH=scripts .cache/comparison/bin/python - <<'PY'
import os, re
from charges import compare
from common import java, loads, output, pilot
text = (pilot / 'src/test/java/ChargeAssignmentTest.java').read_text()
ions = re.findall(r'"(.*?)"', text.split("String[] symbols = {")[1].split("};")[0])
panel = ["[" + ion + "]" for ion in ions]
panel += re.findall(r'(?:group|conjugated|new Sample|molecule)\(\s*"([^"]+)"',
                    text.split("void localizedAndBridged")[1])
assert len(set(panel)) == len(panel) == 95
inputs = [s for s in panel if s not in {"[I-]", "O=C([O-])[O-]"}]
cmd = java("ParameterTest", *inputs)
cp = cmd.index("-cp") + 1
cmd[cp] = str(pilot / "target/test-classes") + os.pathsep + cmd[cp]
data = output(*cmd, timeout=60)
assert data == output(*cmd, timeout=60)
records = map(loads, data.splitlines())
checks = [compare(s, row) for s, row in zip(inputs, records, strict=True)]
print(len(checks), sum(x["atoms"] for x in checks), max(x["maxAbsoluteError"] for x in checks))
PY
```

All eight JUnit methods passed twice on 8b796f0e and on replays
against 2026.12.2 and 4a80692d. Only `mixedCarbonGroups` failed
when the corrected expectations alone were substituted. The isolated
candidate passed all eight on each build. A separate sign reversal
in the type-62 positive-neighbor adjustment failed only
`localizedAndBridged` on `C[N-][NH3+]`. The candidate remains subject
to scientific and upstream review.
