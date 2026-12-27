# Source and bytecode reconciliation

`python3 scripts/project.py inventory` joins javac's source elements to
ASM declarations from the JAR made by `build-java`. `verify` reruns the
join and compares the full inventory. The pin remains 8b796f0e. The
[generated data](../inventory/generated.json) retain the original source
IDs, erasures, file and line numbers. The compiler, source level and
target version matter for this audit.

## Constructors

All 61 previously unmatched declarations are implicit constructors.
Fifty-eight belong to anonymous classes and three to named local classes,
including [RankObject](https://github.com/Actelion/openchemlib/blob/8b796f0e9e24d0e216baf42419806ed62f863ccf/src/main/java/com/actelion/research/chem/Canonizer.java#L4535).
The compiler passes the enclosing object before the declared arguments and
captured local values afterwards. Reading the synthetic final instance
fields in class-file order preserves the order within each group.
For [BondOrderCalculator](../upstream/openchemlib/src/main/java/com/actelion/research/chem/io/pdb/calc/BondOrderCalculator.java),
the third anonymous class takes an outer instance, a StereoMolecule and
an int, then two booleans, a double and another boolean. Simply inserting
the outer instance misses the final four arguments.

Only an implicit non-public local or anonymous constructor without an
exact direct match may take this path. The expanded descriptor must exist
in the same compiled class. It is consumed once. The scanner records the
binaryConstructor alias and capture names alongside the stable source
signature. The Python check reconstructs it from the
retained field descriptors. Every other signature must resolve directly.

## Compiler output

Of the 1,281 remaining class-file entries without source declarations,
226 are class initializers. The other 1,055 carry the synthetic flag.
The [summary](../inventory/coverage.md) splits them into bridges, accessors,
lambda bodies, synthetic constructors and classes, capture fields, enum
storage and factories, switch tables and assertion flags. Public bridges
remain visible for later interoperability review. None of these classifications
confers behavioral coverage. An unfamiliar binary addition fails verification.

## Resource paths

The original filename scan is a candidate list. It can include comments
and coincidental names. Twenty more paths have specific indirect links.

- [Editor help](../upstream/openchemlib/src/main/resources/html/editor/editor.html)
  refers to 14 images and a stylesheet. Resolve relative names against the HTML file.
- [HiDPIIcon](../upstream/openchemlib/src/main/java/com/actelion/research/gui/hidpi/HiDPIIcon.java#L82)
  selects two high-resolution variants by inserting @2x before the extension.
- [AtomTypeList](../upstream/openchemlib/src/main/java/com/actelion/research/chem/AtomTypeList.java#L84)
  can read the three packaged .typ tables by explicit resource path. This
  records an available loader. It does not establish a default table.

The eight unlinked files are clearButton.png, undoButton.png and the up
and down GIF pairs for ESR, browse and draw. Keep all eight in the resource
hash and scope pending review. All 68 candidate expressions have a javac-resolved
target and mechanism category. This includes 23 additional method, field,
constructor, access and invocation expressions. The scanner deduplicates
matching expression text within each source. It rejects ambiguous targets.
This measures a selected set of call names. Eighteen are classpath calls. The rest include
reflection, native loading, properties, XML providers, file and web
loading, array allocation and matrix factories. Runtime targets supplied
by callers and optional external implementations still require review.

## Negative controls

[Inventory tests](../scripts/test_inventory.py) challenge capture lists,
visibility, implicit status, descriptor substitution, double consumption,
unmatched declarations, unknown binary additions, an unknown loader and a
missing stylesheet. No pre-existing source ID can disappear during regeneration.


A separate ASM review checked that 23,459 class-file IDs partition into
22,178 source matches and 1,281 remaining entries with no overlap.
Sorting constructor field writes by local-variable slot confirmed the
argument order for all 61 aliases. Review probes exposed acceptance of
unknown synthetic methods, nested calls and missing high-resolution files.
Checks now require the pinned access flags and an owner, a source or
inherited method name for bridges, resolved call targets and the two
expected HiDPI assets. All three optional tables were exercised in the
[atom type suite](atom-type-audit.md). This is engineering review only.

## Attributing calls outside the chemistry packages

The first public signature probe exposed a gap in the test index.
`PublicSignatureTest.twoLeaves` ran but had zero attributed calls because
the filter recognized only com.actelion.research and org.openmolecules.
The unmapped-suite check failed as intended. The pinned JAR also includes
Smile and org.machinelearning.

[Evidence](../validation/java/src/main/java/Evidence.java) now checks the
declaring binary name against the compiled JAR, follows test helpers in
the unnamed package, then keeps upstream owners. The source inventory
still checks every resolved descriptor. Comparing both selectors on the
same expanded suite preserved every prior call and added exactly three
targets to twoLeaves. These are the four-argument RegressionTree
constructor taking double[][], double[], int and int, getRoot() and
predict(double[]). No helper or assertion library was added to the map.
