# Catalyst channels in reaction encoding

[CatalystTest](../validation/java/src/test/java/CatalystTest.java) uses
synthetic participants CO and C=O as a serialization fixture. Neither
the reaction nor its catalyst choices are claims about experimental chemistry.
Run `python3 scripts/project.py test-java` on the locked source after setup.

## Channel selection

The five independent bits select mapping, coordinates, drawings, catalysts
and participant ordering. For each of 32 masks and both settings of absolute
coordinates, use zero entries, Pd, Pd/ethylenediamine/Pd and
ethylenediamine/Pd/pyridine. These 256 cases predict count, order and
multiplicity from the input list and bit 8. Check the combined string,
the byte extractor and the decoder with explicit include flags. Default
decoding by option mask excludes catalysts. Absent bytes return null
from the extractor. A second pass through the separate string and byte
fields checks N-15 ammonium, chloride and Pd against atomic numbers
7, 17 and 46, charges +1, −1 and 0, and isotope fields 15, 0 and 0.
The label denotes a mass number. Zero denotes no specified isotope.

Compare canonical identities only for the structural round trip. The
[convenience method](../upstream/openchemlib/src/main/java/com/actelion/research/chem/StereoMolecule.java)
can return null for coordinate-free multi-atom molecules with valid
parities. The option-based overload intentionally skips coordinate
invention. Use a fresh Canonizer for this comparison. No geometric
accuracy is inferred from the presence of an encoded coordinate field.

## State and controls

Insert Ni ahead of Pd. A catalyst-only container is nonempty yet has
zero participants. Change the copied Ni to Pt and remove both entries.
The source retains both atoms in their original order. Omitting the
catalyst field makes the participant encodings identical after removal.
Including it distinguishes them. Reusing a decode target clears old entries.
The [mutations](mutations.md) invert the writer's include bit and replace
the deep copy by a shared reference. File-format handling, absolute
coordinate fidelity and stereochemical catalysts need separate checks.
