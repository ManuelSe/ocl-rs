# Static force fields on acyclic CCD records

Extend the [whole-field protocol](ccd-field-design.md) to MMFF94s.
Retain exactly the selected development rows, both insertion orders,
the default and local electrostatic settings, physical derivatives,
scaling test, energy filter and all previous tolerances. Require
unchanged atom types, topology and all non-quartet families. Use
RDKit 2025.09.3 static parameters on the same paths, project torsions
and planes independently and recombine the seven contributions.
Compare the full field to RDKit separately at the default cutoff.
Record all failures, including any previously diagnosed residuals.

Count selected torsions and out-of-plane terms with a changed
coefficient, including zeroed and newly active terms. Include negative
controls using the standard parameters on the same inputs. Verify
that the original field capture remains byte-identical on the pin.
An acyclic development cohort cannot test the reported aromatic
carbon parameter. MMFF94s+ requires another independent source for its
additional torsion changes and is outside this comparison.
