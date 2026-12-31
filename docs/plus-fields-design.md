# MMFF94s+ field changes

Exercise all eleven [MMFF94s+ overrides](mmff-torsion-variants.md)
through the public force field. Restrict the calculation to torsions.
Use every single bond between separate fragments on the selected
molecules whose central types are affected. Include every terminal
combination at those bonds. For the two aromatic linkages between
rings use class 1, otherwise class 0. Check each nonzero static
coefficient against RDKit and check zero or absent terms directly.
For these paths the only single-ended override is the carbonyl oxygen
at the cyclopropyl linkage. Use exact rows before the oxygen match
and that match before a double wildcard. Count overridden and
unchanged paths, including exact entries masking changed defaults.

Use 16 synthetic Cartesian frames per molecule. These points are for
testing differentiation, not experimental structures or energy minima.
Draw independently in a cube of side 6 Å using Python random seed
193807. Skip frames with any two points closer than 0.3 Å, any terminal
projection below 0.25 Å, or absolute torsion cosine above 0.9999.
Keep the initial settings and report all rejected draws. Map atoms
back into input order under both forward and reverse insertion.
Require agreement between JVM runs with assertions enabled and disabled.

Compare the change in public energy and each derivative against
the projected sum of coefficient differences on the affected paths.
Use the analytic formula and absolute-sum scales of the
[quartet study](ccd-quartet.md). Require absolute error below
2e−10 times the corresponding scale (minimum one). Check reported
scales separately, expecting 0.1 for these torsion-only fields.
Preserve mismatches. Test both direction orders for every change.
Use the unchanged static variant as a negative control for each
changed key. Check that deleting any one override changes at least
one expected energy by more than the same bound. This is a contract
for the pinned tables. No accuracy claim is made for the parameters.
