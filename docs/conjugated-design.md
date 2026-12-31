# Perturb one shared direction in a conjugated chain

Use the [mapped grant source](grant-stereo.md) and the development
selection, limits and local rules for [substituted sites](branched-design.md).
Include CH=CH as well. Require three or more explicit directions on
each side and unchanged outer map sets at selected sites. Look for
two selected carbon double bonds connected by a directed single bond.
Require this to be the only explicit direction at each of its ends.
On each side separately, complement each such shared mark once in
a fresh copy. Retain the source as a paired control.

Both neighboring double bonds must exchange same and opposite sides.
All other selected sites and the other reaction role must be preserved.
Check these predictions through an independent RDKit read, then through
the five [Java stages](branched-grants.md) including the simultaneous
complement of all directions. Keep discrepancies. Characterize behavior
on perturbed strings separately from the original patent examples.
Changes to the notation do not imply a chemical transformation.
