# Development protocol for 3PTB redocking

Use the same fixed trypsin example as the [crystal assignment study](crystal-pose.md).
The search receives the native ligand to define the site. Keep this
complex out of any held-out analysis. Use the assembled protein without
waters or separate ions, with the library's likely protonation and
hydrogen assignment. Preserve the prepared receptor coordinates. Use
the nine heavy atoms of BEN for the native reference, with the two
specified graph states of the earlier study. Supply a separately parsed
two-dimensional SMILES for the search. No native MCS constraints.

Use ChemPLP and IdoScore, four initial positions, a grid parameter of
8 Å and 0 or 12 search steps. Request up to four ranked poses. Compare
the original mmCIF frame and the PDB frame under the proper rotation
(x, −y, −z). Repeat in independent JVMs. Retain preparation, search
and representation failures. Report raw output stability separately
from the distribution of scores and distances. No claim of identical
coordinates across files or of converged sampling.

Compute heavy-atom RMSD directly in the receptor frame, without
alignment. Compare all element- and adjacency-preserving assignments
permitting aromatic Kekulé changes. Distinguish the two terminal
nitrogens for the neutral form. Allow their interchange in the
positive form as a separate resonance-aware diagnostic. Report first
and best returned RMSD and count results within 2 Å. This is a
descriptive cutoff chosen before collection. It does not define a
release threshold or evaluate binding affinities. Treat display
coordinates, ligand charge and random state as explicit input choices.
