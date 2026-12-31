# Counting like and opposite biaryl axes

Extend [the repeated-component limit](bond-axis-identity.md).
Use two through five disconnected copies of the same unsymmetrically
substituted biaryl. Each individual component has exactly one defined
biaryl axis. There is no assertion about a physical barrier.

Let k be the number of axes with the second orientation, relative to
the paths bearing Br and I. Without group inversion, k is invariant
under permutation of copies and distinguishes n+1 configurations.
With a common AND group, joint inversion exchanges k with n−k.
The unordered pair of counts determines floor(n/2)+1 classes.
Apply the same equivalence to ordinary OR and preserve the direction
in the opt-in OR mode. Retain separate controls for independent groups
and for a distinct second component.

Use the public setters and rebuild helpers after permutations. Compare
all choices of orientation, atom and bond permutations, and sparse
renamings. Check class splits as well as collisions. Where groups
survive helper rebuilding, the canonical molecule and IDCode reader
must preserve class membership and identifier. Compare unchanged
Java, canonical-007 and an exploratory alternative in isolation.
Do not change any draft until adjacent and integrated checks pass.
