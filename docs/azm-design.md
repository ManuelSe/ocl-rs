# Zinc-associated acetazolamide poses in 3HS4

Use [3HS4](https://www.rcsb.org/structure/3HS4) as a second
development case. Use the LINK record between A 301 Zn and A 701 N1
to select one of three AZM residues. Exclude the other copies from
the site reference. Use [AZM](https://www.rcsb.org/ligand/AZM)
heavy-atom bonds and separate neutral and N1 anionic queries.
No protonation state is inferred from the coordinates.

Repeat the [benzamidine protocol](redocking-protocol.md) with the
following changes. Use detached extraction and three builds (pin,
master 46b34fc3 and combined tree dd248b9c). Check explicitly which
assemblies retain zinc, any native ligand atoms, nearby waters and
glycerol. Keep preparation failures. Where a metal-free or occupied
site results, label it separately and exclude it from interpretations
about zinc coordination. Include one additional preparation with
a separately constructed receptor from protein atoms only and a
single disconnected zinc ion of charge +2. Verify its native position
and the absence of all native ligand atoms. Use each frame as parsed.

Compare the 13 nonhydrogen atoms without alignment. Permit the
two sulfonyl oxygen assignments only. Cross-check by independent
graph matching with element, charge and bond order. Report first
and best RMSD and the distance from N1 to native Zn. Record the
distance to the nearer of the two other AZM copies as a wrong-site
control. Retain all scores and failed slots. Compare two fresh JVMs
per assertion mode. Use descriptive 2 Å RMSD and absolute 0.5 Å
coordination-distance error thresholds. No claim about binding
affinity, metal chemistry or activity is implied.
