# Two ring labels at a bridgehead

[BridgeheadTest](../validation/java/src/test/java/BridgeheadTest.java)
defines three bridges between two CH groups. In one direction each
bridge has the form X–CH₂ with X = S, O or NH. In the other each is
CH₂–X. At the first bridgehead S precedes O, then N, then H by
atomic number. At the other bridgehead the three carbons tie, then
the same order is obtained from their attached atoms. The two
bridgeheads have opposite configurations when both H atoms point
outwards. They cannot be exchanged by a graph symmetry because
their immediate neighbours differ.

At the initial atom the virtual H is first, then the two numbered
neighbours, then the outgoing one. With bridges sorted by priority
this order is odd, so @ gives R. At the other end the incoming one
precedes the two closure paths and H is last. This is an even
rotation of the three heavy neighbours. Reverse the second marker
if the paths for 1 and %12 are exchanged. Reverse both markers
for an odd bridge permutation or a change of start atom.

Six permutations, two start atoms, two branch orders and both
hands give 48 molecular presentations. The product uses the same
hand or the mirror with another order and traversal. For 96
reactions compare the initial parse and three native decodes.
Use all fields, maps alone and maps with generated coordinates.
Check the eight element-to-map assignments, nine bonds, H counts,
absolute labels, ESR, pseudo flags and IDCode relationships.
The large maps 300 and 999 exercise multiple digits.

Pin, master and combined tree 098ae4f9 passed all 768 participant
checks per build with and without assertions. A separate
[RDKit check](../scripts/check_bridgehead.py) on the generated text
clears atom maps before CIP assignment. Version 2025.09.3 recovered
all 96 labels and exactly two identities.

Use the project test command. For the independent check compile
the driver against the JUnit test classes, the reference jar and
JUnit. Use the comparison Python environment.

```bash
javac -proc:none -cp "$CP" -d "$out" validation/differential/BridgeheadForms.java
java -ea -cp "$out:$CP" BridgeheadForms | python scripts/check_bridgehead.py
```
