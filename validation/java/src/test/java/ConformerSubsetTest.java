import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.*;
import java.util.Collections;
import org.junit.jupiter.api.Test;

class ConformerSubsetTest {
  private static final boolean PIN = true;

  // Each substituent is unique, so decoding may reorder atoms without obscuring correspondence.
  private static ConformerSet quartet() {
    StereoMolecule m = new StereoMolecule();
    int c = m.addAtom(6);
    int[] elements = {9, 17, 35, 53};
    int[][] corners = {{1, 1, 1}, {1, -1, -1}, {-1, 1, -1}, {-1, -1, 1}};
    for (int i = 0; i < 4; i++) {
      int a = m.addAtom(elements[i]);
      m.addBond(c, a, 1);
      m.getAtomCoordinates(a).set(corners[i][0], corners[i][1], corners[i][2]);
    }
    Conformer a = new Conformer(m), b = new Conformer(a).translate(3, -1, 2);
    ConformerSet s = new ConformerSet();
    s.add(a);
    s.add(b);
    s.add(a.createEnantiomer());
    s.add(b.createEnantiomer());
    return s;
  }

  private static Coordinates site(Conformer c, int z) {
    for (int i = 0; i < c.getSize(); i++)
      if (c.getMolecule().getAtomicNo(i) == z) return c.getCoordinates(i);
    throw new AssertionError("missing element " + z);
  }

  private static double volume(Conformer c) {
    Coordinates origin = site(c, 6);
    return site(c, 9).subC(origin).dot(site(c, 17).subC(origin).cross(site(c, 35).subC(origin)));
  }

  private static void roundTrip(ConformerSet input, ConformerSet expected, boolean suffix) {
    String encoded = input.toString();
    assertEquals(suffix, encoded.endsWith(ConformerSet.PLUS_ENANTIOMERS));
    ConformerSet out = new ConformerSet(encoded);
    assertEquals(expected.size(), out.size());
    for (int i = 0; i < out.size(); i++) {
      Conformer before = expected.get(i), after = out.get(i);
      assertEquals(suffix && i >= out.size() / 2, after.isEnantiomer());
      assertEquals(5, after.getSize());
      for (int z : new int[] {6, 9, 17, 35, 53}) {
        // Absolute position has coarser precision than interatomic vectors.
        assertEquals(0, site(before, z).distance(site(after, z)), 0.08);
        assertEquals(
            0,
            site(before, z).subC(site(before, 6)).distance(site(after, z).subC(site(after, 6))),
            0.001);
      }
      assertEquals(volume(before), volume(after), 0.003);
    }
  }

  @Test
  void completePairs() {
    ConformerSet s = quartet();
    assertEquals(4, volume(s.get(0)));
    assertEquals(-4, volume(s.get(2)));
    for (int n = 0; n <= 2; n++) roundTrip(s.getSubset(n), s.getSubset(n), false);
    roundTrip(s, s, true);
    ConformerSet pair = new ConformerSet();
    pair.add(s.get(1));
    pair.add(s.get(3));
    roundTrip(pair, pair, true);
    assertEquals(s.getSubset(2).toString() + ConformerSet.PLUS_ENANTIOMERS, s.toString());
    assertThrows(IndexOutOfBoundsException.class, () -> s.getSubset(5));
    Collections.swap(s, 0, 1);
    Collections.swap(s, 2, 3);
    roundTrip(s, s, true);
    // The coordinates alone must not invent a provenance flag.
    ConformerSet plain = s.getSubset(2);
    plain.add(new Conformer(s.get(2).toMolecule(null)));
    plain.add(new Conformer(s.get(3).toMolecule(null)));
    roundTrip(plain, plain, false);
  }

  @Test
  void reflectedPrefix() {
    ConformerSet s = quartet();
    ConformerSet subset = s.getSubset(3);
    for (int i = 0; i < 3; i++) assertSame(s.get(i), subset.get(i));
    roundTrip(subset, PIN ? s : subset, PIN);
    assertEquals(PIN ? 2 : 0, s.get(0).getMolecule().getAtomZ(0));
  }

  @Test
  void interleavedPairs() {
    ConformerSet s = quartet();
    Collections.swap(s, 1, 2);
    roundTrip(s, PIN ? quartet() : s, PIN);

    ConformerSet mirrors = new ConformerSet();
    mirrors.add(s.get(1));
    mirrors.add(s.get(3));
    // Both are marked. The legacy writer always emits the first pose, then
    // expands its reflection in place of the distinct second pose.
    ConformerSet firstAndReflection = new ConformerSet();
    firstAndReflection.add(s.get(1));
    firstAndReflection.add(s.get(0));
    roundTrip(mirrors, PIN ? firstAndReflection : mirrors, PIN);
  }

  @Test
  void orderAndEdits() {
    for (int axis = 0; axis < 4; axis++) {
      ConformerSet s = quartet();
      if (axis == 3) Collections.swap(s, 2, 3);
      else s.get(2).translate(axis == 0 ? 1 : 0, axis == 1 ? 1 : 0, axis == 2 ? 1 : 0);
      roundTrip(s, PIN ? quartet() : s, PIN);
    }
  }

  private static void checkOrders(String order, String remaining, int[] outcomes) {
    if (!order.isEmpty()) {
      ConformerSet all = quartet(), selected = new ConformerSet();
      for (char digit : order.toCharArray()) selected.add(all.get(digit - '0'));
      String encoded = selected.toString();
      ConformerSet decoded = new ConformerSet(encoded);
      StringBuilder observed = new StringBuilder();
      for (Conformer c : decoded) {
        // Translation puts the second carbon centre at x = 3, reflection reverses the volume.
        int index = site(c, 6).x > 1.5 ? 1 : 0;
        if (volume(c) < 0) index += 2;
        observed.append(index);
      }
      if (order.contentEquals(observed)) outcomes[0]++;
      else if (order.length() < observed.length()) outcomes[1]++;
      else if (order.length() > observed.length()) outcomes[2]++;
      else outcomes[3]++;
      if (!PIN) {
        boolean suffix =
            switch (order) {
              case "02", "13", "0123", "1032" -> true;
              default -> false;
            };
        roundTrip(selected, selected, suffix);
      }
    }
    for (int i = 0; i < remaining.length(); i++)
      checkOrders(
          order + remaining.charAt(i),
          remaining.substring(0, i) + remaining.substring(i + 1),
          outcomes);
  }

  @Test
  void orderedSubsets() {
    int[] outcomes = new int[4];
    checkOrders("", "0123", outcomes);
    // Same sequence, more poses, fewer poses, or same size with different geometry.
    assertArrayEquals(PIN ? new int[] {18, 28, 4, 14} : new int[] {64, 0, 0, 0}, outcomes);
  }
}
