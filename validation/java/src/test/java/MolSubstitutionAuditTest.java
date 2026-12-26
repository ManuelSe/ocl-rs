import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import org.junit.jupiter.api.Test;

class MolSubstitutionAuditTest {
  private static final boolean PIN = true;
  private static final long MORE = cAtomQFMoreNeighbours, EXACT = cAtomQFNoMoreNeighbours;
  private static final int[] LEVELS = {cHelperNone, cHelperNeighbours, cHelperRings,
      cHelperParities, cHelperCIP, cHelperSymmetrySimple, cHelperSymmetryStereoHeterotopicity};
  private static final String[] GROUPS = {"C", "O", "F", "Cl", "Br"};
  private static final int[] Z = {6, 8, 9, 17, 35};

  // No OCL writer is used here. Map 31 is the centre and the ligands have maps 32 onwards.
  private static String input(boolean v3, int degree, int count, boolean reverse) {
    StringBuilder out = new StringBuilder("substitution\n  OCL-RS\n\n");
    if (v3) {
      out.append("  0  0  0  0  0  0              0 V3000\nM  V30 BEGIN CTAB\n");
      out.append("M  V30 COUNTS " + (degree + 1) + " " + degree + " 0 0 0\nM  V30 BEGIN ATOM\n");
    } else {
      out.append("  " + (degree + 1) + "  " + degree + "  0  0  0  0  0  0  0  0999 V2000\n");
    }
    for (int row = 0; row <= degree; row++) {
      int i = reverse ? degree - row : row;
      if (v3) {
        out.append("M  V30 " + (8 + i) + " " + GROUPS[i] + " " + i + " 0 0 " + (31 + i));
        if (i == 0) out.append(" SUBST=" + count);
        out.append('\n');
      } else {
        out.append("    " + i + ".0000    0.0000    0.0000 " + GROUPS[i]
            + " ".repeat(3 - GROUPS[i].length()) + " 0  0  0  0  0  0  0  0  0 " + (31 + i) + "  0  0\n");
      }
    }
    if (v3) out.append("M  V30 END ATOM\nM  V30 BEGIN BOND\n");
    for (int i = 1; i <= degree; i++) {
      if (v3) {
        String pair = reverse ? (8 + i) + " 8" : "8 " + (8 + i);
        out.append("M  V30 " + i + " 1 " + pair + "\n");
      } else {
        String pair = reverse ? (degree + 1 - i) + "  " + (degree + 1) : "1  " + (i + 1);
        out.append("  " + pair + "  1  0  0  0  0\n");
      }
    }
    if (v3) out.append("M  V30 END BOND\nM  V30 END CTAB\n");
    else out.append("M  SUB  1   " + (reverse ? degree + 1 : 1) + (count < 0 ? "  " : "   ") + count + "\n");
    return out + "M  END\n";
  }

  private static StereoMolecule target(int degree) {
    var m = new StereoMolecule();
    m.addAtom(6);
    for (int i = 1; i <= degree; i++) m.addBond(0, m.addAtom(Z[i]), cBondTypeSingle);
    return m;
  }

  private static StereoMolecule parse(MolfileParser parser, String text, int level) {
    var m = new StereoMolecule();
    assertTrue(parser.parse(m, text));
    if (level != cHelperNone) m.ensureHelperArrays(level);
    return m;
  }

  private static boolean matches(StereoMolecule q, StereoMolecule m) {
    var search = new SSSearcher();
    search.setMol(q, m);
    return search.isFragmentInMolecule();
  }

  private static void verify(StereoMolecule q, int degree, long expected) {
    // With no feature the molecule must be explicitly selected as a search fragment.
    if (expected == 0 && !q.isFragment()) q.setFragment(true);
    assertTrue(q.isFragment());
    assertEquals(degree + 1, q.getAllAtoms());
    assertEquals(degree, q.getAllBonds());
    int centre = -1;
    for (int i = 0; i < q.getAllAtoms(); i++) {
      int id = q.getAtomMapNo(i) - 31;
      assertEquals(Z[id], q.getAtomicNo(i));
      if (id == 0) centre = i;
      assertEquals(id == 0 ? expected : 0, q.getAtomQueryFeatures(i) & (MORE | EXACT));
    }
    assertTrue(centre >= 0);
    for (int n = 0; n <= 4; n++) {
      boolean accept = expected == EXACT ? degree == n : expected == MORE ? n > degree : n >= degree;
      assertEquals(accept, matches(q, target(n)));
    }
  }

  @Test void equalToDrawnCount() {
    for (boolean v3 : new boolean[]{false, true}) {
      for (int d = 1; d <= 4; d++) {
        for (boolean reverse : new boolean[]{false, true}) {
          for (int level : LEVELS) {
            var m = parse(new MolfileParser(), input(v3, d, d, reverse), level);
            assertEquals(!PIN || v3, m.isFragment());
            // At full carbon valence the helper removes both redundant flags.
            if (d == 4) m.ensureHelperArrays(cHelperNeighbours);
            verify(m, d, d == 4 ? 0 : PIN ? (v3 ? MORE : 0) : EXACT);
          }
        }
      }
    }
  }

  @Test void neighboursAndReuse() {
    var parser = new MolfileParser();
    for (boolean v3 : new boolean[]{true, false}) {
      for (int d = 1; d <= 3; d++) {
        for (boolean reverse : new boolean[]{false, true}) {
          for (int count : new int[]{d + 1, 0, v3 ? -1 : -2}) {
            var m = parse(parser, input(v3, d, count, reverse), cHelperCIP);
            long mask = count == 0 ? 0 : count < 0 ? EXACT : MORE;
            verify(m, d, mask);
            for (boolean out : new boolean[]{false, true}) {
              String text = out ? new MolfileV3Creator(m, false).getMolfile()
                  : new MolfileCreator(m, false).getMolfile();
              verify(parse(parser, text, cHelperCIP), d, mask);
            }
          }
        }
      }
    }
  }

  @Test void doubleBondAndTwoConstraints() {
    for (int order : new int[]{1, 2}) {
      String text = input(true, 1, 1, true).replace("0 0 32\n", "0 0 32 SUBST=1\n")
          .replace("M  V30 1 1 9 8", "M  V30 1 " + order + " 9 8");
      var q = parse(new MolfileParser(), text, cHelperCIP);
      for (int i = 0; i < 2; i++) assertEquals(PIN ? MORE : EXACT, q.getAtomQueryFeatures(i) & (MORE | EXACT));
      assertEquals(order, q.getBondOrder(0));
      assertEquals(!PIN, matches(q, new SmilesParser().parseMolecule(order == 1 ? "CO" : "C=O")));
      if (order == 1) assertEquals(PIN, matches(q, new SmilesParser().parseMolecule("CCOC")));
    }
  }

  @Test void plainHydrogenAndSix() {
    String text = input(true, 2, 1, false).replace("10 F ", "10 H ");
    var m = parse(new MolfileParser(), text, cHelperCIP);
    assertEquals(PIN ? MORE : EXACT, m.getAtomQueryFeatures(0) & (MORE | EXACT));
    assertEquals(!PIN, matches(m, target(1)));
    assertEquals(PIN, matches(m, target(2)));
    for (int d : new int[]{5, 6}) {
      StringBuilder block = new StringBuilder("six\n  OCL-RS\n\n  0  0  0  0  0  0              0 V3000\n");
      block.append("M  V30 BEGIN CTAB\nM  V30 COUNTS " + (d + 1) + " " + d + " 0 0 0\nM  V30 BEGIN ATOM\n");
      block.append("M  V30 1 " + (d == 5 ? "P" : "S") + " 0 0 0 0 SUBST=" + d + "\n");
      for (int i = 2; i <= d + 1; i++) block.append("M  V30 " + i + " F " + i + " 0 0 0\n");
      block.append("M  V30 END ATOM\nM  V30 BEGIN BOND\n");
      for (int i = 1; i <= d; i++) block.append("M  V30 " + i + " 1 1 " + (i + 1) + "\n");
      var q = parse(new MolfileParser(), block + "M  V30 END BOND\nM  V30 END CTAB\nM  END\n", cHelperCIP);
      assertTrue(q.isFragment());
      assertEquals(PIN ? MORE : d == 5 ? EXACT : 0, q.getAtomQueryFeatures(0) & (MORE | EXACT));
      assertEquals(!PIN, matches(q, new SmilesParser().parseMolecule(d == 5 ? "FP(F)(F)(F)F" : "FS(F)(F)(F)(F)F")));
    }
  }

  @Test void neighbourKinds() {
    String shell = input(true, 2, 2, true);
    for (String variant : new String[]{"D", "H 2 0 0 33 CHG=-1", "Fe", "H"}) {
      boolean metal = variant.equals("Fe");
      boolean ordinary = variant.equals("H");
      String label = variant.startsWith("H ") ? variant : variant + " 2 0 0 33";
      String text = shell.replace("F 2 0 0 33", label);
      if (metal) text = text.replace("M  V30 2 1 10 8", "M  V30 2 9 10 8");
      var m = parse(new MolfileParser(), text, cHelperCIP);
      int centre = -1;
      for (int i = 0; i < m.getAllAtoms(); i++) if (m.getAtomMapNo(i) == 31) centre = i;
      assertTrue(centre >= 0);
      assertEquals(metal || ordinary ? 1 : 2, m.getConnAtoms(centre));
      assertEquals(PIN || metal || ordinary ? MORE : EXACT, m.getAtomQueryFeatures(centre) & (MORE | EXACT));
    }
  }

  @Test void isotopeRecordOrder() {
    String shell = input(false, 2, 2, false).replace(" F   0 ", " H   0 ");
    String sub = "M  SUB  1   1   2\n", iso = "M  ISO  1   3   2\n";
    assertTrue(shell.contains(sub));
    for (String records : new String[]{sub + iso, iso + sub}) {
      var q = parse(new MolfileParser(), shell.replace(sub, records), cHelperCIP);
      assertEquals(1, q.getAtomicNo(2));
      assertEquals(2, q.getAtomMass(2));
      assertEquals(2, q.getConnAtoms(0));
      assertEquals(PIN ? 0 : EXACT, q.getAtomQueryFeatures(0) & (MORE | EXACT));
    }
  }
}
