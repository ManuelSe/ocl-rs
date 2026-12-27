import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.openmolecules.chem.interaction.rf.*;

class RfScoringTest {
  // docking-006
  private static final boolean PIN = true;

  private static RFInteraction waters() {
    var l = new SmilesParser().parseMolecule("O");
    var p = new SmilesParser().parseMolecule("O");
    l.getAtomCoordinates(0).set(0, 0, 0);
    p.getAtomCoordinates(0).set(3.25, 0, 0);
    var list = new RFInteractionList(l, p, false);
    assertEquals(1, list.size());
    return list.get(0);
  }

  private static StereoMolecule alcohol(double x, int sign) {
    var m = new SmilesParser().parseMolecule("CCO");
    m.ensureHelperArrays(Molecule.cHelperRings);
    m.getAtomCoordinates(2).set(x, 0, 0);
    m.getAtomCoordinates(1).set(x - sign, -sign, 0);
    m.getAtomCoordinates(0).set(x - 2 * sign, -sign, 1);
    return m;
  }

  private static RFInteraction alcohols() {
    var list = new RFInteractionList(alcohol(0, 1), alcohol(3.25, -1), false);
    assertEquals(1, list.size());
    return list.get(0);
  }

  private static byte[][][] uniform(int count) {
    var data = new byte[2][36][36];
    for (var layer : data) for (var row : layer) Arrays.fill(row, (byte) count);
    return data;
  }

  private static int key(RFInteraction r) {
    return 65536 * r.getPType() + r.getLType();
  }

  @Test
  void absentGeometryFactor() {
    var water = waters();
    var ethanol = alcohols();
    var kb = RFKnowledgeBase.createEmptyInstance();
    kb.addRFValue(key(water), new RFKnowledgeBase.RFDetail(4, 9, .25f));
    kb.addRFValue(key(ethanol), new RFKnowledgeBase.RFDetail(4, 9, .25f));
    kb.setLigandGeometryDensities(4, uniform(20), new double[] {0, .5}, new double[] {10, 10});
    kb.setProteinGeometryDensities(4, uniform(40), new double[] {0, .5}, new double[] {10, 10});
    double[] u = {-1}, g = {-1};
    double scaled = kb.getRFValue(ethanol, u, g);
    double factor = Math.pow(8, .33);
    assertEquals(6 * factor, scaled, 1e-12);
    double prior = g[0];
    assertEquals(factor, prior, 1e-12);
    assertEquals(6, kb.getRFValue(water, u, g));
    assertEquals(.25, u[0]);
    assertEquals(PIN ? prior : 1, g[0]);
    kb.setLigandGeometryDensities(1, uniform(1), new double[] {0, .5}, new double[] {1, 1});
    g[0] = 42;
    assertEquals(6, kb.getRFValue(water, null, g));
    assertEquals(PIN ? 42 : 1, g[0]);

    // A packaged water–water interaction also lacks both geometry maps.
    g[0] = 13;
    assertTrue(water.getRawRFValue() > 0);
    assertEquals(water.getRawRFValue(), water.getRFValue(u, g));
    assertEquals(water.getRawUncertainty(), u[0]);
    assertEquals(PIN ? 13 : 1, g[0]);
  }

  @Test
  void scaledScoreAndUncertainty() {
    var pair = alcohols();
    assertEquals(4, pair.getL2PGeometryType());
    assertEquals(4, pair.getP2LGeometryType());
    assertEquals(Math.PI / 4, pair.getL2PAngle(), 1e-14);
    assertEquals(Math.acos(-1 / Math.sqrt(3)), pair.getP2LTorsion(), 1e-14);
    assertEquals(.25, pair.getRelDistance());
    var kb = RFKnowledgeBase.createEmptyInstance();
    double[] u = {23}, g = {42};
    assertTrue(Double.isNaN(kb.getRFValue(pair, u, g)));
    assertEquals(23, u[0]);
    assertEquals(42, g[0]);
    kb.addRFValue(key(pair), new RFKnowledgeBase.RFDetail(4, 9, .25f));
    kb.setLigandGeometryDensities(4, uniform(20), new double[] {0, .5}, new double[] {10, 10});
    kb.setProteinGeometryDensities(4, uniform(40), new double[] {0, .5}, new double[] {10, 10});
    double expected = Math.exp(.33 * Math.log(8));
    assertEquals(6 * expected, kb.getRFValue(pair, u, g), 1e-12);
    assertEquals(.25 * expected, u[0], 1e-12);
    assertEquals(expected, g[0], 1e-12);
    assertEquals(6 * expected, kb.getRFValue(pair, null, null), 1e-12);
    String details = kb.getFullRFDetails(pair);
    assertTrue(details.contains("LIG(geo:n1-sp3n2 f:2 "), details);
    assertTrue(details.contains("CAV(geo:n1-sp3n2 f:4 "), details);
  }
}
