import static com.actelion.research.chem.Molecule.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import org.junit.jupiter.api.Test;

class AtomPropertyTest {
  private static Molecule pair() {
    var m = new Molecule(2, 1);
    m.addAtom(6);
    m.addAtom(7);
    m.setAtomX(1, 2);
    m.addBond(0, 1, cBondTypeSingle);
    return m;
  }

  @Test
  void selectionsAndHighlights() {
    var m = pair();
    m.setAtomColor(0, cAtomColorBlue);
    m.setAtomSelection(0, true);
    m.setAtomMarker(1, true);
    assertFalse(m.isSelectedBond(0));
    m.setAtomSelection(1, true);
    assertTrue(m.isSelectedBond(0));
    m.setBondBackgroundHiliting(0, true);
    assertTrue(m.isBondBackgroundHilited(0));
    assertFalse(m.isBondForegroundHilited(0));
    m.setBondForegroundHiliting(0, true);
    m.removeAtomSelection();
    assertFalse(m.isSelectedBond(0));
    assertFalse(m.isSelectedAtom(0));
    assertFalse(m.isSelectedAtom(1));
    assertTrue(m.isMarkedAtom(1));
    m.removeAtomMarkers();
    assertFalse(m.isMarkedAtom(1));
    assertEquals(cAtomColorBlue, m.getAtomColor(0));
    m.removeAtomColors();
    assertEquals(cAtomColorNone, m.getAtomColor(0));
    assertTrue(m.isBondForegroundHilited(0));
    m.removeBondHiliting();
    assertFalse(m.isBondBackgroundHilited(0));
    assertFalse(m.isBondForegroundHilited(0));
    assertEquals(cBondTypeSingle, m.getBondTypeSimple(0));
  }

  @Test
  void mapsAndMetadata() {
    var m = pair();
    Object token = new Object();
    m.setUserData(token);
    m.setMoleculeColor(cAtomColorRed);
    m.setAtomMapNo(0, 10, false);
    m.setAtomMapNo(1, 20, true);
    m.removeAtomMapping(true);
    assertEquals(10, m.getAtomMapNo(0));
    assertEquals(0, m.getAtomMapNo(1));
    m.removeAtomMapping(false);
    assertEquals(0, m.getAtomMapNo(0));
    assertSame(token, m.getUserData());
    assertEquals(cAtomColorRed, m.getMoleculeColor());
    assertFalse(m.deleteSelectedAtoms());
    m.setAtomSelection(0, true);
    assertTrue(m.deleteSelectedAtoms());
    assertEquals(1, m.getAllAtoms());
    assertEquals(7, m.getAtomicNo(0));
    assertEquals(0, m.getAllBonds());
    m.clear();
    assertEquals(0, m.getAllAtoms());
  }

  @Test
  void pickAndCharge() {
    var m = pair();
    assertEquals(1, m.findAtom(2, 0));
    assertEquals(0, m.findBond(1, 0));
    assertEquals(-1, m.findBond(1, 8));
    assertEquals(-1, m.findAtom(9, 9));
    assertFalse(m.changeAtomCharge(9, 9, true));
    assertTrue(m.changeAtomCharge(2, 0, true));
    assertEquals(1, m.getAtomCharge(1));
    assertEquals(3, m.getDefaultMaxValenceUncharged(1));
    assertEquals(1, m.getElectronValenceCorrection(1, 3));
    assertEquals(4, m.getMaxValence(1));
    assertTrue(m.changeAtomCharge(1, false));
    assertEquals(3, m.getMaxValence(1));
    assertArrayEquals(new byte[] {4}, Molecule.getAllowedValences(6));
    m.setAtomAbnormalValence(0, 2);
    assertEquals(2, m.getMaxValenceUncharged(0));
    assertEquals(4, m.getDefaultMaxValenceUncharged(0));
    assertEquals(cAtomRadicalStateS, m.getAtomRadical(0));
    assertFalse(m.changeAtom(0, 6, 0, 2, cAtomRadicalStateS));
    assertTrue(m.changeAtom(0, 8, 0, -1, 0));
    assertEquals(2, m.getMaxValence(0));
  }

  @Test
  void bondOrders() {
    int[] types = {cBondTypeMetalLigand, cBondTypeSingle, cBondTypeDouble, cBondTypeTriple,
        cBondTypeQuadruple, cBondTypeQuintuple};
    for (int order = 0; order < types.length; order++) {
      assertEquals(types[order], Molecule.bondOrderToType(order, false));
      assertEquals(order == 2 ? cBondTypeCross : types[order], Molecule.bondOrderToType(order, true));
      assertEquals(order, Molecule.bondTypeToOrder(types[order]));
    }
    assertEquals(2, Molecule.bondTypeToOrder(cBondTypeCross));
    for (int type : new int[] {cBondTypeDown, cBondTypeUp, cBondTypeDelocalized})
      assertEquals(1, Molecule.bondTypeToOrder(type));
    var m = pair();
    m.setBondType(0, cBondTypeDelocalized);
    assertTrue(m.isDelocalizedBond(0));
    m.setBondType(0, cBondTypeDouble);
    assertFalse(m.isDelocalizedBond(0));
    assertFalse(m.isBondParityUnknownOrNone(0));
    m.setBondParityUnknownOrNone(0);
    assertTrue(m.isBondParityUnknownOrNone(0));
  }
}
