import static com.actelion.research.chem.NamedSubstituents.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.util.Locale;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.parallel.ResourceLock;
import org.junit.jupiter.api.parallel.Resources;

class NamedGroupTest {
  private static final boolean PIN = true;

  private static void attach(String name, String expected) {
    var group = getSubstituent(name);
    assertNotNull(group, name);
    int attachments = 0;
    for (int i = 0; i < group.getAllAtoms(); i++)
      if (group.getAtomicNo(i) == 0) attachments++;
    assertEquals(1, attachments, name);
    var m = new StereoMolecule();
    m.addAtom(6);
    m.addSubstituent(group, 0);
    assertEquals(new SmilesParser().parseMolecule(expected).getIDCode(), m.getIDCode(), name);
  }

  @Test
  void allyl() {
    assertEquals("Allyl", identify("ally"));
    if (PIN) {
      assertEquals("Al", getSubstituentIDCode("Allyl"));
      assertThrows(ArrayIndexOutOfBoundsException.class, () -> getSubstituent("Allyl"));
    } else {
      attach("Allyl", "CCC=C");
      var g = getSubstituent("Allyl");
      assertEquals(4, g.getAllAtoms());
      assertEquals(3, g.getAllBonds());
      assertEquals(getSubstituentIDCode("Allyl"), new Canonizer(g).getIDCode());
    }
  }

  @Test
  void namesAndPrefixes() {
    assertNull(identify(null));
    assertNull(identify(""));
    assertNull(identify("zzzz"));
    assertEquals("", identify("Al"));
    assertTrue(isValidSubstituentNameStart("Al"));
    assertFalse(isValidSubstituentNameStart("zzzz"));
    assertEquals("Alloc", identify("allO"));
    assertEquals("Bz", identify("bz"));
    assertNull(getSubstituent("zzzz"));
    assertNull(getSubstituentIDCode("Al"));
    attach("Methyl", "CC");
    attach("Ethyl", "CCC");
    attach("i-Butyl", "CCC(C)C");
    attach("s-Butyl", "CC(C)CC");
    attach("cPropyl", "CC1CC1");
    attach("phenyl", "Cc1ccccc1");
  }

  @Test
  void aliases() {
    for (String name : new String[] {"NO2", "Nitro", "tButyl", "tBu"}) {
      if (PIN) {
        assertNull(getSubstituentIDCode(name));
        assertNull(getSubstituent(name));
        assertNotEquals(name, identify(name));
      } else {
        assertEquals(name, identify(name));
        attach(name, name.startsWith("t") ? "CC(C)(C)C" : "C[N+](=O)[O-]");
      }
    }
    assertEquals(PIN ? null : "Nitro", identify("nitr"));
    assertEquals(PIN ? "tButyl,tBu" : "tBu", identify("t-Bu"));
  }

  @Test
  void existingAliases() {
    for (String pair : new String[] {"Benzyl Bn", "Benzoyl Bz", "Tosyl Ts", "TBDMS TBS",
        "BOM BzOM", "Butyl nButyl", "nPropyl Propyl", "MPM PMB", "Piv Pv"}) {
      String[] names = pair.split(" ");
      assertNotNull(getSubstituentIDCode(names[0]));
      assertEquals(getSubstituentIDCode(names[0]), getSubstituentIDCode(names[1]));
      assertNotSame(getSubstituent(names[0]), getSubstituent(names[1]));
    }
    attach("Bn", "CCc1ccccc1");
    attach("Bz", "CC(=O)c1ccccc1");
  }

  @Test
  @ResourceLock(Resources.LOCALE)
  void localeIndependent() {
    Locale saved = Locale.getDefault();
    Locale display = Locale.getDefault(Locale.Category.DISPLAY);
    Locale format = Locale.getDefault(Locale.Category.FORMAT);
    try {
      Locale.setDefault(Locale.forLanguageTag("tr-TR"));
      assertEquals(PIN ? null : "iPropyl", identify("I-PROPYL"));
      assertEquals(!PIN, isValidSubstituentNameStart("I-PRO"));
      assertEquals(!PIN, getSubstituent("I-PROPYL") != null);
    } finally {
      Locale.setDefault(saved);
      Locale.setDefault(Locale.Category.DISPLAY, display);
      Locale.setDefault(Locale.Category.FORMAT, format);
    }
  }

  @Test
  void ordinaryCase() {
    assertEquals("iPropyl", identify("i-propyl"));
    attach("i-propyl", "CC(C)C");
    assertEquals("iPropyl", identify("i-pro"));
  }

  @Test
  void optionalFields() {
    var empty = new StructureInfo();
    assertNull(empty.getName());
    assertNull(empty.getDensity());
    var absent = new StructureInfo("a", "b", null, Float.NaN, null);
    assertEquals("a", absent.getName());
    assertEquals("b", absent.getId());
    assertNull(absent.getComment());
    assertNull(absent.getPurity());
    assertNull(absent.getData(StructureInfo.FLD_DENSITY));
    var info = new StructureInfo("a", "b", "text", 1.25f, "99%");
    assertEquals("1.25", info.getDensity());
    assertEquals("99%", info.getPurity());
    assertEquals("text", info.getComment());
    Object token = new Object();
    info.setData("extra", token);
    assertSame(token, info.getData("extra"));
    info.setData(StructureInfo.FLD_ID, 12);
    assertEquals("12", info.getId());
  }
}
