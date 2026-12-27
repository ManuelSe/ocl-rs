import static com.actelion.research.chem.SSSearcher.*;
import static com.actelion.research.chem.SSSearcherWithIndex.*;
import static java.nio.charset.StandardCharsets.US_ASCII;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.descriptor.*;
import java.lang.reflect.InvocationTargetException;
import java.net.URL;
import java.net.URLClassLoader;
import java.util.*;
import org.junit.jupiter.api.Test;

@SuppressWarnings("deprecation")
class IndexedSearchTest {
  private static final boolean PIN = true;

  private static StereoMolecule molecule(String smiles, boolean fragment) throws Exception {
    StereoMolecule mol = new SmilesParser().parseMolecule(smiles);
    mol.setFragment(fragment);
    return mol;
  }

  private record Input(StereoMolecule mol, String code, int[] small, long[] wide) {
    static Input of(String smiles, boolean fragment) throws Exception {
      var mol = molecule(smiles, fragment);
      var s = new SSSearcherWithIndex();
      int[] small = s.createIndex(mol);
      long[] wide = s.createLongIndex(mol);
      assertEquals(16, small.length);
      assertEquals(8, wide.length);
      for (int i = 0; i < 8; i++)
        assertEquals(
            ((long) small[2 * i] << 32) | Integer.toUnsignedLong(small[2 * i + 1]), wide[i]);
      return new Input(mol, mol.getIDCode(), small, wide);
    }

    void load(SSSearcherWithIndex s, int route, boolean legacy) {
      byte[] bytes = code.getBytes(US_ASCII);
      if (legacy) {
        int[] index = route < 3 ? small : null;
        if (mol.isFragment()) {
          switch (route % 3) {
            case 0 -> s.setFragment(mol, index);
            case 1 -> s.setFragment(code, index);
            case 2 -> s.setFragment(bytes, index);
          }
        } else {
          switch (route % 3) {
            case 0 -> s.setMolecule(mol, index);
            case 1 -> s.setMolecule(code, index);
            case 2 -> s.setMolecule(bytes, index);
          }
        }
      } else {
        long[] index = route < 3 ? wide : null;
        if (mol.isFragment()) {
          switch (route % 3) {
            case 0 -> s.setFragment(mol, index);
            case 1 -> s.setFragment(code, index);
            case 2 -> s.setFragment(bytes, index);
          }
        } else {
          switch (route % 3) {
            case 0 -> s.setMolecule(mol, index);
            case 1 -> s.setMolecule(code, index);
            case 2 -> s.setMolecule(bytes, index);
          }
        }
      }
    }
  }

  @Test
  void setterMatrix() throws Exception {
    // Each single C-C edge contributes two directed matches. C-O has only one orientation.
    for (String[] pair :
        new String[][] {
          {"CC", "CCC", "2"}, {"CC", "CC(C)C", "3"}, {"CC", "C1CC1", "3"}, {"CC", "CC.CC", "2"},
          {"CO", "CCO", "1"}, {"OC", "OCC", "1"}, {"CO", "CC=O", "0"}, {"CN", "C.N", "0"}
        }) {
      Input q = Input.of(pair[0], true), m = Input.of(pair[1], false);
      int n = Integer.parseInt(pair[2]);
      int ordered = pair[0].equals("CC") ? n * 2 : n;
      var s = new SSSearcherWithIndex();
      assertNull(s.getMolecule());
      assertFalse(s.isFragmentIndexInMoleculeIndex());
      assertEquals(-1, s.getFirstHittingLongIndexBlockNo());
      assertFalse(s.isFragmentInMolecule());
      assertEquals(0, s.findFragmentInMolecule());
      assertEquals(0, s.findFragmentInMolecule(cCountModeRigorous, cDefaultMatchMode));
      for (boolean legacy : new boolean[] {true, false})
        for (int query = 0; query < 6; query++)
          for (int target = 0; target < 6; target++) {
            q.load(s, query, legacy);
            m.load(s, target, legacy);
            int block = s.getFirstHittingLongIndexBlockNo();
            assertEquals(block == -1, s.isFragmentIndexInMoleculeIndex());
            if (n != 0) assertEquals(-1, block);
            assertEquals(n, s.findFragmentInMolecule());
            assertEquals(n > 0, s.isFragmentInMolecule());
            assertEquals(n > 0, s.isFragmentInMoleculeWithoutIndex());
            assertEquals(n, s.findFragmentInMolecule());
            assertEquals(n, s.findFragmentInMoleculeWithoutIndex(cCountModeOverlapping));
            assertEquals(ordered, s.findFragmentInMolecule(cCountModeRigorous, cDefaultMatchMode));
            if (ordered > 0) assertEquals(ordered, s.getGraphMatcher().getMatchList().size());
            assertEquals(m.code, new Canonizer(s.getMolecule()).getIDCode());
            if (target % 3 == 0) assertSame(m.mol, s.getMolecule());
          }
    }
  }

  @Test
  void bitScreen() {
    var s = new SSSearcherWithIndex();
    for (int i = 0; i < 512; i++) {
      long[] wide = new long[8];
      int[] narrow = new int[16];
      wide[i / 64] = Long.MIN_VALUE >>> (i % 64);
      narrow[i / 32] = Integer.MIN_VALUE >>> (i % 32);
      for (boolean legacy : new boolean[] {true, false}) {
        if (legacy) {
          s.setFragment((StereoMolecule) null, narrow);
          s.setMolecule((StereoMolecule) null, new int[16]);
        } else {
          s.setFragment((StereoMolecule) null, wide);
          s.setMolecule((StereoMolecule) null, new long[8]);
        }
        assertFalse(s.isFragmentIndexInMoleculeIndex());
        assertEquals(i / (legacy ? 32 : 64), s.getFirstHittingLongIndexBlockNo());
        assertFalse(s.isFragmentInMolecule());
        assertEquals(0, s.findFragmentInMolecule());
        assertEquals(0, s.findFragmentInMolecule(cCountModeFirstMatch, cDefaultMatchMode));
        if (legacy) s.setMolecule((StereoMolecule) null, narrow.clone());
        else s.setMolecule((StereoMolecule) null, wide.clone());
        assertTrue(s.isFragmentIndexInMoleculeIndex());
        assertEquals(-1, s.getFirstHittingLongIndexBlockNo());
      }
    }
    assertNull(s.createIndex(null));
    assertNull(s.createLongIndex(null));
  }

  @Test
  void masksAndLazyDecode() throws Exception {
    var q = Input.of("CC", true);
    var m = Input.of("CC(C)C", false);
    for (boolean legacy : new boolean[] {true, false})
      for (int route = 0; route < 6; route++) {
        var s = new SSSearcherWithIndex();
        q.load(s, route, legacy);
        m.load(s, route, legacy);
        var target = s.getMolecule();
        assertSame(target, s.getMolecule());
        target.ensureHelperArrays(Molecule.cHelperNeighbours);
        for (int bits = 0; bits < 16; bits++) {
          boolean[] skip = new boolean[4];
          int leaves = 0;
          boolean centre = false;
          for (int i = 0; i < 4; i++) {
            skip[i] = (bits & (1 << i)) != 0;
            if (target.getConnAtoms(i) == 3) centre = !skip[i];
            else if (!skip[i]) leaves++;
          }
          boolean[] saved = skip.clone();
          int expected = centre ? 2 * leaves : 0;
          assertEquals(
              expected, s.findFragmentInMolecule(cCountModeRigorous, cDefaultMatchMode, skip));
          assertArrayEquals(saved, skip);
          if (expected > 0) {
            var observed = new HashSet<Integer>();
            for (int[] pair : s.getGraphMatcher().getMatchList()) {
              assertFalse(skip[pair[0]] || skip[pair[1]]);
              assertNotEquals(-1, target.getBond(pair[0], pair[1]));
              assertTrue(observed.add(4 * pair[0] + pair[1]));
            }
            assertEquals(expected, observed.size());
          }
        }
        s.stop();
        assertEquals(3, s.findFragmentInMolecule());
      }
  }

  @Test
  void ringExclusion() throws Exception {
    // Five consecutive aromatic carbons must be present without a sixth carbon closing the ring.
    var s = new SSSearcherWithIndex();
    int[] reference = null;
    long[] wide = null;
    for (int excluded = 0; excluded < 6; excluded++) {
      var q = molecule("c1ccccc1", true);
      q.setAtomQueryFeature(excluded, Molecule.cAtomQFExcludeGroup, true);
      var narrow = s.createIndex(q);
      var index = s.createLongIndex(q);
      if (excluded == 0) {
        reference = narrow.clone();
        wide = index.clone();
      }
      assertArrayEquals(reference, narrow);
      assertArrayEquals(wide, index);
      assertEquals(1f, getSimilarityTanimoto(reference, narrow));
      assertEquals(1f, getSimilarityTanimoto(wide, index));
      assertEquals(1f, getSimilarityAngleCosine(reference, narrow));
      assertEquals(6, q.getAllAtoms());
      assertEquals(6, q.getAllBonds());
      assertTrue(q.isExcludeGroupAtom(excluded));
      for (String target :
          new String[] {"n1ccccc1", "c1ccncc1", "c1ccccc1", "n1ccncc1", "C1CCCCC1"}) {
        var m = molecule(target, false);
        int expected = target.chars().filter(c -> c == 'n').count() == 1 ? 1 : 0;
        s.setFragment(q, index);
        s.setMolecule(m, (long[]) null);
        assertEquals(expected, s.findFragmentInMolecule());
        assertEquals(expected, s.findFragmentInMoleculeWithoutIndex(cCountModeOverlapping));
        if (expected != 0) {
          int[] match = s.getGraphMatcher().getMatchList().get(0);
          assertEquals(-1, match[excluded]);
          for (int i = 0; i < 6; i++) if (i != excluded) assertEquals(6, m.getAtomicNo(match[i]));
        }
      }
    }
  }

  private static void checkExclusion(String ring, int excluded, String target, int count)
      throws Exception {
    var q = molecule(ring, true);
    q.setAtomQueryFeature(excluded, Molecule.cAtomQFExcludeGroup, true);
    var m = molecule(target, false);
    var direct = new SSSearcher();
    direct.setMol(q, m);
    assertEquals(count, direct.findFragmentInMolecule());
    var s = new SSSearcherWithIndex();
    s.setFragment(q, (long[]) null);
    s.setMolecule(m, (long[]) null);
    assertEquals(count, s.findFragmentInMolecule());
    if (count > 0) {
      for (int[] match : s.getGraphMatcher().getMatchList()) assertEquals(-1, match[excluded]);
    }
  }

  @Test
  void excludedRingSize() throws Exception {
    // indexed-005. The positive part of an n-cycle with one excluded atom is an (n-1)-atom path.
    for (int n = 3; n <= 7; n++) {
      String path = "C".repeat(n - 1);
      for (int i = 0; i < n; i++) {
        checkExclusion("C1" + path + "1", i, path, PIN ? 0 : 1);
        checkExclusion("C1" + path + "1", i, path + "C", PIN ? 0 : 2);
      }
    }
    checkExclusion("C1CC1C2CC2", 4, "C1CC1CC", PIN ? 0 : 1);
  }

  @Test
  void closureControls() throws Exception {
    for (int n = 3; n <= 8; n++) {
      String path = "C".repeat(n - 1), ring = "C1" + path + "1";
      // A nitrogen closing the path is allowed. A carbon closing it is explicitly excluded.
      checkExclusion(ring, 0, "N1" + path + "1", 1);
      checkExclusion(ring, 0, ring, 0);
      checkExclusion(ring, 0, path.substring(1), 0);
    }
    checkExclusion("C1CCCCCCC1", 0, "CCCCCCC", 1);
    checkExclusion("C1CC1C2CC2", 4, "CCCCC", 0);
    checkExclusion("C1CC1C2CC2", 4, "C1CC1C2CC2", 0);
    var q = molecule("C1CCCCC1", true);
    q.setAtomQueryFeature(0, Molecule.cAtomQFExcludeGroup, true);
    q.setAtomQueryFeature(1, Molecule.cAtomQFRingSize6, true);
    var direct = new SSSearcher();
    direct.setMol(q, molecule("CCCCC", false));
    assertFalse(direct.isFragmentInMolecule());
    direct.setMol(q, molecule("N1CCCCC1", false));
    assertTrue(direct.isFragmentInMolecule());
  }

  @Test
  void countModes() throws Exception {
    var q = Input.of("CC", true);
    var m = Input.of("C1CC1", false);
    // A triangle has three edges, six directed embeddings and one orbit.
    int[] counts = {1, 1, 1, 3, 6, 1};
    for (int mode = 1; mode <= 6; mode++) {
      var graph = new SSSearcher();
      graph.setMol(q.mol, m.mol);
      assertEquals(counts[mode - 1], graph.findFragmentInMolecule(mode, cDefaultMatchMode));
      for (boolean legacy : new boolean[] {true, false}) {
        var s = new SSSearcherWithIndex();
        q.load(s, 1, legacy);
        m.load(s, 2, legacy);
        assertEquals(counts[mode - 1], s.findFragmentInMolecule(mode, cDefaultMatchMode));
        assertEquals(counts[mode - 1], s.findFragmentInMoleculeWithoutIndex(mode));
      }
    }
  }

  private static SSSearcherWithIndex configured(Input q, Input m, int flags, int route) {
    var s = new SSSearcherWithIndex(flags);
    q.load(s, route, false);
    m.load(s, route, false);
    return s;
  }

  @Test
  void constructorMode() throws Exception {
    // indexed-001. Use a fresh matcher for every call to avoid the separate search-001 reuse case.
    for (String[] pair : new String[][] {{"C", "[13CH4]"}, {"N", "[NH4+]"}, {"C=C", "c1ccccc1"}}) {
      var q = Input.of(pair[0], true);
      var m = Input.of(pair[1], false);
      int flags =
          switch (pair[0]) {
            case "C" -> cDefaultMatchMode | cMatchAtomMass;
            case "N" -> cDefaultMatchMode | cMatchAtomCharge;
            default -> cMatchDBondToDelocalized;
          };
      boolean permissive = flags == cMatchDBondToDelocalized;
      for (int route = 0; route < 6; route++) {
        for (int mode = 1; mode <= 6; mode++) {
          int expected = permissive ? new int[] {1, 1, 3, 6, 12, 1}[mode - 1] : 0;
          if (permissive && mode == cCountModeSeparated) {
            // A greedy maximal matching of the six-cycle has two or three edges.
            expected = configured(q, m, flags, route).findFragmentInMolecule(mode, flags);
            assertTrue(expected == 2 || expected == 3);
          }
          int actual = configured(q, m, flags, route).findFragmentInMoleculeWithoutIndex(mode);
          assertEquals(PIN ? (permissive ? 0 : 1) : expected, actual);
        }
      }
    }
  }

  @Test
  void modeControls() throws Exception {
    for (String[] pair :
        new String[][] {
          {"C", "[13CH4]"}, {"N", "[NH4+]"}, {"C", "C"}, {"N", "N"}, {"C=C", "c1ccccc1"}
        }) {
      var q = Input.of(pair[0], true);
      var m = Input.of(pair[1], false);
      for (int flags :
          new int[] {
            cDefaultMatchMode,
            cDefaultMatchMode | cMatchAtomMass,
            cDefaultMatchMode | cMatchAtomCharge,
            cMatchDBondToDelocalized
          }) {
        int n =
            switch (pair[1]) {
              case "[13CH4]" -> (flags & cMatchAtomMass) == 0 ? 1 : 0;
              case "[NH4+]" -> (flags & cMatchAtomCharge) == 0 ? 1 : 0;
              case "c1ccccc1" -> (flags & cMatchDBondToDelocalized) == 0 ? 0 : 6;
              default -> 1;
            };
        assertEquals(n > 0, configured(q, m, flags, 0).isFragmentInMolecule());
        assertEquals(n > 0, configured(q, m, flags, 0).isFragmentInMoleculeWithoutIndex());
        assertEquals(n, configured(q, m, flags, 0).findFragmentInMolecule());
        assertEquals(
            n,
            configured(q, m, cDefaultMatchMode, 0)
                .findFragmentInMolecule(cCountModeOverlapping, flags));
        if (flags == cDefaultMatchMode)
          assertEquals(
              n,
              configured(q, m, flags, 0).findFragmentInMoleculeWithoutIndex(cCountModeOverlapping));
      }
    }
  }

  private static URL origin(Class<?> c) {
    return c.getProtectionDomain().getCodeSource().getLocation();
  }

  @Test
  void coldKeyAccess() throws Exception {
    // indexed-002. Use a cold copy of the class regardless of suite order.
    assertEquals(512, getNoOfKeys());
    for (int key : new int[] {0, 511}) {
      try (var loader =
          new URLClassLoader(
              new URL[] {origin(SSSearcherWithIndex.class), origin(StereoMolecule.class)},
              ClassLoader.getPlatformClassLoader())) {
        var type = loader.loadClass(SSSearcherWithIndex.class.getName());
        var getter = type.getMethod("getKeyFragment", int.class);
        assertEquals(512, type.getMethod("getNoOfKeys").invoke(null));
        if (PIN) {
          var error = assertThrows(InvocationTargetException.class, () -> getter.invoke(null, key));
          assertInstanceOf(NullPointerException.class, error.getCause());
        } else {
          var value = getter.invoke(null, key);
          assertEquals(key == 0 ? 3 : 2, value.getClass().getMethod("getAllAtoms").invoke(value));
        }
        type.getConstructor().newInstance();
        assertNotNull(getter.invoke(null, key));
      }
    }
  }

  @Test
  void keyControls() {
    new SSSearcherWithIndex();
    assertEquals(512, getNoOfKeys());
    for (int i = 0; i < getNoOfKeys(); i++) {
      var key = getKeyFragment(i);
      assertTrue(key.isFragment());
      assertEquals(
          new Canonizer(new IDCodeParser(false).getCompactMolecule(cKeyIDCode[i])).getIDCode(),
          new Canonizer(new StereoMolecule(key)).getIDCode());
    }
    assertThrows(IndexOutOfBoundsException.class, () -> getKeyFragment(-1));
    assertThrows(IndexOutOfBoundsException.class, () -> getKeyFragment(512));
  }

  @Test
  void hexDigits() {
    // indexed-003. Lowercase hexadecimal and invalid characters are not distinguished on the pin.
    String word = "0000000a";
    for (String text : new String[] {word, "0000000G", "0000000:"}) {
      int old =
          switch (text.charAt(7)) {
            case 'a' -> 42;
            case 'G' -> 16;
            default -> 10;
          };
      int[] narrow = PIN ? new int[] {old} : text.equals(word) ? new int[] {10} : null;
      long[] wide = PIN ? new long[] {old} : text.equals(word) ? new long[] {10} : null;
      assertArrayEquals(narrow, getIndexFromHexString(text));
      assertArrayEquals(narrow, getIndexFromHexString(text.getBytes(US_ASCII)));
      String full = "00000000" + text;
      assertArrayEquals(wide, getLongIndexFromHexString(full));
      assertArrayEquals(wide, getLongIndexFromHexString(full.getBytes(US_ASCII)));
    }
    String fp = "0".repeat(120) + word;
    int[] small = new int[16];
    small[15] = PIN ? 42 : 10;
    long[] large = new long[8];
    large[7] = PIN ? 42 : 10;
    assertArrayEquals(small, new DescriptorHandlerFFP512().decode(fp));
    assertArrayEquals(large, new DescriptorHandlerLongFFP512().decode(fp.getBytes(US_ASCII)));
  }

  @Test
  void uppercaseControls() {
    for (int i = 0; i < 16; i++)
      for (int digit = 0; digit < 16; digit++) {
        String text = "0".repeat(i) + "0123456789ABCDEF".charAt(digit) + "0".repeat(15 - i);
        long bits = (long) digit << (4 * (15 - i));
        long[] wide = {bits};
        int[] narrow = {(int) (bits >>> 32), (int) bits};
        assertArrayEquals(wide, getLongIndexFromHexString(text));
        assertArrayEquals(wide, getLongIndexFromHexString(text.getBytes(US_ASCII)));
        assertArrayEquals(narrow, getIndexFromHexString(text));
        assertArrayEquals(narrow, getIndexFromHexString(text.getBytes(US_ASCII)));
        assertEquals(text, getHexStringFromIndex(narrow));
      }
    assertNull(getHexStringFromIndex(null));
    assertNull(getLongIndexFromHexString((byte[]) null));
    assertNull(getIndexFromHexString((byte[]) null));
    for (String text : new String[] {"", "123", "000000000000000"}) {
      assertNull(getIndexFromHexString(text));
      assertNull(getIndexFromHexString(text.getBytes(US_ASCII)));
      assertNull(getLongIndexFromHexString(text));
      assertNull(getLongIndexFromHexString(text.getBytes(US_ASCII)));
    }
  }

  private static void allFragments(String query, String target, int count, int screened)
      throws Exception {
    var q = molecule(query, true);
    var m = molecule(target, false);
    var handler = new DescriptorHandlerAllFragmentsFP();
    long[] qfp = handler.createDescriptor(q);
    long[] mfp = handler.createDescriptor(m);
    var qCopy = qfp.clone();
    var mCopy = mfp.clone();
    assertEquals(32, qfp.length);
    for (int route = 0; route < 6; route++) {
      var s = new SSSearcherWithIndex(handler);
      var qi = route < 3 ? qfp : null;
      var mi = route < 3 ? mfp : null;
      switch (route % 3) {
        case 0 -> {
          s.setFragment(q, qi);
          s.setMolecule(m, mi);
        }
        case 1 -> {
          s.setFragment(q.getIDCode(), qi);
          s.setMolecule(m.getIDCode(), mi);
        }
        case 2 -> {
          s.setFragment(q.getIDCode().getBytes(US_ASCII), qi);
          s.setMolecule(m.getIDCode().getBytes(US_ASCII), mi);
        }
      }
      if (count > 0) {
        assertEquals(screened > 0, s.isFragmentIndexInMoleculeIndex());
        assertEquals(screened > 0, s.getFirstHittingLongIndexBlockNo() == -1);
      }
      assertEquals(screened > 0, s.isFragmentInMolecule());
      assertEquals(screened, s.findFragmentInMolecule());
      assertEquals(screened, s.findFragmentInMolecule(cCountModeOverlapping, cDefaultMatchMode));
      assertEquals(count, s.findFragmentInMoleculeWithoutIndex(cCountModeOverlapping));
      assertArrayEquals(qCopy, qfp);
      assertArrayEquals(mCopy, mfp);
    }
  }

  @Test
  void isolatedQueryAtoms() throws Exception {
    // indexed-004. A query atom may have extra neighbours in the target.
    for (String[] pair :
        new String[][] {
          {"N", "NC=O", "1"},
          {"C", "CC", "2"},
          {"O", "COC", "1"},
          {"Cl", "ClCCl", "2"},
          {"N.C", "CCN", "2"},
          {"N.CO", "NCO", "1"}
        }) {
      int n = Integer.parseInt(pair[2]);
      allFragments(pair[0], pair[1], n, PIN ? 0 : n);
    }
  }

  @Test
  void allFragmentControls() throws Exception {
    allFragments("N", "N", 1, 1);
    allFragments("N", "N.CN", 2, 2);
    allFragments("N", "CC", 0, 0);
    allFragments("CC", "CCC", 2, 2);
    allFragments("CO", "CCO", 1, 1);
    allFragments("CO", "CC=O", 0, 0);
    var s = new SSSearcherWithIndex(new DescriptorHandlerAllFragmentsFP());
    long[] expected = new long[32];
    expected[0] = 1L << 7;
    assertArrayEquals(expected, s.createLongIndex(molecule("N", false)));
    assertArrayEquals(expected, s.createLongIndex(molecule("N", true)));
    var lone = molecule("N", true);
    lone.setAtomQueryFeature(0, Molecule.cAtomQFNoMoreNeighbours, true);
    s.setFragment(lone, (long[]) null);
    s.setMolecule(molecule("CN", false), (long[]) null);
    assertFalse(s.isFragmentIndexInMoleculeIndex());
    assertFalse(s.isFragmentInMolecule());
    assertFalse(s.isFragmentInMoleculeWithoutIndex());
    s.setMolecule(molecule("N", false), (long[]) null);
    assertTrue(s.isFragmentInMolecule());
  }
}
