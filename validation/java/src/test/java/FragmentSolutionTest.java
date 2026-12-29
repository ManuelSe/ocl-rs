import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.mcs.BondVector2IdCode;
import com.actelion.research.chem.properties.complexity.*;
import java.util.*;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;
import org.w3c.dom.*;

class FragmentSolutionTest {
  private static final boolean PIN = true;

  private static Set<Integer> selected(IBitArray v) {
    Set<Integer> found = new TreeSet<>();
    for (int i = 0; i < 128; i++) if (v.isBitSet(i)) found.add(i);
    return found;
  }

  @Test
  void poolLifecycle() {
    boolean old = ContainerBitArray.isELUSIVE();
    try {
      ContainerBitArray.setELUSIVE(false);
      assertFalse(ContainerBitArray.isELUSIVE());
      assertThrows(RuntimeException.class, () -> new ContainerBitArray(96, 3));
      var pool = new ContainerBitArray(128, 3);
      assertEquals(3, pool.getCapacity());
      assertEquals(128, pool.getSizeBinaryArray());
      for (int k = 0; k < 3; k++) {
        IBitArray first = pool.get();
        assertTrue(selected(first).isEmpty());
        first.setBit(0);
        first.setBit(64);
        pool.calculateHash(first);
        IBitArray other = pool.getWithCopy((BitArray128) first);
        // Membership is independent of the copied length defect tracked in bitarray-001.
        assertEquals(Set.of(0, 64), selected(other));
        assertTrue(first.equals(other));
        assertEquals(first.hashCode(), other.hashCode());
        other.setBit(127);
        pool.calculateHash(other);
        assertEquals(Set.of(0, 64), selected(first));
        assertTrue(first.isOverlap(other));
        IBitArray last = pool.get();
        last.setBit(63);
        assertFalse(first.isOverlap(last));
        assertEquals(Set.of(0, 1, 2), Set.of(first.getIndex(), other.getIndex(), last.getIndex()));
        assertEquals(0, pool.getAvailable());
        assertThrowsExactly(ContainerBitArray.CapacityReachedError.class, pool::get);
        pool.receycle(other);
        assertEquals(1, pool.getAvailable());
        IBitArray again = pool.get();
        assertEquals(other.getIndex(), again.getIndex());
        assertEquals(0, again.getBitsSet());
        assertTrue(selected(again).isEmpty());
        assertThrows(RuntimeException.class, again::hashCode);
        assertEquals(Set.of(0, 64), selected(first));
        assertEquals(Set.of(63), selected(last));
        pool.reset();
        assertEquals(3, pool.getAvailable());
      }
    } finally {
      ContainerBitArray.setELUSIVE(old);
    }
  }

  @Test
  void masksByInterface() {
    IBitArrayFactory<BitArray128> factory = new BitArray128Factory();
    IBitArray a = factory.getNew(42), b = factory.getNew(43);
    a.setBit(31);
    a.setBit(65);
    b.copyIntoThis(a);
    assertEquals(43, b.getIndex());
    assertTrue(a.equals(b));
    assertTrue(b.isOverlap(a));
    b.reset();
    b.setBit(65);
    b.setBit(127);
    b.add(a);
    assertEquals(Set.of(31, 65, 127), selected(b));
    assertEquals(3, b.getBitsSet());
    factory.calculateHash((BitArray128) b);
    var text = b.write2String();
    assertTrue(text.startsWith("43 " + b.hashCode() + " 4294967296 4611686018427387905 "));
    int hash = b.hashCode();
    b.setHash(BitArray128.HASH_NOT_SET);
    assertThrows(RuntimeException.class, b::hashCode);
    b.setHash(hash);
    assertEquals(hash, b.hashCode());
    assertEquals(Set.of(31, 65), selected(a));
  }

  private static FragmentDefinedByBondsIdCode path(int start) {
    var m = new SmilesParser().parseMolecule("CCCCCC");
    m.ensureHelperArrays(Molecule.cHelperCIP);
    var bits = new BitArray128(start + 8);
    for (int i = start; i < start + 2; i++) bits.setBit(m.getBond(i, i + 1));
    new BitArray128Factory().calculateHash(bits);
    var row = new FragmentDefinedByBondsIdCode(bits);
    row.setIdCode(new BondVector2IdCode(m).getFragmentIdCode(bits));
    row.setFrequency(4);
    assertEquals(2, new IDCodeParser().getCompactMolecule(row.getIdCode()).getBonds());
    return row;
  }

  @Test
  void choices() {
    var left = path(0);
    var next = path(1);
    var right = path(3);
    assertEquals(left.getIdCode(), next.getIdCode());
    assertEquals(left.getIdCode(), right.getIdCode());
    var solution = new MultipleNonOverlapSolution(4, left, 0);
    assertTrue(solution.getContainer().isOverlappingBits(next.getBitArray()));
    assertFalse(solution.getContainer().isOverlappingBits(right.getBitArray()));
    assertEquals("0".repeat(31) + "1", solution.toString());
    assertEquals(List.of(left), solution.getLiNonOverLappingIsomorphSubstruct());
    var copy = new MultipleNonOverlapSolution(solution);
    assertEquals(solution, copy);
    assertFalse(solution.equals(null));
    assertFalse(solution.equals(left));
    assertNotEquals(solution, new MultipleNonOverlapSolution(4, next, 1));
    assertNotSame(solution.getCheckerArray(), copy.getCheckerArray());
    assertNotSame(
        solution.getLiNonOverLappingIsomorphSubstruct(),
        copy.getLiNonOverLappingIsomorphSubstruct());
    assertEquals(4, copy.getContainer().getFrequency());
    assertEquals(8, copy.getContainer().getBitArray().getIndex());
    assertEquals(2, copy.getContainer().getBitsSet());
  }

  private static Document document() throws Exception {
    return DocumentBuilderFactory.newInstance().newDocumentBuilder().newDocument();
  }

  @Test
  void independentCoverage() throws Exception {
    var left = path(0);
    var right = path(3);
    String record = left.write2String();
    var parent = new MultipleNonOverlapSolution(4, left, 0);
    if (PIN) {
      assertThrows(RuntimeException.class, left::write2String);
      var doc = document();
      var failure = assertThrows(RuntimeException.class, () -> parent.getXMLElement(doc));
      assertEquals("Hash was not calculated", failure.getMessage());
    } else {
      assertEquals(record, left.write2String());
      assertEquals("4", parent.getXMLElement(document()).getAttribute("equalIdCodes"));
    }
    var child = new MultipleNonOverlapSolution(parent);
    // The model's only method for accepting another choice has package access.
    var add =
        MultipleNonOverlapSolution.class.getDeclaredMethod(
            "addSolution", FragmentDefinedByBondsIdCode.class, int.class);
    assertTrue(add.trySetAccessible());
    add.invoke(child, right, 3);
    assertTrue(child.getCheckerArray().isBitSet(3));
    assertFalse(parent.getCheckerArray().isBitSet(3));
    assertEquals(List.of(left, right), child.getLiNonOverLappingIsomorphSubstruct());
    assertEquals(List.of(left), parent.getLiNonOverLappingIsomorphSubstruct());
    assertEquals(Set.of(0, 1, 3, 4), selected(child.getContainer().getBitArray()));
    assertEquals(Set.of(3, 4), selected(right.getBitArray()));
    assertEquals(PIN ? 4 : 2, left.getBitsSet());
    assertEquals(PIN ? 4 : 2, parent.getContainer().getBitsSet());
    assertEquals(PIN, parent.getContainer().isOverlappingBits(right.getBitArray()));
    if (!PIN) {
      assertEquals(record, left.write2String());
      var element = child.getXMLElement(document());
      assertEquals(2, element.getElementsByTagName("NonOverlapIsomorph").getLength());
    }
  }

  @Test
  void lookup() {
    int missed = 0;
    for (int i = 0; i < 4; i++) {
      var original = new MultipleNonOverlapSolution(4, path(i), i);
      var copy = new MultipleNonOverlapSolution(original);
      assertEquals(original, copy);
      var keys = new HashSet<MultipleNonOverlapSolution>();
      keys.add(original);
      if (copy.hashCode() != original.hashCode() || !keys.contains(copy) || keys.add(copy))
        missed++;
    }
    assertEquals(PIN, missed > 0);
  }

  @Test
  void decimalXml() throws Exception {
    var seed = path(0);
    var original = new MultipleNonOverlapSolution(4, seed, 0);
    new BitArray128Factory().calculateHash((BitArray128) seed.getBitArray());
    Element root = original.getXMLElement(document());
    assertEquals("MultipleNonOverlapSolution", root.getTagName());
    assertEquals("4", root.getAttribute("equalIdCodes"));
    // Supply the decimal length expected by the reader, independently of bitarray-002.
    String row =
        seed.getIdCode() + "\t4 8 " + seed.getBitArray().hashCode() + " -4611686018427387904 0 2";
    var aggregate = (Element) root.getElementsByTagName("Container").item(0);
    var item = (Element) root.getElementsByTagName("NonOverlapIsomorph").item(0);
    for (String text :
        List.of(aggregate.getAttribute("intVecContainer"), item.getAttribute("isomorph")))
      assertTrue(text.startsWith(row.substring(0, row.length() - 1)));
    aggregate.setAttribute("intVecContainer", row);
    item.setAttribute("isomorph", row);
    var copy = MultipleNonOverlapSolution.readXMLElement(root);
    assertEquals(original, copy);
    assertEquals(Set.of(0, 1), selected(copy.getContainer().getBitArray()));
    assertEquals(1, copy.getLiNonOverLappingIsomorphSubstruct().size());
    var loaded = copy.getLiNonOverLappingIsomorphSubstruct().getFirst();
    assertEquals(seed.getIdCode(), loaded.getIdCode());
    assertEquals(4, loaded.getFrequency());
    assertEquals(2, loaded.getBitsSet());
    assertNotSame(loaded.getBitArray(), copy.getContainer().getBitArray());
  }
}
