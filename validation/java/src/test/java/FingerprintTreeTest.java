import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.StructureSearchDataSource;
import com.actelion.research.chem.hyperspace.BitSetTree;
import com.actelion.research.chem.hyperspace.BitSetTree.*;
import java.io.*;
import java.lang.reflect.Proxy;
import java.util.*;
import org.junit.jupiter.api.Test;

class FingerprintTreeTest {
  private static final boolean PIN = true;

  private static BitSet bits(long value) {
    return BitSet.valueOf(new long[]{value});
  }

  private static BitSetWithRow row(long value, int id) {
    return new BitSetWithRow(bits(value), id);
  }

  private static Node leaf(BitSetWithRow... rows) {
    return new Node(-1, bits(0), bits(0), null, null, Arrays.asList(rows));
  }

  @Test
  void repeatedValues() {
    var rows = List.of(row(3,11), row(3,12), row(3,13));
    for (int n : new int[]{2, 64, 512}) {
      if (PIN) {
        assertThrows(IndexOutOfBoundsException.class, () -> BitSetTree.createTree(rows,n,1));
      } else {
        var index = BitSetTree.createTree(rows,n,1);
        Node[] match = new Node[1];
        assertTrue(index.testSubset(bits(2), match));
        assertEquals(3, match[0].countAll());
        assertArrayEquals(new int[]{11,12,13}, match[0].filterRows(new long[]{2}, 3));
        assertFalse(index.testSubset(bits(4), match));
      }
    }
  }

  @Test
  void fullCube() {
    var rows = new ArrayList<BitSetWithRow>();
    for (int i=0; i<32; i++) rows.add(row(i,1000-i));
    var root = BitSetTree.split_recursively(rows,bits(0),bits(0),5,4,"r",5);
    var tree = BitSetTree.createTree(rows,5,4,5);
    assertFalse(root.isLeaf());
    assertEquals(0, root.depth());
    assertEquals(32, root.countAll());
    for (int q=0; q<64; q++) {
      var query = bits(q);
      var answer = new TreeSet<Integer>();
      for (int f=0; f<32; f++) if ((f & q)==q) answer.add(1000-f);
      var values = new ArrayList<BitSet>();
      root.collectSuperSets(query,values);
      assertEquals(answer.size(), values.size());
      for (var v : values) assertTrue(answer.contains(1000-(v.isEmpty() ? 0 : (int)v.toLongArray()[0])));
      Node[] first = new Node[1];
      assertEquals(!answer.isEmpty(), tree.testSubset(query,first));
      assertEquals(answer.isEmpty(), first[0] == null);
      assertEquals(q == 0,root.checkAllAreSuperset(query));
      var ids = root.filterRows(query.toLongArray(),32);
      assertEquals(answer.size(), ids.length);
      assertEquals(answer, new TreeSet<>(Arrays.stream(ids).boxed().toList()));
      var all = new TreeSet<Integer>();
      var it = root.getSuperSetIterator(query);
      while (it.hasNext()) {
        assertTrue(it.hasNext());
        assertTrue(all.add(it.next().row));
      }
      assertEquals(answer,all);
      assertEquals(bits(q), query);
    }
  }

  @Test
  void resultCap() {
    var root = leaf(row(0,10), row(3,11), row(5,12), row(7,13));
    for (int limit=1; limit<=3; limit++) {
      int count = PIN ? 3 : limit;
      assertArrayEquals(Arrays.copyOf(new int[]{11,12,13},count),root.filterRows(new long[]{1},limit));
      var prior = new ArrayList<>(List.of(row(1,90)));
      root.collectSuperSetsWithRows(bits(1),prior,limit+1);
      assertEquals(1+count,prior.size());
      assertEquals(90,prior.get(0).row);
    }
  }

  @Test
  void limitControls() {
    var root = leaf(row(0,10), row(3,11), row(5,12), row(7,13));
    assertArrayEquals(new int[0],root.filterRows(new long[]{0},0));
    assertArrayEquals(new int[]{11,13},root.filterRows(new long[]{2},2));
    assertArrayEquals(new int[]{13},root.filterRows(new long[]{6},9));
    assertFalse(root.checkAllAreSuperset(bits(1)));
    assertTrue(leaf().checkAllAreSuperset(bits(7)));
  }

  @Test
  void directNext() {
    var it = new SuperSetIterator(leaf(row(0,10),row(1,11)), bits(1));
    if (PIN) {
      assertNull(it.next());
      assertTrue(it.hasNext());
      assertEquals(11,it.next().row);
      assertNull(it.next());
    } else {
      assertEquals(11,it.next().row);
      assertThrows(NoSuchElementException.class,it::next);
    }
    assertFalse(it.hasNext());
  }

  @Test
  void lookAhead() {
    var node = leaf(row(2,1),row(3,2));
    var it = node.getSuperSetIterator(bits(2));
    for (int i=1; i<=2; i++) {
      assertTrue(it.hasNext());
      assertTrue(it.hasNext());
      assertEquals(i,it.next().row);
    }
    assertFalse(it.hasNext());
    assertFalse(it.hasNext());
  }

  private static BitSetTree roundTrip(BitSetTree tree) throws Exception {
    var out = new ByteArrayOutputStream();
    try (var stream = new ObjectOutputStream(out)) { stream.writeObject(tree); }
    try (var stream = new ObjectInputStream(new ByteArrayInputStream(out.toByteArray()))) {
      return (BitSetTree)stream.readObject();
    }
  }

  @Test
  void serialization() throws Exception {
    var tree = BitSetTree.createTree(List.of(row(2,23),row(1,19)),2,1);
    if (PIN) {
      var e = assertThrows(NotSerializableException.class, () -> roundTrip(tree));
      assertEquals(BitSetWithRow.class.getName(),e.getMessage());
    } else {
      var copy = roundTrip(tree);
      Node[] found = new Node[1];
      assertTrue(copy.testSubset(bits(2),found));
      assertArrayEquals(new int[]{23},found[0].filterRows(new long[]{2},5));
    }
  }

  @Test
  void empty() throws Exception {
    var tree = roundTrip(BitSetTree.createTree(List.of(),1,1));
    Node[] found = {leaf()};
    assertFalse(tree.testSubset(new BitSet(),found));
    assertNull(found[0]);
  }

  private static StructureSearchDataSource source(long[][][] fp) {
    return (StructureSearchDataSource)Proxy.newProxyInstance(
        StructureSearchDataSource.class.getClassLoader(),new Class<?>[]{StructureSearchDataSource.class},
        (o,method,args) -> switch (method.getName()) {
          case "getRowCount" -> fp.length;
          case "getStructureCount" -> fp[(int)args[0]].length;
          case "getDescriptorColumn" -> args[0].equals("FragFp") ? 4 : -1;
          case "getDescriptor" -> {
            assertEquals(4,args[0]);
            assertEquals(false,args[3]);
            yield fp[(int)args[1]][(int)args[2]];
          }
          default -> throw new AssertionError(method.getName());
        });
  }

  @Test
  void multipleStructures() {
    var ds = source(new long[][][]{{{1},{2}},{{4}}});
    Node[] result = new Node[1];
    BitSetTree tree = BitSetTree.createFromStructureSearchDataSource(ds,"FragFp",64);
    assertEquals(!PIN,tree.testSubset(bits(2),result));
    if (!PIN) assertArrayEquals(new int[]{0},result[0].filterRows(new long[]{2},5));
    assertFalse(tree.testSubset(bits(3),result));
    var sparse = source(new long[][][]{{},{null},{{8}}});
    if (PIN) {
      assertThrows(ArrayIndexOutOfBoundsException.class, () ->
          BitSetTree.createFromStructureSearchDataSource(sparse,"FragFp",64));
      var missing = source(new long[][][]{{null}});
      assertThrows(NullPointerException.class, () ->
          BitSetTree.createFromStructureSearchDataSource(missing,"FragFp",64));
    } else {
      var index = BitSetTree.createFromStructureSearchDataSource(sparse,"FragFp",64);
      assertTrue(index.testSubset(bits(8),result));
      assertArrayEquals(new int[]{2},result[0].filterRows(new long[]{8},5));
    }
  }

  @Test
  void singleRows() {
    var ds = source(new long[][][]{{{1L<<63,0}},{{0,1}},{{0,1L<<63}}});
    var tree = BitSetTree.createFromStructureSearchDataSource(ds,"FragFp",128,10,5);
    Node[] result = new Node[1];
    for (int i=0; i<3; i++) {
      BitSet q = new BitSet();
      q.set(new int[]{63,64,127}[i]);
      assertTrue(tree.testSubset(q,result));
      assertArrayEquals(new int[]{i},result[0].filterRows(q.toLongArray(),9));
    }
    byte[] bytes = {1,(byte)128};
    for (int i=0; i<18; i++) assertEquals(i==0 || i==15,BitSetTree.isSet(bytes,i));
  }

  @Test
  void emptyBranch() {
    Node parent = new Node(0,bits(0),bits(0),null,null,null);
    parent.setLeft(leaf());
    parent.setRight(new Node(-1,bits(0),bits(1),null,null,List.of(row(1,10),row(3,11))));
    assertEquals(2,parent.countAll());
    assertTrue(parent.checkAllAreSuperset(bits(1)));
    assertEquals(PIN,parent.checkAllAreSuperset(bits(3)));
    assertEquals(PIN,parent.checkAllAreSuperset(bits(5)));
  }

  @Test
  void branches() {
    Node parent = new Node(0,bits(0),bits(0),leaf(row(2,7)),leaf(row(3,8)),null);
    assertFalse(parent.checkAllAreSuperset(bits(1)));
    assertTrue(parent.checkAllAreSuperset(bits(2)));
    assertEquals(7,parent.filterRows(new long[]{2},2)[0]);
    var leaf = BitSetTree.split_recursively(List.of(row(3,10)),bits(4),bits(1),3,1,"r");
    assertTrue(leaf.isLeaf());
    assertEquals(2,leaf.depth());
    assertEquals(10,leaf.getLeafData().get(0).row);
    for (int n : new int[]{0,1}) {
      var rows = BitSetTree.createRandomBitSetWithRow(new Random(7),3,65,n);
      for (int i=0;i<3;i++) {
        assertEquals(i,rows.get(i).row);
        assertEquals(65*n,rows.get(i).bitset.cardinality());
      }
    }
  }
}
