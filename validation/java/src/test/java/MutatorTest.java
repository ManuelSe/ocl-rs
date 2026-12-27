import static com.actelion.research.chem.Molecule.*;
import static com.actelion.research.chem.Mutation.*;
import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.parallel.ResourceLock;
import org.junit.jupiter.api.parallel.Resources;

class MutatorTest {
  private static final boolean PIN = true;
  private static final int MODE = AtomTypeCalculator.cPropertiesForMutator;

  private static StereoMolecule mol(String input) {
    SmilesParser p = new SmilesParser();
    p.setRandomSeed(97);
    StereoMolecule m = p.parseMolecule(input);
    m.ensureHelperArrays(cHelperCIP);
    return m;
  }

  private static String id(StereoMolecule m) {
    return new Canonizer(m).getIDCode();
  }

  private static void expect(String expected, StereoMolecule product) {
    product.ensureHelperArrays(cHelperCIP);
    StereoMolecule target = mol(expected);
    assertEquals(target.getAtoms(), product.getAtoms());
    assertEquals(target.getBonds(), product.getBonds());
    assertEquals(id(target), id(product));
    for (int atom = 0; atom < product.getAtoms(); atom++) {
      assertTrue(Double.isFinite(product.getAtomX(atom)));
      assertTrue(Double.isFinite(product.getAtomY(atom)));
    }
  }

  private static Mutator mutator() {
    return new Mutator((String) null);
  }

  private static ArrayList<Mutation> options(Mutator u, StereoMolecule m, int type) {
    return u.generateMutationList(m, type, false);
  }

  private static Mutation only(Mutator u, StereoMolecule m, int type) {
    var options = options(u, m, type);
    assertEquals(1, options.size());
    Mutation choice = options.getFirst();
    assertEquals(type, choice.mMutationType);
    return choice;
  }

  private static StereoMolecule apply(StereoMolecule source, Mutation choice) {
    StereoMolecule result = new StereoMolecule(source);
    mutator().performMutation(result, choice);
    return result;
  }

  private static List<String> descriptions(Mutator u, String input, int type) {
    return options(u, mol(input), type).stream().map(Mutation::toString).toList();
  }

  @Test
  void nullList() {
    if (PIN) assertThrows(NullPointerException.class, () -> new Mutator((AtomTypeList) null));
    else {
      Mutator u = new Mutator((AtomTypeList) null);
      for (int mode :
          new int[] {
            MUTATION_ADD_ATOM, MUTATION_INSERT_ATOM, MUTATION_CHANGE_ATOM, MUTATION_DELETE_ATOM
          }) assertEquals(descriptions(mutator(), "CO", mode), descriptions(u, "CO", mode));
    }
  }

  @Test
  void resourceWeights() throws Exception {
    String name = "/resources/drugbank510.typ";
    Mutator file = new Mutator(name);
    AtomTypeList table = new AtomTypeList(name, MODE);
    Mutator supplied = new Mutator(table);
    var a = options(file, mol("CCO"), MUTATION_ADD_ATOM);
    var b = options(supplied, mol("CCO"), MUTATION_ADD_ATOM);
    assertFalse(a.isEmpty());
    assertEquals(a.size(), b.size());
    for (int i = 0; i < a.size(); i++) {
      assertEquals(a.get(i).toString(), b.get(i).toString());
      assertEquals(a.get(i).mProbability, b.get(i).mProbability);
      assertTrue(a.get(i).mProbability > 0 && Double.isFinite(a.get(i).mProbability));
    }
  }

  @Test
  void records() {
    Mutation empty = new Mutation();
    assertEquals(0, empty.mMutationType);
    assertNull(empty.mAtomList);
    assertEquals("Unknown Mutation", empty.toString());
    int[] path = {3, 2, 1, 0, 4, 5};
    Mutation ring = new Mutation(MUTATION_CLOSE_RING_AND_AROMATIZE, 3, 5, 6, path, 0.5);
    assertSame(path, ring.mAtomList);
    assertEquals(3, ring.mWhere1);
    assertEquals(5, ring.mWhere2);
    assertEquals(6, ring.mSpecifier1);
    assertEquals(0, ring.mSpecifier2);
    assertEquals(0.5, ring.mProbability);
    assertEquals(65535, Mutator.MUTATION_ANY);
    assertEquals(0, Mutator.MUTATION_SHRINK & Mutator.MUTATION_GROW);
    assertEquals(0, (Mutator.MUTATION_SHRINK | Mutator.MUTATION_GROW) & Mutator.MUTATION_KEEP_SIZE);
    Set<String> names = new HashSet<>();
    for (int type = 1; type <= MUTATION_INVERT_PARITY; type <<= 1) {
      Mutation m = new Mutation(type, 7, 8, 9, 10, 0.75);
      assertEquals(10, m.mSpecifier2);
      assertNull(m.mAtomList);
      assertTrue(m.toString().contains("Probability:"));
      assertTrue(names.add(m.toString().split(";")[0]));
    }
  }

  @Test
  @ResourceLock(Resources.SYSTEM_OUT)
  void diagnosticsAndNoChoice() {
    ByteArrayOutputStream out = new ByteArrayOutputStream();
    PrintStream previous = System.out;
    Mutator u = mutator();
    StereoMolecule m = mol("C");
    m.setAtomSelection(0, true);
    ArrayList<Mutation> choices = new ArrayList<>();
    choices.add(new Mutation(MUTATION_CHANGE_ATOM, 0, -1, 7, -1, 1));
    choices.add(new Mutation(MUTATION_ADD_ATOM, 0, -1, 8, 1, 2));
    try (PrintStream capture = new PrintStream(out, true, StandardCharsets.UTF_8)) {
      System.setOut(capture);
      assertNull(u.mutate(m));
      u.printMutationList(choices, true);
      u.printMutationList(choices, false);
    } finally {
      System.setOut(previous);
    }
    String text = out.toString(StandardCharsets.UTF_8);
    assertTrue(text.contains("no possible mutation"));
    assertTrue(text.indexOf("Atom Addition") < text.indexOf("Atom Change"));
    assertTrue(text.lastIndexOf("Atom Change") < text.lastIndexOf("Atom Addition"));
    assertEquals(MUTATION_CHANGE_ATOM, choices.getFirst().mMutationType);
    assertTrue(m.isSelectedAtom(0));
    expect("C", m);
  }

  @Test
  void sizeAndSelection() {
    Mutator u = mutator();
    u.setPreferredSize(2, 3, 4);
    assertTrue(u.generateMutationList(mol("CO"), Mutator.MUTATION_SHRINK, true).isEmpty());
    assertTrue(u.generateMutationList(mol("CCCC"), Mutator.MUTATION_GROW, true).isEmpty());
    assertFalse(options(u, mol("CO"), Mutator.MUTATION_SHRINK).isEmpty());
    assertFalse(options(u, mol("CCCC"), Mutator.MUTATION_GROW).isEmpty());
    StereoMolecule m = mol("CO");
    m.setAtomSelection(1, true);
    for (Mutation a : options(u, m, MUTATION_ADD_ATOM | MUTATION_CHANGE_ATOM))
      assertEquals(0, a.mWhere1);
    assertTrue(
        options(u, m, MUTATION_INSERT_ATOM | MUTATION_CHANGE_BOND | MUTATION_DELETE_ATOM)
            .isEmpty());
    m.setAtomSelection(0, true);
    assertTrue(options(u, m, Mutator.MUTATION_ANY).isEmpty());
    u.mutate(m, new ArrayList<>());
    expect("CO", m);
  }

  @Test
  void allowedAdditions() {
    Mutator u = mutator();
    StereoMolecule m = mol("C");
    int[][] atomNumbers = {{5, 6, 7, 8, 9, 15, 16, 17, 35, 53}, {6, 7, 8, 15, 16}, {6, 7}};
    int[] types = {cBondTypeSingle, cBondTypeDouble, cBondTypeTriple};
    u.setGrowBoost(2.5);
    var choices = options(u, m, MUTATION_ADD_ATOM);
    assertEquals(17, choices.size());
    int index = 0;
    for (int k = 0; k < 3; k++) {
      for (int z : atomNumbers[k]) {
        Mutation a = choices.get(index++);
        assertEquals(0, a.mWhere1);
        assertEquals(types[k], a.mSpecifier2);
        assertEquals(z, a.mSpecifier1);
        assertEquals(2.5, a.mProbability);
        StereoMolecule result = apply(m, a);
        assertEquals(2, result.getAtoms());
        assertEquals(z, result.getAtomicNo(1));
        assertEquals(k + 1, result.getBondOrder(0));
        assertEquals(3 - k, result.getImplicitHydrogens(0));
      }
    }
    expect("C", m);
    assertTrue(options(u, mol("FC(F)(F)F"), MUTATION_ADD_ATOM).isEmpty());
  }

  @Test
  void oneShotAndListConsumption() {
    Mutator u = mutator();
    StereoMolecule m = mol("CCO");
    var unused = u.mutate(m, MUTATION_CUTOUT_ATOM, false);
    assertNotNull(unused);
    assertTrue(unused.isEmpty());
    expect("CO", m);
    var l = options(u, m, MUTATION_INSERT_ATOM);
    assertEquals(5, l.size());
    l.removeIf(c -> c.mSpecifier1 != 7);
    u.mutate(m, l);
    assertTrue(l.isEmpty());
    expect("CNO", m);
    u.mutate(m, l);
    expect("CNO", m);
  }

  @Test
  void withoutReplacement() {
    Mutator u = mutator();
    StereoMolecule source = mol("CO");
    StereoMolecule[] set = u.getMutatedSet(source, MUTATION_INSERT_ATOM, false, 9);
    assertEquals(5, set.length);
    Set<Integer> elements = new TreeSet<>();
    for (StereoMolecule m : set) {
      assertNotSame(m, source);
      assertEquals(3, m.getAtoms());
      assertEquals(2, m.getBonds());
      assertEquals(-1, m.getBond(0, 1));
      assertEquals(2, m.getConnAtoms(2));
      assertTrue(elements.add(m.getAtomicNo(2)));
    }
    assertEquals(Set.of(6, 7, 8, 15, 16), elements);
    set[0].deleteAtom(0);
    assertEquals(3, set[1].getAllAtoms());
    expect("CO", source);
    assertEquals(0, u.getMutatedSet(source, MUTATION_INSERT_ATOM, false, 0).length);
  }

  @Test
  void weightedChoice() throws Exception {
    // No public seed is exposed. Reset the existing generator, preserving its class and defaults.
    var field = Mutator.class.getDeclaredField("mRandom");
    field.setAccessible(true);
    for (long seed : new long[] {0, 1, 4096, 8192, 123456789}) {
      Mutator u = mutator();
      ((Random) field.get(u)).setSeed(seed);
      ArrayList<Mutation> l = new ArrayList<>();
      l.add(new Mutation(MUTATION_CHANGE_ATOM, 0, -1, 7, -1, 0));
      l.add(new Mutation(MUTATION_CHANGE_ATOM, 0, -1, 8, -1, 1));
      l.add(new Mutation(MUTATION_CHANGE_ATOM, 0, -1, 9, -1, 3));
      StereoMolecule m = mol("C");
      boolean oxygen = new Random(seed).nextDouble() < 0.25;
      u.mutate(m, l);
      assertEquals(oxygen ? 8 : 9, m.getAtomicNo(0));
      assertEquals(2, l.size());
      assertEquals(7, l.getFirst().mSpecifier1);
      assertEquals(oxygen ? 9 : 8, l.getLast().mSpecifier1);
    }
  }

  @Test
  void localEdits() {
    Mutator u = mutator();
    StereoMolecule m = mol("CCO");
    for (Mutation a : options(u, m, MUTATION_DELETE_ATOM))
      expect(a.mWhere1 == 0 ? "CO" : "CC", apply(m, a));
    StereoMolecule n = mol("FC(C)C");
    var migration = options(u, n, MUTATION_MIGRATE);
    assertFalse(migration.isEmpty());
    for (Mutation a : migration) expect("FCCC", apply(n, a));
    var reconnect = options(u, n, MUTATION_CUTOUT_SFRAGMENT);
    assertEquals(3, reconnect.size());
    for (Mutation a : reconnect)
      expect(a.mSpecifier1 == 0 || a.mSpecifier2 == 0 ? "FC" : "CC", apply(n, a));
    StereoMolecule ring = mol("C1CCC1");
    var opening = options(u, ring, MUTATION_DELETE_BOND);
    assertFalse(opening.isEmpty());
    for (Mutation a : opening) expect("CCCC", apply(ring, a));
    assertTrue(options(u, m, MUTATION_DELETE_BOND).isEmpty());
    StereoMolecule chain = mol("FCCC");
    expect("FC1CC1", apply(chain, only(u, chain, MUTATION_CLOSE_RING)));
    assertTrue(options(u, mol("C1CC1"), MUTATION_CUTOUT_ATOM).isEmpty());
    StereoMolecule ethane = mol("CC");
    Set<Integer> orders = new HashSet<>();
    for (Mutation a : options(u, ethane, MUTATION_CHANGE_BOND)) {
      StereoMolecule product = apply(ethane, a);
      orders.add(product.getBondOrder(0));
      expect(product.getBondOrder(0) == 2 ? "C=C" : "C#C", product);
    }
    assertEquals(Set.of(2, 3), orders);
  }

  @Test
  void fixedStereoInversion() {
    for (String[] pair :
        new String[][] {{"F[C@@H](Br)Cl", "F[C@H](Br)Cl"}, {"F/C=C/Cl", "F/C=C\\Cl"}}) {
      StereoMolecule m = mol(pair[0]);
      assertNotEquals(id(m), id(mol(pair[1])));
      for (int turn = 0; turn < 2; turn++) {
        Mutation a = only(mutator(), m, MUTATION_INVERT_PARITY);
        assertTrue((a.mWhere1 == -1) ^ (a.mWhere2 == -1));
        mutator().performMutation(m, a);
        expect(pair[1 - turn], m);
      }
    }
    assertTrue(options(mutator(), mol("CO"), MUTATION_INVERT_PARITY).isEmpty());
  }

  @Test
  void elementReplacementAndCharge() {
    StereoMolecule m = mol("CC(C)(C)C");
    var choices = options(mutator(), m, MUTATION_CHANGE_ATOM);
    assertFalse(choices.stream().anyMatch(c -> c.mWhere1 == 1 && c.mSpecifier1 == 8));
    Mutation n =
        choices.stream()
            .filter(c -> c.mWhere1 == 1 && c.mSpecifier1 == 7)
            .findFirst()
            .orElseThrow();
    StereoMolecule p = apply(m, n);
    assertEquals(1, p.getAtomCharge(1));
    expect("C[N+](C)(C)C", p);
    expect("CC(C)(C)C", m);
  }

  private static class CountBias implements MutationBiasProvider {
    StereoMolecule reference;
    final List<StereoMolecule> seen = new ArrayList<>();

    @Override
    public void setBiasReference(StereoMolecule m) {
      reference = m;
      seen.clear();
    }

    @Override
    public double getBiasFactor(StereoMolecule product) {
      assertNotSame(reference, product);
      product.ensureHelperArrays(cHelperRings);
      seen.add(new StereoMolecule(product));
      return product.getAtoms();
    }
  }

  @Test
  void biasControls() {
    Mutator u = mutator();
    CountBias b = new CountBias();
    u.setBiasProvider(b);
    StereoMolecule source = mol("CO");
    var choices = options(u, source, MUTATION_INSERT_ATOM);
    assertSame(source, b.reference);
    assertEquals(5, b.seen.size());
    for (int i = 0; i < choices.size(); i++) {
      assertEquals(3, choices.get(i).mProbability);
      assertEquals(id(apply(source, choices.get(i))), id(b.seen.get(i)));
    }
    u.setBiasProvider(null);
    assertEquals(1, options(u, source, MUTATION_INSERT_ATOM).getFirst().mProbability);
    expect("CO", source);
  }

  @Test
  void deletionBias() {
    Mutator u = mutator();
    CountBias b = new CountBias();
    u.setBiasProvider(b);
    StereoMolecule source = mol("CCO");
    var choices = options(u, source, MUTATION_DELETE_ATOM);
    assertEquals(2, b.seen.size());
    for (int i = 0; i < choices.size(); i++) {
      var a = choices.get(i);
      String left = a.mWhere1 == 0 ? "CO" : "CC";
      String removed = a.mWhere1 == 0 ? "C" : "O";
      expect(PIN ? left + "." + removed : left, b.seen.get(i));
      assertEquals(PIN ? 3 : 2, a.mProbability);
      expect(left, apply(source, a));
    }
  }

  @Test
  void groupBias() {
    Mutator u = mutator();
    CountBias b = new CountBias();
    u.setBiasProvider(b);
    StereoMolecule m = mol("COc1ccccc1");
    Mutation a = only(u, m, MUTATION_DELETE_SUBSTITUENT);
    expect(PIN ? "CO.c1ccccc1" : "c1ccccc1", b.seen.getFirst());
    assertEquals(PIN ? 8 : 6, a.mProbability);
    expect("c1ccccc1", apply(m, a));
    m.setAtomSelection(0, true);
    assertTrue(options(u, m, MUTATION_DELETE_SUBSTITUENT).isEmpty());
  }

  @Test
  void oxygenBias() {
    Mutator u = mutator();
    CountBias b = new CountBias();
    u.setBiasProvider(b);
    StereoMolecule m = mol("CS(N)(=O)=O");
    Mutation a = only(u, m, MUTATION_TOGGLE_AMID_SULFONAMID);
    expect(PIN ? "CC(N)=O.O" : "CC(N)=O", b.seen.getFirst());
    assertEquals(PIN ? 50 : 40, a.mProbability);
    expect("CC(N)=O", apply(m, a));
  }

  @Test
  void swap() {
    for (String s : List.of("Cc1ccnc(Cl)c1", "Clc1cc(C)ccn1")) {
      StereoMolecule m = mol(s);
      Mutator u = mutator();
      CountBias b = new CountBias();
      u.setBiasProvider(b);
      for (int i = 0; i < m.getAtoms(); i++) m.setAtomMapNo(i, i + 1, false);
      String original = id(m);
      var exchange = options(u, m, MUTATION_SWAP_SUBSTITUENT);
      assertEquals(2, exchange.size());
      assertEquals(2, b.seen.size());
      for (int i = 0; i < exchange.size(); i++) {
        Mutation a = exchange.get(i);
        StereoMolecule p = apply(m, a);
        assertEquals(PIN, id(p).equals(original));
        assertNotEquals(original, id(b.seen.get(i)));
        assertEquals(!PIN, id(p).equals(id(b.seen.get(i))));
        for (int j = 0; j < p.getAtoms(); j++) {
          assertEquals(m.getAtomicNo(j), p.getAtomicNo(j));
          assertEquals(m.getAtomMapNo(j), p.getAtomMapNo(j));
        }
        assertEquals(PIN, p.getBond(a.mWhere1, a.mSpecifier1) != -1);
        assertEquals(PIN, p.getBond(a.mWhere2, a.mSpecifier2) != -1);
        assertEquals(!PIN, p.getBond(a.mWhere1, a.mSpecifier2) != -1);
        assertEquals(!PIN, p.getBond(a.mWhere2, a.mSpecifier1) != -1);
      }
      assertEquals(original, id(m));
    }
  }

  @Test
  void swapFilters() {
    var u = mutator();
    assertTrue(options(u, mol("Cc1ccccc1"), MUTATION_SWAP_SUBSTITUENT).isEmpty());
    assertTrue(options(u, mol("CCO"), MUTATION_SWAP_SUBSTITUENT).isEmpty());
    StereoMolecule m = mol("Cc1ccnc(Cl)c1");
    m.setAtomSelection(0, true);
    assertTrue(options(u, m, MUTATION_SWAP_SUBSTITUENT).isEmpty());
  }

  @Test
  void hydrogenMask() {
    for (int site : new int[] {0, 2}) {
      StereoMolecule m = mol("Cc1ccccc1");
      m.addBond(site, m.addAtom(1), cBondTypeSingle);
      m.ensureHelperArrays(cHelperCIP);
      assertEquals(8, m.getAllAtoms());
      assertEquals(7, m.getAtoms());
      Mutation a = only(mutator(), m, MUTATION_DELETE_SUBSTITUENT);
      if (PIN) assertThrows(ArrayIndexOutOfBoundsException.class, () -> apply(m, a));
      else expect("c1ccccc1", apply(m, a));
    }
  }

  @Test
  void implicitAndIsotopeSubstituents() {
    for (String input : List.of("Cc1ccccc1", "[2H]Cc1ccccc1")) {
      StereoMolecule m = mol(input);
      expect("c1ccccc1", apply(m, only(mutator(), m, MUTATION_DELETE_SUBSTITUENT)));
    }
  }

  @Test
  void ringPositions() {
    StereoMolecule m = mol("CC1CCCO1");
    Mutation a = only(mutator(), m, MUTATION_CHANGE_RING);
    StereoMolecule p = apply(m, a);
    p.ensureHelperArrays(cHelperRings);
    assertEquals(PIN ? 2 : 1, p.getBondOrder(p.getBond(0, 1)));
    assertEquals(!PIN, p.isAromaticAtom(1));
    expect(PIN ? "C=C1OCC=C1" : "Cc1ccco1", p);
  }

  @Test
  void pyrrolidine() {
    StereoMolecule m = mol("CN1CCCC1");
    StereoMolecule p = apply(m, only(mutator(), m, MUTATION_CHANGE_RING));
    assertEquals(PIN ? 1 : 0, p.getAtomCharge(1));
    p.ensureHelperArrays(cHelperRings);
    assertEquals(!PIN, p.isAromaticAtom(1));
    if (!PIN) expect("Cn1cccc1", p);
  }

  @Test
  void heterocycleOrder() {
    for (String s : List.of("o1cccc1", "c1ccoc1", "c1ccco1")) {
      StereoMolecule m = mol(s);
      var choices = options(mutator(), m, MUTATION_CHANGE_RING);
      assertEquals(PIN && s.charAt(0) == 'c' ? 0 : 1, choices.size());
      for (Mutation a : choices) expect("O1CCCC1", apply(m, a));
    }
  }

  @Test
  void reversibleRings() {
    for (String[] pair : new String[][] {{"C1CCCCC1", "c1ccccc1"}, {"O1CCCC1", "o1cccc1"}}) {
      StereoMolecule m = mol(pair[0]);
      for (int i = 0; i < 2; i++) {
        mutator().performMutation(m, only(mutator(), m, MUTATION_CHANGE_RING));
        expect(pair[1 - i], m);
      }
      m.setAtomSelection(2, true);
      assertTrue(options(mutator(), m, MUTATION_CHANGE_RING).isEmpty());
    }
  }

  private static class Weights extends AtomTypeList {
    final Map<Long, Double> values = new HashMap<>();
    double other = 1;

    Weights() {
      super(MODE);
    }

    @Override
    public void calculateProbabilities() {}

    @Override
    public double getProbabilityFromType(long key) {
      return values.getOrDefault(key, other);
    }

    void put(String input, int atom, double frequency) throws Exception {
      long key = AtomTypeCalculator.getAtomType(mol(input), atom, MODE);
      values.put(key, frequency);
    }
  }

  @Test
  void uniformFrequencies() {
    Weights w = new Weights();
    w.other = 2.0;
    Mutator u = new Mutator(w);
    StereoMolecule m = mol("CCCCCC");
    var list = options(u, m, MUTATION_CLOSE_RING_AND_AROMATIZE);
    Mutation closure = list.stream().filter(a -> a.mSpecifier1 == 6).findFirst().orElseThrow();
    expect("c1ccccc1", apply(m, closure));
    assertEquals(PIN ? Math.pow(4096, 1.0 / 6) : 1, closure.mProbability);
    assertEquals(1, only(u, mol("O1CCCC1"), MUTATION_CHANGE_RING).mProbability);
  }

  @Test
  void fiveAtomClosure() throws Exception {
    Weights w = new Weights();
    w.put("o1cccc1", 0, 32);
    for (String s : List.of("OCCCC", "CCCCO")) {
      StereoMolecule m = mol(s);
      Mutation a = only(new Mutator(w), m, MUTATION_CLOSE_RING_AND_AROMATIZE);
      assertEquals(5, a.mSpecifier1);
      assertEquals(6, a.mAtomList.length);
      expect("o1cccc1", apply(m, a));
      assertEquals(PIN ? Math.pow(s.startsWith("O") ? 1024 : 32, 1.0 / 6) : 2, a.mProbability);
    }
  }

  @Test
  void substitutedRingWeights() throws Exception {
    Weights w = new Weights();
    for (int i = 1; i <= 6; i++) w.put("Cc1ccccc1", i, 2);
    Mutation a = only(new Mutator(w), mol("CC1CCCCC1"), MUTATION_CHANGE_RING);
    assertEquals(PIN ? Math.pow(32, 1.0 / 6) : 2, a.mProbability);
  }

  @Test
  void toggleProducts() {
    StereoMolecule m = mol("CC(=O)N");
    for (int i = 0; i < 2; i++) {
      Mutation a = only(mutator(), m, MUTATION_TOGGLE_AMID_SULFONAMID);
      assertEquals(10, a.mProbability);
      mutator().performMutation(m, a);
      expect(i == 0 ? "CS(N)(=O)=O" : "CC(N)=O", m);
    }
    assertTrue(options(mutator(), mol("CC(O)N"), MUTATION_TOGGLE_AMID_SULFONAMID).isEmpty());
  }

  @Test
  void oxygenIndices() {
    for (String s : List.of("CC(=O)N", "NS(=O)(=O)C")) {
      StereoMolecule m = mol(s);
      Mutation a = only(mutator(), m, MUTATION_TOGGLE_AMID_SULFONAMID);
      assertEquals(1, a.mWhere1);
      int expected = PIN ? 3 : s.startsWith("C") ? 2 : 3;
      assertEquals(expected, a.mWhere2);
      assertTrue(a.toString().contains("Oxygen:" + (PIN ? 1 : expected) + " "));
      if (!PIN) assertEquals(8, m.getAtomicNo(a.mWhere2));
    }
  }

  @Test
  void neighborWeights() throws Exception {
    Weights w = new Weights();
    w.put("CS(N)(=O)=O", 2, 8);
    Mutator u = new Mutator(w);
    for (String s : List.of("CC(N)=O", "CS(N)(=O)=O")) {
      Mutation a = only(u, mol(s), MUTATION_TOGGLE_AMID_SULFONAMID);
      assertEquals(PIN ? 10 : s.startsWith("CC") ? 20 : 5, a.mProbability);
    }
  }

  @Test
  void swapStereo() {
    // Replacing the ring attachment does not change priority in either fixture.
    // The halogens outrank carbon, and H is last. Atom indices may still cross.
    for (String input : List.of("F[C@H](Cl)c1ccnc(Br)c1", "F/C=C(/Cl)c1ccnc(Br)c1")) {
      for (int seed : new int[] {1, 4}) {
        StereoMolecule m = mol(input);
        Random random = new Random(seed);
        for (int i = 1; i < m.getAllAtoms(); i++) m.swapAtoms(i, random.nextInt(i + 1));
        for (int i = 1; i < m.getAllBonds(); i++) m.swapBonds(i, random.nextInt(i + 1));
        m.invalidateHelperArrays(cHelperAll);
        m.ensureHelperArrays(cHelperCIP);
        var swaps = options(mutator(), m, MUTATION_SWAP_SUBSTITUENT);
        assertEquals(2, swaps.size());
        StereoMolecule p = apply(m, swaps.getFirst());
        p.ensureHelperArrays(cHelperCIP);
        assertEquals(PIN, id(m).equals(id(p)));
        int assigned = 0;
        for (int i = 0; i < m.getAtoms(); i++) {
          int cip = m.getAtomCIPParity(i);
          if (cip == cAtomCIPParityRorM || cip == cAtomCIPParitySorP) assigned++;
          assertEquals(cip, p.getAtomCIPParity(i));
        }
        for (int i = 0; i < m.getBonds(); i++) {
          int cip = m.getBondCIPParity(i);
          if (cip == cBondCIPParityEorP || cip == cBondCIPParityZorM) assigned++;
          assertEquals(cip, p.getBondCIPParity(i));
        }
        assertEquals(1, assigned);
      }
    }
  }
}
