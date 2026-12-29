import com.actelion.research.chem.*;
import com.actelion.research.chem.io.SDFileParser;
import java.io.StringReader;
import java.util.*;

public class ReviewNitro {
  record Bond(int a, int b, int order) {}

  record Entry(String name, String symbols, List<Bond> bonds, int[] sites) {}

  static List<Entry> cases() {
    var cases = new ArrayList<Entry>();
    cases.add(
        new Entry(
            "nitroethane", "CCNOO", List.of(new Bond(0, 1, 1), new Bond(1, 2, 1)), new int[] {2}));
    cases.add(
        new Entry(
            "methyl-nitrate",
            "CONOO",
            List.of(new Bond(0, 1, 1), new Bond(1, 2, 1)),
            new int[] {2}));
    for (int i : new int[] {-1, 1, 2, 3}) {
      var edges = new ArrayList<Bond>();
      for (int b = 0; b < 6; b++) edges.add(new Bond(b, (b + 1) % 6, b % 2 + 1));
      edges.add(new Bond(0, 6, 1));
      if (i != -1) edges.add(new Bond(i, 9, 1));
      cases.add(
          new Entry(
              i == -1 ? "nitrobenzene" : "dinitro-" + i,
              "CCCCCCNOO" + (i == -1 ? "" : "NOO"),
              edges,
              i == -1 ? new int[] {6} : new int[] {6, 9}));
    }
    var oxide = new ArrayList<Bond>();
    for (int b = 0; b < 6; b++) oxide.add(new Bond(b, (b + 1) % 6, 4));
    oxide.add(new Bond(0, 6, 1));
    cases.add(new Entry("pyridine-oxide", "NCCCCCO", oxide, new int[] {}));
    return cases;
  }

  static void check(boolean ok, String why) {
    if (!ok) throw new AssertionError(why);
  }

  static String record(Entry e, int seed, int mode, int[] index) {
    var rng = new Random(seed);
    var atoms = new ArrayList<Integer>();
    for (int i = 0; i < index.length; i++) atoms.add(i);
    if (seed != 0) Collections.shuffle(atoms, rng);
    for (int i = 0; i < index.length; i++) index[atoms.get(i)] = i;
    var edges = new ArrayList<>(e.bonds());
    var charges = new int[index.length];
    for (int site : e.sites()) {
      for (int i = 1; i <= 2; i++)
        edges.add(new Bond(site, site + i, mode == 0 ? 4 : mode == 1 ? i : 3 - i));
      if (mode != 0) {
        charges[site] = 1;
        charges[site + mode] = -1;
      }
    }
    if (seed != 0) Collections.shuffle(edges, rng);
    var buf = new StringBuilder(e.name() + "\n  OCL\nSynthetic. From CSD data. reader mode\n");
    try (var out = new Formatter(buf, Locale.ROOT)) {
      out.format("%3d%3d  0  0  0  0            999 V2000\n", atoms.size(), edges.size());
      for (int atom : atoms)
        out.format(
            "%10.4f%10.4f%10.4f %-3s 0  0  0  0  0  0  0  0  0  0  0  0\n",
            atom * 1.0, atom % 2 * 1.0, 0.0, e.symbols().charAt(atom));
      for (var bond : edges) {
        boolean flip = seed != 0 && rng.nextBoolean();
        int a = index[bond.a()] + 1, b = index[bond.b()] + 1;
        out.format("%3d%3d%3d  0  0  0  0\n", flip ? b : a, flip ? a : b, bond.order());
      }
      if (mode != 0) {
        out.format("M  CHG%3d", 2 * e.sites().length);
        for (int atom : atoms)
          if (charges[atom] != 0) out.format("%4d%4d", index[atom] + 1, charges[atom]);
        out.format("\n");
      }
      out.format("M  END\n$$$$\n");
    }
    return buf.toString();
  }

  static void run(Entry e, int seed, int mode) {
    int[] index = new int[e.symbols().length()];
    var text = record(e, seed, mode, index);
    var reader = new SDFileParser(new StringReader(text), new String[0]);
    check(reader.next(), "missing-record");
    var m = reader.getMolecule();
    check(!reader.next(), "extra-record");
    m.ensureHelperArrays(Molecule.cHelperCIP);
    check(
        m.getAllAtoms() == index.length
            && m.getAllBonds() == e.bonds().size() + 2 * e.sites().length,
        "size");
    int[] charges = new int[index.length];
    for (int n : e.sites()) {
      charges[n] = 1;
      int order = 0;
      for (int i = 1; i <= 2; i++) {
        int bond = m.getBond(index[n], index[n + i]);
        int value = m.getBondOrder(bond);
        check(value == 1 || value == 2, "bond");
        order += value;
        charges[n + i] = value == 1 ? -1 : 0;
      }
      check(order == 3, "nitro-orders");
    }
    if (e.name().equals("pyridine-oxide")) {
      charges[0] = 1;
      charges[6] = -1;
      for (int i = 0; i < 6; i++)
        check(m.isAromaticBond(m.getBond(index[i], index[(i + 1) % 6])), "ring");
      check(m.getBondOrder(m.getBond(index[0], index[6])) == 1, "oxide-bond");
    } else
      for (var b : e.bonds())
        check(m.getBondOrder(m.getBond(index[b.a()], index[b.b()])) == b.order(), "skeleton");
    for (int i = 0; i < index.length; i++) {
      int a = index[i];
      check(m.getAtomLabel(a).equals(e.symbols().substring(i, i + 1)), "identity");
      check(
          m.getAtomCharge(a) == charges[i],
          "charge-" + m.getAtomLabel(a) + "-expected" + charges[i] + "-got" + m.getAtomCharge(a));
    }
  }

  public static void main(String[] args) {
    int bad = 0;
    System.out.println("family\tmode\tseed\tstatus");
    for (var e : cases())
      for (int mode = 0; mode < (e.name().equals("pyridine-oxide") ? 1 : 3); mode++) {
        var counts = new TreeMap<String, Integer>();
        for (int i = 0; i < 64; i++) {
          String state = "ok";
          try {
            run(e, i, mode);
          } catch (AssertionError | RuntimeException err) {
            bad++;
            state = err.toString();
          }
          counts.merge(state, 1, Integer::sum);
          System.out.println(e.name() + "\t" + mode + "\t" + i + "\t" + state);
        }
        System.err.println(e.name() + " " + mode + " " + counts);
      }
    if (bad > 0) throw new AssertionError(bad);
  }
}
