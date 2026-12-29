import com.actelion.research.chem.*;
import com.google.gson.Gson;
import java.io.*;
import java.nio.file.*;
import java.security.MessageDigest;
import java.util.*;
import java.util.concurrent.*;

/** Conditional on the rings returned, compare each shorter arc with exact graph distances. */
public class CcdShortcuts {
  static final String HASH = "e1c2affbdff317c20ee888c44b967434bb1855ebcb527604349df9eac67886b2";

  record Input(String id, Double[][] atoms, int[][] bonds) {}

  record Measure(
      int cycles,
      int shortcut,
      int missed,
      int falsePositive,
      int maximum,
      int reported,
      int rotated,
      int changed) {}

  static Measure run(Input row, boolean reversed) {
    StereoMolecule m = new StereoMolecule();
    int[] map = new int[row.atoms.length];
    Arrays.fill(map, -1);
    for (int j = 0; j < map.length; j++) {
      int i = reversed ? map.length - 1 - j : j;
      Double[] a = row.atoms[i];
      int element = a[0].intValue();
      if (element == 1) continue;
      int index = m.addAtom(element);
      map[i] = index;
      if (a[2] != null) m.setAtomCharge(index, a[2].intValue());
    }
    int n = m.getAllAtoms();
    int[][] d = new int[n][n];
    for (int i = 0; i < n; i++) {
      Arrays.fill(d[i], n + 1);
      d[i][i] = 0;
    }
    for (int[] bond : row.bonds) {
      int a = map[bond[0]], b = map[bond[1]];
      if (a < 0 || b < 0) continue;
      d[a][b] = d[b][a] = 1;
      m.addBond(
          a,
          b,
          switch (bond[2]) {
            case 1 -> Molecule.cBondTypeSingle;
            case 2 -> Molecule.cBondTypeDouble;
            case 3 -> Molecule.cBondTypeTriple;
            default -> throw new AssertionError("unknown order");
          });
    }
    m.ensureHelperArrays(Molecule.cHelperNeighbours);
    if (m.getAtoms() != n) throw new AssertionError("atom indexing");
    RingHelper helper = new RingHelper(m);
    RingCollection rings = helper.getRingCollection();
    int size = rings.getSize();
    if (size != 0)
      for (int k = 0; k < n; k++)
        for (int i = 0; i < n; i++)
          if (d[i][k] < n)
            for (int j = 0; j < n; j++) d[i][j] = Math.min(d[i][j], d[i][k] + d[k][j]);
    int shortcuts = 0, missed = 0, extra = 0, max = 0, rotated = 0, changed = 0;
    for (int r = 0; r < size; r++) {
      int[] a = rings.getRingAtoms(r);
      int length = a.length;
      if (length < 3 || Arrays.stream(a).distinct().count() != length)
        throw new AssertionError("non-simple ring");
      boolean shortcut = false;
      for (int i = 0; i < length; i++) {
        if (d[a[i]][a[(i + 1) % length]] != 1) throw new AssertionError("non-edge");
        for (int j = i + 1; j < length; j++)
          if (d[a[i]][a[j]] < Math.min(j - i, length - j + i)) shortcut = true;
      }
      boolean actual = helper.isEnclosingRing(a);
      if (shortcut) shortcuts++;
      else max = Math.max(max, length);
      if (shortcut && !actual) missed++;
      if (!shortcut && actual) extra++;
      int[] alt = new int[length];
      for (int shift = 0; shift < length; shift++)
        for (int dir : new int[] {1, -1}) {
          for (int i = 0; i < length; i++) alt[i] = a[Math.floorMod(shift + dir * i, length)];
          if (helper.isEnclosingRing(alt) != actual) changed++;
          rotated++;
        }
    }
    return new Measure(
        size, shortcuts, missed, extra, max, helper.getLargestRingSize(), rotated, changed);
  }

  public static void main(String[] args) throws Exception {
    byte[] data = Files.readAllBytes(Path.of(args[0]));
    if (!HASH.equals(HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(data))))
      throw new IllegalArgumentException("expected the development mmCIF projection");
    Gson gson = new Gson();
    Set<String> seen = new HashSet<>();
    boolean single = args.length == 3 && args[2].equals("retry");
    int from = args.length > 1 ? Integer.parseInt(args[1]) : 0;
    if (from < 0 || from >= 41857) throw new IllegalArgumentException("start");
    var timer = new ScheduledThreadPoolExecutor(1, Thread.ofPlatform().daemon().factory());
    timer.setRemoveOnCancelPolicy(true);
    try (var lines =
        new BufferedReader(
            new InputStreamReader(
                new ByteArrayInputStream(data), java.nio.charset.StandardCharsets.UTF_8))) {
      for (String line; (line = lines.readLine()) != null; ) {
        Input row = gson.fromJson(line, Input.class);
        if (!seen.add(row.id)) throw new AssertionError("duplicate");
        if (seen.size() <= from || (single && seen.size() != from + 1)) continue;
        var timeout =
            timer.schedule(
                () -> Runtime.getRuntime().halt(124), single ? 90 : 10, TimeUnit.SECONDS);
        var result = List.of(row.id, run(row, false), run(row, true));
        if (!timeout.cancel(false)) throw new AssertionError("timeout");
        System.out.println(gson.toJson(result));
      }
    }
    if (seen.size() != 41857 || System.out.checkError()) throw new AssertionError("incomplete");
  }
}
