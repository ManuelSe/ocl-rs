import com.actelion.research.chem.*;

class CrossLabels {
  static String key(int len, int a, int b, int w, int t, int g) {
    StringBuilder s = new StringBuilder("Cl");
    for (int i = 0; i < len; i++) {

      s.append(((w >> i) & 1) == 0 ? "[C@H](F)" : "[C@@H](F)");
    }
    s.append("Cl");
    StereoMolecule m =
        new SmilesParser(SmilesParser.SMARTS_MODE_IS_SMILES).parseMolecule(s.toString());
    int i = 0;
    for (int j = 0; j < m.getAllAtoms(); j++)
      if (m.getAtomicNo(j) == 6) {
        if ((a & (1 << i)) != 0) m.setAtomESR(j, t, g);
        if ((b & (1 << i)) != 0) m.setAtomESR(j, t, 1 - g);
        i++;
      }
    return new Canonizer(m).getIDCode();
  }

  public static void main(String[] args) {
    for (int t = 1; t <= 2; t++)
      for (int w = 0; w < 256; w++) {
        String x = key(8, 11, 164, w, t, 0), y = key(8, 11, 164, w, t, 1);
        int v = Integer.reverse(w) >>> 24;
        String r = key(8, 208, 37, 255 ^ v, t, 0);
        String back = new IDCodeParser().getCompactMolecule(x).getIDCode();
        System.out.println(t + " " + w + " " + x + " " + y + " " + r + " " + back);
      }
  }
}
