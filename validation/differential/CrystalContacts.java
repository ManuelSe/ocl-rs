import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.Conformer;
import com.actelion.research.chem.docking.scoring.plp.PLPTerm;
import com.actelion.research.chem.io.pdb.calc.MoleculeGrid;
import com.actelion.research.chem.io.pdb.mmcif.MMCIFParser;
import com.actelion.research.chem.io.pdb.parser.*;
import com.google.gson.Gson;
import java.io.File;
import java.util.*;

public final class CrystalContacts {
  static final Gson JSON = new Gson();
  static final List<String> LABEL = List.of("C1","C2","C3","C4","C5","C6","C","N1","N2");

  static Coordinates transform(AtomRecord a, int r, int step) {
    // Apply the translation before the rotations. Keep the reader's native frame.
    Coordinates q = new Coordinates(a.getX(), a.getY(), a.getZ());
    if (step != 0) {
      int axis = (Math.abs(step)-1)%3;
      double amount = Math.signum(step) * (Math.abs(step) <= 3 ? .375 : 1.625);
      if (axis == 0) q.x += amount;
      if (axis == 1) q.y += amount;
      if (axis == 2) q.z += amount;
    }
    for (int i=0; i<r/8; i++) q = new Coordinates(q.y, q.z, q.x);
    if ((r & 4) != 0) q = new Coordinates(-q.x, -q.y, q.z);
    for (int i=0; i<r%4; i++) q = new Coordinates(q.x, -q.z, q.y);
    return q;
  }

  static void measure(PDBFileEntry entry, int file, int r, boolean reverse) {
    StereoMolecule protein = new StereoMolecule(), ligand = new StereoMolecule();
    List<AtomRecord> rows = new ArrayList<>();
    AtomRecord[] ben = new AtomRecord[9];
    for (AtomRecord a : entry.getAtomRecords()) {
      if (!a.isHetAtom()) rows.add(a);
      if ("BEN".equals(a.getResName())) ben[LABEL.indexOf(a.getLabelAtomName())] = a;
    }
    if (reverse) Collections.reverse(rows);
    for (AtomRecord a : rows) {
      int i = protein.addAtom(a.getAtomicNo());
      protein.getAtomCoordinates(i).set(transform(a, r, 0));
    }
    for (AtomRecord a : ben) ligand.addAtom(a.getAtomicNo());
    protein.ensureHelperArrays(Molecule.cHelperNeighbours);
    ligand.ensureHelperArrays(Molecule.cHelperNeighbours);
    Conformer rec = new Conformer(protein), lig = new Conformer(ligand);
    MoleculeGrid grid = new MoleculeGrid(protein, reverse ? 1.75 : 1.1, new Coordinates());
    for (int step=-6; step<=6; step++) {
      for (int j=0; j<9; j++) {
        Coordinates q = transform(ben[j], r, step);
        lig.getCoordinates(j).set(q);
        Set<Integer> ids = grid.getNeighbours(q, 5.5, true);
        Set<Integer> wide = grid.getNeighbours(q, 5.5);
        if (!wide.containsAll(ids) || grid.hasNeighbours(q, 5.5) != !ids.isEmpty())
          throw new IllegalStateException("grid query disagreement");
        double[] g = new double[27];
        Arrays.fill(g, .125);
        double e = 0;
        Set<Integer> serial = new TreeSet<>();
        for (int i : ids) {
          serial.add(rows.get(i).getSerialId());
          if (j < 6 && protein.getAtomicNo(i) == 6)
            e += PLPTerm.create(rec, lig, i, j, PLPTerm.NONPOLAR_TERM).getFGValue(g);
        }
        for (int k=0; k<27; k++)
          if (k/3 != j && g[k] != .125) throw new IllegalStateException("gradient spill");
        System.out.println(JSON.toJson(List.of(file, r, reverse, step, j, serial, e,
            Arrays.copyOfRange(g, 3*j, 3*j+3))));
      }
    }
  }

  public static void main(String[] args) throws Exception {
    for (int f=0; f<2; f++) {
      var entry = f == 0 ? new PDBFileParser().parse(new File(args[0]))
                         : MMCIFParser.parse(new File(args[1]));
      for (int r=0; r<24; r++)
        for (boolean reverse : new boolean[]{false,true}) measure(entry, f, r, reverse);
    }
  }
}
