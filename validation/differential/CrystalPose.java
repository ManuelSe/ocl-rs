import com.actelion.research.chem.*;
import com.actelion.research.chem.conf.*;
import com.actelion.research.chem.interactions.statistics.InteractionAtomTypeCalculator;
import com.actelion.research.chem.io.pdb.mmcif.MMCIFParser;
import com.actelion.research.chem.io.pdb.parser.*;
import com.google.gson.Gson;
import java.io.*;
import java.util.*;

public final class CrystalPose {
  static final Gson JSON = new Gson();
  static final List<String> NAMES = List.of("C1","C2","C3","C4","C5","C6","C","N1","N2");

  static Coordinates[] load(File file, boolean pdb) throws Exception {
    PDBFileEntry entry = pdb ? new PDBFileParser().parse(file) : MMCIFParser.parse(file);
    Coordinates[] xyz = new Coordinates[9];
    for (AtomRecord a : entry.getAtomRecords()) {
      System.out.println(JSON.toJson(List.of(pdb ? "pdb" : "cif", a.getSerialId(),
          a.getLabelAtomName(), a.getResName(), a.getChainID(), a.getAuthSeqID(),
          a.getAtomicNo(), a.isHetAtom(), a.getX(), a.getY(), a.getZ())));
      if ("BEN".equals(a.getResName())) {
        int i = NAMES.indexOf(a.getLabelAtomName());
        if (i < 0 || xyz[i] != null) throw new IllegalArgumentException("ligand label");
        xyz[i] = new Coordinates(a.getX(), pdb ? -a.getY() : a.getY(), pdb ? -a.getZ() : a.getZ());
      }
    }
    return xyz;
  }

  static Conformer pose(Coordinates[] xyz, int[] ids, int charge, int order) {
    StereoMolecule m = new StereoMolecule();
    for (int i = 0; i < 9; i++) {
      int label = (i + order) % 9;
      ids[label] = m.addAtom(label < 7 ? 6 : 7);
      m.getAtomCoordinates(i).set(xyz[label]);
    }
    for (int i = 0; i < 6; i++) m.addBond(ids[i], ids[(i+1)%6], 1 + i%2);
    m.addBond(ids[0], ids[6], 1);
    m.addBond(ids[6], ids[7], 2);
    m.addBond(ids[6], ids[8], 1);
    m.setAtomCharge(ids[7], charge);
    m.ensureHelperArrays(Molecule.cHelperParities);
    int[] types = new int[9];
    for (int i = 0; i < 9; i++) types[i] = InteractionAtomTypeCalculator.getAtomType(m, ids[i]);
    System.out.println(JSON.toJson(List.of("types", order, charge, types)));
    return new Conformer(m);
  }

  public static void main(String[] args) throws Exception {
    Coordinates[] pdb = load(new File(args[0]), true);
    Coordinates[] cif = load(new File(args[1]), false);
    int[] at = new int[9], bt = new int[9];
    for (int charge : new int[]{0, 1}) {
      Conformer a = pose(pdb, at, charge, 0);
      for (int order = 0; order < 9; order++) {
        Conformer b = pose(cif, bt, charge, order);
        for (int rot = 0; rot < 4; rot++)
          for (int perm = 0; perm < 4; perm++)
            for (int shift = -4; shift <= 4; shift++) {
              for (int i = 0; i < 9; i++) {
                int label = i;
                if (perm == 1 && i > 0 && i < 6) label = 6-i;
                if (perm == 2 && (i == 1 || i == 2)) label = 3-i;
                if (perm == 3 && i >= 7) label = 15-i;
                var pos = cif[label];
                double x = pos.x - cif[0].x, y = pos.y - cif[0].y;
                for (int turn = 0; turn < rot; turn++) {
                  double t = x;
                  x = -y;
                  y = t;
                }
                b.getCoordinates(bt[i]).set(cif[0].x+x+shift*.25, cif[0].y+y, pos.z-shift*.125);
              }
              double ab = new SymmetryCorrectedRMSDCalculator(a, b).calculate();
              double ba = new SymmetryCorrectedRMSDCalculator(b, a).calculate();
              System.out.println(JSON.toJson(List.of("pose", charge, order, rot, perm, shift, ab, ba)));
              for (int i = 0; i < 9; i++)
                if (a.getCoordinates(at[i]).distanceSquared(pdb[i]) != 0)
                  throw new AssertionError("reference drift");
            }
      }
    }
    if (System.out.checkError()) throw new IOException("output");
  }
}
