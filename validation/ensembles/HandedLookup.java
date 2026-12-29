import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.conf.TorsionDB;
import java.io.File;
import java.util.Arrays;
import org.openmolecules.chem.conf.gen.ConformerGenerator;

/** Diagnostic only. Each resource configuration must run in a fresh JVM. */
public class HandedLookup {
  public static void main(String[] args) throws Exception {
    if (args.length == 1)
      TorsionDB.setResourcePath(new File(args[0]).getCanonicalPath() + File.separator);
    for (String atom : new String[] {"Cl", "Br", "F"})
      for (String stereo : new String[] {"@", "@@"})
        for (boolean reverse : new boolean[] {false, true}) {
          String s =
              reverse
                  ? "CC[C" + (stereo.equals("@") ? "@@" : "@") + "H](" + atom + ")C"
                  : "C[C" + stereo + "H](" + atom + ")CC";
          var m = new SmilesParser().parseMolecule(s);
          var g = new ConformerGenerator(1, null, false);
          if (!g.initializeConformers(m, ConformerGenerator.STRATEGY_PURE_RANDOM, 400, false)
              || g.getRotatableBonds().length != 1) throw new IllegalStateException(s);
          var b = g.getRotatableBonds()[0];
          int[] path = reverse ? new int[] {3, 2, 1, 0} : new int[] {2, 1, 3, 4};
          var a = b.getTorsionAtoms();
          for (int i = 0; i < 4; i++)
            if (a[i] != path[a[0] == path[0] ? i : 3 - i])
              throw new IllegalStateException(Arrays.toString(a));
          System.out.print(
              s
                  + " "
                  + b.getTorsionID()
                  + " "
                  + Arrays.toString(a)
                  + " "
                  + Arrays.toString(b.getDefaultTorsions())
                  + " "
                  + Arrays.toString(b.getDefaultFrequencies()));
          for (int k = 0; k < 3; k++) {
            var c = g.getNextConformer();
            if (c == null) throw new IllegalStateException(s);
            System.out.print(
                " " + Math.floorMod(Math.round(Math.toDegrees(c.calculateTorsion(path))), 360));
          }
          System.out.println();
        }
  }
}
