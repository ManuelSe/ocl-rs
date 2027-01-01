import com.actelion.research.chem.Coordinates;
import com.actelion.research.chem.alignment3d.PheSAAlignmentOptimizer;
import com.actelion.research.chem.alignment3d.PheSAAlignmentOptimizer.PheSASetting;
import com.actelion.research.chem.phesa.ShapeVolume;
import java.util.*;

public class PoseAccuracy {
  public static void main(String[] args) throws Exception {
    var shape = ShapeOptimizerTest.class;
    var settings = shape.getDeclaredMethod("settings", int.class, int.class, boolean.class);
    var cloud = shape.getDeclaredMethod("tetrahedron", double.class, double.class);
    settings.setAccessible(true);
    cloud.setAccessible(true);
    for (int milli :
        new int[] {1000, 1030, 1050, 1075, 1090, 1100, 1110, 1120, 1130, 1140, 1150, 1200}) {
      for (int turn = 0; turn < 32; turn++) {
        var s = (PheSASetting) settings.invoke(null, 2, 0, false);
        s.setPpWeight(0);
        var ref = (ShapeVolume) cloud.invoke(null, 1., 0.);
        var fits =
            List.of(
                (ShapeVolume) cloud.invoke(null, milli / 1000., turn * Math.PI / 16),
                (ShapeVolume) cloud.invoke(null, 1., .5));
        var results = PheSAAlignmentOptimizer.createAlignmentSolutions(List.of(ref), fits, s, null);
        for (var sol : results) {
          var fields = new StringJoiner("\t");
          fields
              .add("" + milli)
              .add("" + turn)
              .add("" + sol.getConformerIndex())
              .add("" + sol.getSimilarity());
          for (int i = 0; i < 4; i++) {
            var c = new Coordinates(i == 1 ? 1 : 0, i == 2 ? 1 : 0, i == 3 ? 1 : 0);
            sol.getTransform().apply(c);
            fields.add("" + c.x).add("" + c.y).add("" + c.z);
          }
          System.out.println(fields);
        }
      }
    }
  }
}
