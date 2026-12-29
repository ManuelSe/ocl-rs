import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.calc.Matrix;
import com.actelion.research.calc.regression.randomforest.*;
import com.actelion.research.util.datamodel.ModelXYIndex;
import java.util.*;
import java.util.function.Supplier;
import org.junit.jupiter.api.Test;
import smile.data.*;
import smile.regression.*;

class TreeDefaultsTest {
  private static final boolean PIN = true;

  @Test
  void explicit() {
    var train = new ModelXYIndex();
    train.X = new Matrix(new double[][] {{1, 1, 2}, {2, 3, 4}, {5, 6, 7}, {8, 9, 10}});
    train.Y = new Matrix(new double[][] {{-7}, {-7}, {-7}, {-7}});
    var config = new ParameterRandomForest();
    config.setNumTrees(1);
    var rf = new RandomForestRegression(config);
    assertEquals(-7, rf.createModel(train).get(0, 0));
    assertEquals(-7, rf.calculateYHat(new double[] {0, 0, 0}));
    assertEquals(-7, rf.calculateYHat(new Matrix(1, 3)).get(0, 0));
    assertEquals(0, rf.compareTo(new RandomForestRegression(config)));
    double[][] x = train.X.getArray();
    var y = train.Y.getColAsDouble(0);
    var data = new AttributeDataset("constant", x, y);
    for (var f :
        List.of(
            new RandomForest(x, y, 1),
            new RandomForest(data, 1),
            new RandomForest(data, 1, 2),
            new RandomForest(data, 1, 2, 3))) {
      assertEquals(-7, f.predict(x[0]));
    }
    RegressionTrainer<double[]> trainer = new RegressionTree.Trainer(2).setNodeSize(2);
    trainer.setAttributes(data.attributes());
    assertEquals(-7, trainer.train(x, y).predict(x[0]));
    assertThrows(
        IllegalArgumentException.class, () -> new RegressionTree.Trainer(2).setNodeSize(1));
  }

  @Test
  void defaults() {
    double[] y = {-3, -3, -3, -3, -3, 5, 5, 5, 5, 5};
    double[][] x = new double[y.length][1];
    int[][] s = new int[y.length][1];
    for (int i = 5; i < y.length; i++) {
      x[i][0] = 1;
      s[i][0] = 1;
    }
    var trainer = new RegressionTree.Trainer(2);
    if (PIN) {
      assertThrows(IllegalArgumentException.class, () -> trainer.train(x, y));
      assertThrows(IllegalArgumentException.class, () -> trainer.train(s, y));
    } else {
      assertEquals(5, trainer.train(x, y).predict(x[9]));
      assertEquals(-3, trainer.train(s, y).predict(s[0]));
    }
    for (int width : new int[] {1, 2, 3}) {
      var rows = new double[4][width];
      var labels = new double[] {2, 2, 2, 2};
      var data = new AttributeDataset("flat", rows, labels);
      var methods = new ArrayList<Supplier<RandomForest>>();
      methods.add(() -> new RandomForest.Trainer(1).train(rows, labels));
      if (width < 3) {
        methods.add(() -> new RandomForest(rows, labels, 1));
        methods.add(() -> new RandomForest(data, 1));
        methods.add(() -> new RandomForest(data.attributes(), rows, labels, 1, 2));
      }
      for (var method : methods) {
        if (PIN) assertThrows(IllegalArgumentException.class, method::get);
        else assertEquals(2, method.get().predict(rows[0]));
      }
    }
  }
}
