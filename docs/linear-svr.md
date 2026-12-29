# Linear support-vector regression

The [regression wrapper](../upstream/openchemlib/src/main/java/com/actelion/research/calc/regression/svm/SVMRegression.java)
uses the org.machinelearning.svm.libsvm data classes and a separate
progress-aware solver in the wrapper's own package. This development
probe calls the org.machinelearning solver directly. [SVR models](svr-models.md)
covers both solver copies, feature conversion and automatic settings.

## Exact predictions

Fit two points at x = −1 and x = 1 with responses b + 2sx for s = ±1.
Use a linear kernel, C = 2 and epsilon-insensitive loss of width e on
either side, with e equal to 0, 0.25 or 1. The minimum-norm line with
zero loss has intercept b and slope s(2 − e). Decreasing the slope
magnitude by h incurs a total penalty of at least 2Ch, greater than
the possible norm saving (2 − e)h. Increasing it raises the norm.
Both constraints are tight and both observations are support vectors.
An orthogonal feature has zero weight and must predict b.

Compare both input orders, feature indices 1 and 101, b equal to 0 or
3 and both signs. The 48 fits use exact binary fractions. Require exact
agreement at 17 points from −2 to 2 spaced by 0.25 before and after
the text round trip. A negative loss width must be rejected. Check the
one-based support indices only on the original fit.

On the pin, release 2026.12.2, 4a80692d and local combined build 165,
all 48 fits per build passed with assertions enabled. The separate
source index probe resolved 14 distinct upstream targets after replacing
the main entry point with a JUnit method. This checks the second
namespace missed by the earlier package filter. Neither experiment
changes the reported JUnit coverage.

Save as LinearProbe.java. After setup and build-java on Linux, run
`java -ea -cp "$(cut -d: -f1 validation/java/target/cp)" LinearProbe.java`
from the checkout root. A successful execution needs no output.

```java
import org.machinelearning.svm.libsvm.*;
import java.io.*;
import java.nio.file.*;
import java.util.Arrays;

public class LinearProbe {
    static svm_node[] point(double x, int k) {
        svm_node v = new svm_node();
        v.index = k;
        v.value = x;
        return new svm_node[]{v};
    }

    static void check(svm_model model, double a, double b, int k) {
        assert svm.svm_get_svm_type(model) == svm_parameter.EPSILON_SVR;
        assert svm.svm_get_nr_sv(model) == 2;
        assert svm.svm_check_probability_model(model) == 0;
        for (int j = -8; j <= 8; j++) {
            double x = j/4.;
            double[] dec = new double[1];
            double predicted = svm.svm_predict_values(model,point(x,k),dec);
            assert predicted == dec[0] && predicted == b+a*x;
            assert svm.svm_predict(model,point(x,k)) == predicted;
            assert svm.svm_predict(model,point(x,k+1)) == b;
        }
    }

    public static void main(String[] args) throws Exception {
        Path file = Files.createTempFile("svr", ".txt");
        try {
            for (int k : new int[]{1,101})
            for (int sign : new int[]{-1,1})
            for (int dir : new int[]{1,-1})
            for (double b : new double[]{0,3})
            for (double eps : new double[]{0,.25,1}) {
                svm_problem data = new svm_problem();
                data.l = 2;
                data.x = new svm_node[][]{point(-dir,k),point(dir,k)};
                data.y = new double[]{b-sign*dir*2,b+sign*dir*2};
                svm_parameter p = new svm_parameter();
                p.svm_type = svm_parameter.EPSILON_SVR;
                p.kernel_type = svm_parameter.LINEAR;
                p.cache_size = 4;
                p.eps = 1e-8;
                p.C = 2;
                p.p = eps;
                assert svm.svm_check_parameter(data,p) == null;
                svm_model model = svm.svm_train(data,p);
                int[] indices = new int[2];
                svm.svm_get_sv_indices(model,indices);
                assert Arrays.equals(indices,new int[]{1,2});
                check(model, sign*(2-eps), b, k);
                svm.svm_save_model(file.toString(),model);
                check(svm.svm_load_model(file.toString()), sign*(2-eps), b, k);
                var bad = (svm_parameter)p.clone();
                bad.p = -1;
                assert svm.svm_check_parameter(data,bad) != null;
                assert p.p == eps;
            }
        } finally {
            Files.deleteIfExists(file);
        }
    }
}
```

## Routine validation

[LinearSvmTest](../validation/java/src/test/java/LinearSvmTest.java)
now runs the 48 exact fits and persistence comparisons as part of JUnit.
The parameter check separately rejects negative epsilon, nonpositive cost,
stopping tolerance or cache size, an unknown kernel and an unsupported
shrinking flag. A cloned scalar parameter is changed in each case.

For binary classification with a linear kernel and cost 2, use opposite
training points ±(1,1) with matching ±1 labels. By symmetry the minimum
norm separator has zero intercept and weights (1/2, 1/2). Reducing both
weights would incur a larger hinge penalty than the norm saving. Each
coordinate pair in the integer grid from −3 to 3 therefore has decision
value (x+y)/2. Only feature indices 3 and 101 are present in training.
Add three orthogonal features, then move the sum to index 101 alone.
Both representations must give the same label.

Check both training orders and all 98 decisions. The positive label is
first and an exact tie votes for the second label on this pin. That tie
rule and the untouched probability buffer when calibration is disabled
are compatibility observations. The two-label model and exact values
do not test probabilistic training or cross-validation.
