import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.Files;
import org.junit.jupiter.api.Test;
import org.machinelearning.svm.libsvm.*;

class LinearSvmTest {
    private static svm_node node(int index, double value) {
        svm_node v = new svm_node();
        v.index = index;
        v.value = value;
        return v;
    }

    private static svm_node[] point(int k, double x) {
        return new svm_node[]{node(k, x)};
    }

    private static svm_parameter linear(int type) {
        svm_parameter p = new svm_parameter();
        p.svm_type = type;
        p.kernel_type = svm_parameter.LINEAR;
        p.cache_size = 4;
        p.eps = 1e-8;
        p.C = 2;
        return p;
    }

    private static svm_problem pair(svm_node[] a, svm_node[] b, double left, double right) {
        svm_problem data = new svm_problem();
        data.l = 2;
        data.x = new svm_node[][]{a,b};
        data.y = new double[]{left,right};
        return data;
    }

    private static void check(svm_model model, double slope, double intercept, int k) {
        assertEquals(svm_parameter.EPSILON_SVR, svm.svm_get_svm_type(model));
        assertEquals(2, svm.svm_get_nr_sv(model));
        assertEquals(0, svm.svm_check_probability_model(model));
        for (int j = -8; j <= 8; j++) {
            double x = j / 4.0;
            double[] dec = new double[1];
            double predicted = svm.svm_predict_values(model, point(k,x), dec);
            assertEquals(intercept + slope*x, predicted, 0.0);
            assertEquals(predicted, dec[0], 0.0);
            assertEquals(predicted, svm.svm_predict(model, point(k,x)), 0.0);
            assertEquals(intercept, svm.svm_predict(model, point(k+1,x)), 0.0);
        }
    }

    @Test void epsilonTube() throws Exception {
        var path = Files.createTempFile("svr", ".txt");
        try {
            for (int k : new int[]{1,101})
                for (int sign : new int[]{-1,1})
                    for (int dir : new int[]{1,-1})
                        for (double b : new double[]{0,3})
                            for (double eps : new double[]{0,.25,1}) {
                                var data = pair(point(k,-dir), point(k,dir),
                                                b-sign*dir*2, b+sign*dir*2);
                                var p = linear(svm_parameter.EPSILON_SVR);
                                p.p = eps;
                                assertNull(svm.svm_check_parameter(data,p));
                                var model = svm.svm_train(data,p);
                                int[] indices = new int[2];
                                svm.svm_get_sv_indices(model,indices);
                                assertArrayEquals(new int[]{1,2}, indices);
                                check(model, sign*(2-eps), b, k);
                                svm.svm_save_model(path.toString(),model);
                                check(svm.svm_load_model(path.toString()), sign*(2-eps), b, k);
                            }
        } finally {
            Files.deleteIfExists(path);
        }
    }

    @Test void sparseMargin() {
        // Opposite points ±(1,1) have a minimum-norm separator (1/2,1/2).
        for (int dir : new int[]{-1,1}) {
            var data = pair(new svm_node[]{node(3,dir),node(101,dir)},
                            new svm_node[]{node(3,-dir),node(101,-dir)}, dir, -dir);
            var p = linear(svm_parameter.C_SVC);
            var model = svm.svm_train(data,p);
            assertEquals(2, svm.svm_get_nr_class(model));
            int[] labels = new int[2];
            svm.svm_get_labels(model,labels);
            assertArrayEquals(new int[]{1,-1}, labels);
            for (int x = -3; x <= 3; x++) {
                for (int y = -3; y <= 3; y++) {
                    var input = new svm_node[]{node(1,12),node(3,x),node(8,-13),
                                               node(101,y),node(500,14)};
                    var value = new double[1];
                    double expected = x+y > 0 ? 1 : -1;
                    assertEquals(expected, svm.svm_predict_values(model,input,value));
                    assertEquals((x+y)/2.0, value[0], 0.0);
                    // Uncalibrated models fall back to a label and leave probabilities alone.
                    double[] probabilities = {4,5};
                    assertEquals(expected, svm.svm_predict_probability(model,input,probabilities));
                    assertArrayEquals(new double[]{4,5},probabilities);
                    assertEquals(expected, svm.svm_predict(model,point(101,x+y)));
                }
            }
        }
    }

    @Test void parameterBoundaries() {
        var data = pair(point(1,-1),point(1,1),1,5);
        var p = linear(svm_parameter.EPSILON_SVR);
        assertNull(svm.svm_check_parameter(data,p));
        for (int i=0; i<6; i++) {
            var bad = (svm_parameter)p.clone();
            switch (i) {
                case 0 -> bad.p = -1;
                case 1 -> bad.C = 0;
                case 2 -> bad.eps = 0;
                case 3 -> bad.cache_size = 0;
                case 4 -> bad.shrinking = 2;
                case 5 -> bad.kernel_type = -1;
            }
            assertNotNull(svm.svm_check_parameter(data,bad));
            assertNull(svm.svm_check_parameter(data,p));
        }
    }
}
