import com.actelion.research.chem.optimization.*;

public class Bowl implements Evaluable {
    double x;

    public double[] getState() { return new double[]{x}; }
    public void setState(double[] state) { x = state[0]; }

    public double getFGValue(double[] gradient) {
        double d = x - 0.051;
        gradient[0] = 2 * d;
        return d * d;
    }

    public static void main(String[] args) {
        double[] result = new OptimizerLBFGS(20, 1e-8).optimize(new Bowl());
        System.out.println(result[0]);
    }
}
