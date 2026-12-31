import com.actelion.research.util.NumericalRecipes;

class Pivots {
  public static void main(String[] args) throws Exception {
    var solve =
        NumericalRecipes.class.getDeclaredMethod(
            "gaussj", double[][].class, int.class, double[][].class, int.class);
    solve.setAccessible(true);
    int count = 0;
    for (int a = -3; a <= 3; a++)
      for (int b = -3; b <= 3; b++)
        for (int c = -3; c <= 3; c++)
          for (int d = -3; d <= 3; d++) {
            double det = a * d - b * c;
            if (det == 0) continue;
            double[][] m = {{a, b}, {c, d}}, r = {{a + 2 * b, 3 * a - b}, {c + 2 * d, 3 * c - d}};
            double[][] inverse = {{d / det, -b / det}, {-c / det, a / det}},
                expected = {{1, 3}, {2, -1}};
            solve.invoke(null, m, 2, r, 2);
            for (int i = 0; i < 2; i++)
              for (int j = 0; j < 2; j++) {
                if (!(Math.abs(m[i][j] - inverse[i][j]) < 1e-12
                    && Math.abs(r[i][j] - expected[i][j]) < 1e-12)) throw new AssertionError();
              }
            count++;
          }
    System.out.println(count);
  }
}
