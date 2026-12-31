package smile.math.matrix;

/** Limit access to the package-private operator to its public Matrix contract. */
public final class GramAccess {
  public static Matrix product(Matrix m) {
    return new ATA(m);
  }
}
