class CubeReview {
  public static void main(String[] args) {
    for (int d = 1; d <= 4; d++)
      for (int mask = 1; mask < (1 << d); mask++)
        for (int shift : new int[] {1, 2})
          for (double c : new double[] {.0625, 32})
            for (int reverse = 0; reverse < 2; reverse++)
              for (int shrink = 0; shrink < 2; shrink++) {
                double error = CubeSvrTest.check(d, mask, shift, c, reverse, shrink);
                System.out.println(
                    d
                        + " "
                        + mask
                        + " "
                        + shift
                        + " "
                        + c
                        + " "
                        + reverse
                        + " "
                        + shrink
                        + " "
                        + Double.toHexString(error));
              }
  }
}
