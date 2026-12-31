class BridgeheadForms {
  public static void main(String[] args) {
    for (int k = 0; k < 6; k++)
      for (boolean forward : new boolean[] {true, false})
        for (boolean swap : new boolean[] {true, false})
          for (boolean r : new boolean[] {true, false})
            System.out.println((r ? "R" : "S") + "\t" + BridgeheadTest.form(forward, k, swap, r));
  }
}
