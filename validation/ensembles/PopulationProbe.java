// Run after Java test compilation. Keep expensive seed panels out of the fast JUnit path.
public class PopulationProbe {
  public static void main(String[] args) {
    if (args.length != 1) throw new IllegalArgumentException("choose population, stress or holdout");
    switch (args[0]) {
      case "population" -> PopulationAuditTest.fullPanel();
      case "stress" -> PopulationAuditTest.stressPanel();
      case "holdout" -> PopulationAuditTest.holdoutPanel();
      default -> throw new IllegalArgumentException(args[0]);
    }
  }
}
