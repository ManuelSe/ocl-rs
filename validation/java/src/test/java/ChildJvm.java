import java.lang.management.ManagementFactory;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

/** Keep forked Java probes in the current coverage run, even in a temporary working directory. */
final class ChildJvm {
  private ChildJvm() {}

  static ProcessBuilder launch(String... args) {
    return launch(Arrays.asList(args));
  }

  static ProcessBuilder launch(List<String> args) {
    var command = new ArrayList<>(args);
    var root = Path.of("../..").toAbsolutePath().normalize();
    var prefix =
        "-javaagent:"
            + root.resolve(".cache/org.jacoco.agent-0.8.13-runtime.jar")
            + "=destfile="
            + root.resolve(System.getProperty("ocl.test.coverage.file", "reports/local/jacoco.exec"))
            + ",includes=";
    // The project agent uses an absolute file and JaCoCo's append default.
    // Leave test-specific flags, class paths, user homes and encodings alone.
    for (String arg : ManagementFactory.getRuntimeMXBean().getInputArguments()) {
      if (arg.startsWith(prefix)) command.add(1, arg);
    }
    return new ProcessBuilder(command);
  }
}
