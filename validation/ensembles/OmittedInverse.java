import com.actelion.research.chem.conf.TorsionDB;
import java.io.File;
import java.util.Arrays;

/** Counterfactual input directory, used in a separate JVM for every shard. */
public class OmittedInverse {
  public static void main(String[] args) throws Exception {
    TorsionDB.setResourcePath(new File(args[0]).getCanonicalPath() + File.separator);
    TwoRotorProbe.main(Arrays.copyOfRange(args, 1, args.length));
  }
}
