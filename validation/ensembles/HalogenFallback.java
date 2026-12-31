import com.actelion.research.chem.conf.TorsionDB;
import java.io.File;
import java.util.Arrays;

/** Post hoc experiment. Prepare an isolated resource copy before running this class. */
public class HalogenFallback {
  public static void main(String[] args) throws Exception {
    TorsionDB.setResourcePath(new File(args[0]).getCanonicalPath() + File.separator);
    HalogenPaths.main(Arrays.copyOfRange(args, 1, args.length));
  }
}
