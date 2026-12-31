import com.actelion.research.chem.*;
import java.io.*;

public class ReadCodes {
  public static void main(String[] args) throws Exception {
    BufferedReader in = new BufferedReader(new InputStreamReader(System.in));
    String line;
    while ((line = in.readLine()) != null) {
      String[] data = line.split("\t");
      StereoMolecule m = new IDCodeParser().getCompactMolecule(data[1]);
      m.ensureHelperArrays(Molecule.cHelperCIP);
      System.out.println(
          data[1].equals(m.getIDCode())
              + " "
              + m.getStereoCenterCount()
              + " "
              + (m.getChirality() >>> 16));
    }
  }
}
