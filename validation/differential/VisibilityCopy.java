import com.actelion.research.chem.descriptor.flexophore.*;
import java.util.Arrays;

public class VisibilityCopy {
  static MolDistHistViz plain(int size) {
    var view = new MolDistHistViz(size);
    for (int i = 0; i < size; i++) {
      var node = new PPNodeViz();
      node.add(390 + i);
      node.addIndexOriginalAtom(i + 11);
      view.addNode(node);
      for (int j = 0; j < i; j++) {
        byte[] h = new byte[80];
        h[7 * j + i] = 100;
        view.setDistHist(i, j, h);
      }
    }
    view.realize();
    return view;
  }

  static MolDistHistVizHiddenPPPoints hidden(MolDistHistViz base, int bits) {
    var h = new MolDistHistVizHiddenPPPoints(base);
    for (byte i = 0; i < base.getNumPPNodes(); i++)
      if ((bits & (1 << i)) != 0) h.addHiddenPharmacophorePoint(i);
    return h;
  }

  static void check(MolDistHistViz source, MolDistHistVizHiddenPPPoints dest, int bits) {
    int n = source.getNumPPNodes();
    if (n != dest.getNumPPNodes()) throw new AssertionError("size");
    if (dest.getSizeSkipHidden() != n - Integer.bitCount(bits))
      throw new IllegalStateException("count");
    int k = 0;
    for (byte i = 0; i < n; i++) {
      boolean hide = (bits & (1 << i)) != 0;
      if (hide != dest.isHiddenPharmacophorePointAbsolute(i))
        throw new IllegalStateException("identity");
      if (hide) continue;
      if (dest.getNodeSkipHidden(k) != dest.getNode(i)) throw new IllegalStateException("index");
      if (dest.getNodeSkipHidden(k) == source.getNode(i)) throw new AssertionError("node alias");
      if (!Arrays.equals(
          source.getNode(i).getArrayIndexOriginalAtoms(),
          dest.getNodeSkipHidden(k).getArrayIndexOriginalAtoms())) throw new AssertionError("atom");
      int l = 0;
      for (byte j = 0; j < i; j++)
        if ((bits & (1 << j)) == 0) {
          if (!Arrays.equals(source.getDistHist(i, j), dest.getDistHistSkipHidden(k, l++)))
            throw new AssertionError("histogram");
        }
      k++;
    }
  }

  public static void main(String[] args) {
    var results = new java.util.TreeMap<String, Integer>();
    for (int n = 2; n <= 6; n++) {
      var from = plain(n);
      for (int bits = -1; bits < (1 << n); bits++) {
        int expected = java.lang.Math.max(0, bits);
        var reference = hidden(from, expected);
        MolDistHistViz source = bits < 0 ? from : reference;
        check(from, new MolDistHistVizHiddenPPPoints(reference), expected);
        for (int old = 2; old <= 6; old++) {
          var to = plain(old);
          for (int prev = 0; prev < (1 << old); prev++) {
            var dest = hidden(to, prev);
            source.copy(dest);
            String result = "ok";
            try {
              check(source, dest, expected);
              dest.resetHiddenPharmacophorePoints();
              check(source, dest, 0);
            } catch (IllegalStateException e) {
              result = e.getMessage();
            } catch (IndexOutOfBoundsException e) {
              result = "bounds";
            }
            if (reference.getSizeSkipHidden() != n - Integer.bitCount(expected))
              throw new AssertionError("source changed");
            results.merge((bits < 0 ? "plain." : "hidden.") + result, 1, Integer::sum);
          }
        }
      }
    }
    System.out.println(results);
    if (args.length == 1 && !results.toString().equals(args[0]))
      throw new AssertionError("unexpected counts");
  }
}
