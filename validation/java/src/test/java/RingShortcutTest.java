import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import org.junit.jupiter.api.Test;

class RingShortcutTest {
  private static final boolean PIN = true;

  private static StereoMolecule cycle(int n, int start, int direction) {
    StereoMolecule m = new StereoMolecule();
    for (int i=0; i<n; i++) m.addAtom(6);
    for (int i=0; i<n; i++) {
      int a = Math.floorMod(start + direction*i,n);
      m.addBond(a,(a+1)%n,1);
    }
    return m;
  }

  private static int[] walk(int n, int shift, int direction) {
    int[] ring = new int[n];
    for (int i=0; i<n; i++) ring[i] = Math.floorMod(shift+direction*i,n);
    return ring;
  }

  @Test
  void order() {
    int cases = 0, wrong = 0, missed = 0;
    for (int n=4; n<=11; n++)
      for (int span=2; span<=n/2; span++)
        for (int a=0; a<n; a++)
          for (int start=0; start<n; start++)
            for (int direction:new int[]{-1,1}) {
              var m = cycle(n,start,direction);
              m.addBond(a,(a+span)%n,1);
              m.ensureHelperArrays(Molecule.cHelperCIP);
              var h = new RingHelper(m);
              var rings = h.getRingCollection();
              assertEquals(3,rings.getSize());
              int observed = h.getLargestRingSize();
              boolean affected = PIN && n%2==1 && span==2;
              assertEquals(affected && a>=n-2 ? n : n-span+1,observed);
              if (observed==n) wrong++;
              int first = direction==1 ? a : a+span;
              int pos = Math.floorMod(direction*(first-start),n);
              boolean encloses = h.isEnclosingRing(walk(n,start,direction));
              assertEquals(!(affected && pos>=n-2),encloses);
              if (!encloses) missed++;
              for (int i=0;i<3;i++)
                if (rings.getRingSize(i)!=n)
                  assertFalse(h.isEnclosingRing(rings.getRingAtoms(i)));
              cases++;
            }
    assertEquals(3060,cases);
    assertEquals(PIN ? 128 : 0,wrong);
    assertEquals(PIN ? 128 : 0,missed);
  }

  @Test
  void noShortcut() {
    for (int n=3;n<=12;n++) {
      var m = cycle(n,0,1);
      m.ensureHelperArrays(Molecule.cHelperNeighbours);
      var h = new RingHelper(m);
      assertEquals(n,h.getLargestRingSize());
      for (int i=0;i<n;i++)
        for (int direction:new int[]{-1,1})
          assertFalse(h.isEnclosingRing(walk(n,i,direction)));
    }
    var m = cycle(6,0,1);
    int extra = m.addAtom(6);
    m.addBond(0,extra,1);
    m.addBond(extra,2,1);
    m.ensureHelperArrays(Molecule.cHelperRings);
    assertFalse(new RingHelper(m).isEnclosingRing(walk(6,0,-1)));
  }
}
