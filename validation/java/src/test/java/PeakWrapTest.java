import static com.actelion.research.chem.conf.TorsionDB.*;
import static org.junit.jupiter.api.Assertions.*;

import org.junit.jupiter.api.Test;

class PeakWrapTest {
  private static final boolean PIN = true;

  @Test
  void limits() {
    initialize(MODE_ANGLES);
    String id = "gGQ@@dsUMHauXirVn]EI[{AO[x>";
    // The two raw peaks are 356 and 9 with weights 45 and 54.
    int mean = Math.round((-4 * 45 + 9 * 54) / 99f);
    assertArrayEquals(new short[] {(short) mean}, getTorsions(id));
    assertArrayEquals(new short[] {99}, getTorsionFrequencies(id));
    assertArrayEquals(
        PIN ? new short[] {1, 1} : new short[] {339 - 360, 22}, getTorsionRanges(id)[0]);
    // A half period. The weighted peak of 174 and 187 rounds to 180.
    String half = "gGQAAIRYj`@zT\\wvB]wX+";
    assertArrayEquals(
        PIN ? new short[] {140, 180, 320, 360} : new short[] {0, 140, 180, 320}, getTorsions(half));
    assertArrayEquals(
        PIN ? new short[] {2, 98, 2, 98} : new short[] {98, 2, 98, 2}, getTorsionFrequencies(half));
    for (int i = 0; i < 4; i++) {
      int center = getTorsions(half)[i];
      int width = center % 180 == 0 ? 26 : 10;
      assertArrayEquals(
          new short[] {(short) (center - width), (short) (center + width - (width == 10 ? 1 : 0))},
          getTorsionRanges(half)[i]);
    }
  }

  @Test
  void awayFromSeam() {
    initialize(MODE_ANGLES);
    String id = "gGQHH@aJnZBACiAs_XIw^`>";
    assertArrayEquals(new short[] {5}, getTorsions(id));
    assertArrayEquals(new short[] {100}, getTorsionFrequencies(id));
    assertArrayEquals(new short[] {-11, 23}, getTorsionRanges(id)[0]);
  }
}
