import static org.junit.jupiter.api.Assertions.*;

import com.actelion.research.chem.*;
import com.actelion.research.chem.mcs.*;
import com.actelion.research.chem.properties.complexity.*;
import com.actelion.research.util.Pipeline;
import java.util.*;
import org.junit.jupiter.api.Test;

class FragmentArrivalTest {
  // Serialize a producer immediately after a nonblocking empty poll. The
  // observed null must not end a run while an entry is waiting in the queue.
  private static class Producer extends Pipeline<IBitArray> {
    final ArrayDeque<IBitArray> pending = new ArrayDeque<>();
    int emptyPolls;

    @Override
    public IBitArray pollData() {
      var next = super.pollData();
      if (next == null) {
        emptyPolls++;
        if (!pending.isEmpty()) addData(pending.remove());
        if (pending.isEmpty()) setAllDataIn();
      }
      return next;
    }
  }

  @Test
  void intermittentProducer() {
    var m = new SmilesParser().parseMolecule("COC");
    m.ensureHelperArrays(Molecule.cHelperCIP);
    var worker = new RunBondVector2IdCode(m);
    for (int size : new int[]{1, 0, 3}) {
      var input = new Producer();
      var output = new Pipeline<FragmentDefinedByBondsIdCode>();
      for (int i = 0; i < size; i++) {
        var mask = new BitArray128();
        mask.setBit(m.getBond(i % 2 == 0 ? 0 : 2, 1));
        input.pending.add(mask);
      }
      worker.init(input, output);
      assertFalse(worker.isEndOfRunReached());
      assertFalse(input.wereAllDataFetched());
      worker.run();
      assertTrue(worker.isEndOfRunReached());
      assertEquals(size, output.sizePipe());
      assertEquals(Math.max(1, size), input.emptyPolls);
      assertTrue(input.wereAllDataFetched());
      output.setAllDataIn();
      for (var job : output.pollAll()) {
        var product = new IDCodeParser().getCompactMolecule(job.getIdCode());
        assertEquals(1, product.getBonds());
        assertEquals(2, product.getAtoms());
        int[] elements = {product.getAtomicNo(0), product.getAtomicNo(1)};
        Arrays.sort(elements);
        assertArrayEquals(new int[]{6, 8}, elements);
        assertEquals(1, product.getBondOrder(0));
      }
      assertTrue(output.wereAllDataFetched());
    }
  }
}
