import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.reaction.*;
import java.lang.invoke.*;
import java.util.*;

/** Run sequentially in a disposable directory. The pin writes a classifier log. */
public class RegistryWords {
    private static final int RANGE = 1 << 24;
    private static final int LOW = RANGE - 1;

    // An arithmetic shift extends the highest set bit through all less significant positions.
    private static int original(int value) {
        return value == 0 ? 0 : (Integer.highestOneBit(value) - 1) | Integer.highestOneBit(value);
    }

    private static void check(int got, int expected) {
        if (got != expected) throw new AssertionError(got + " vs " + expected);
    }

    private static ReactionClassifier classify(boolean coupling, int id, int percent) {
        var parser = new SmilesParser();
        var r = new DatabaseReaction();
        r.addReactant(parser.parseMolecule("[CH3:1]Br"));
        if (coupling) r.addReactant(parser.parseMolecule("[CH3:2]Br"));
        r.addProduct(parser.parseMolecule(coupling ? "[CH3:1][CH3:2]" : "[CH3:1]O"));
        r.setReactionRegNo(id);
        r.setReactionYield(percent);
        var c = new ReactionClassifier();
        check(c.classify(ReactionClassifier.cIndexFullPermutation, r), 0);
        return c;
    }

    public static void main(String[] args) throws Throwable {
        if (args.length != 1 || !Set.of("pin", "corrected").contains(args[0]))
            throw new IllegalArgumentException("expected pin or corrected");
        boolean pin = args[0].equals("pin");
        int calls = 0;
        for (boolean coupling : new boolean[]{false, true}) {
            int[] tail = null;
            for (int id : new int[]{0,1,2,3,4,5,7,8,31,32,0x123456,0x800000,LOW-1,LOW}) {
                for (int percent : new int[]{-1,0,1,50,91,100}) {
                    var result = classify(coupling,id,percent).getClassificationResult();
                    check(result.mUnitRxns, 1);
                    int[] entry = result.mIndex[0][0];
                    int value = coupling ? (percent << 24) | id : id;
                    check(entry[0], pin ? original(value) : value);
                    int[] follow = Arrays.copyOfRange(entry, 1, entry.length);
                    if (tail == null) tail = follow;
                    if (!Arrays.equals(tail, follow)) throw new AssertionError("chemical fields changed");
                    calls++;
                }
            }
            System.out.println("coupling=" + coupling + " tail=" + Arrays.toString(tail));
        }

        // Reuse one classifier to exercise the actual writer without repeating perception.
        var c = classify(false, 2, 0);
        var lookup = MethodHandles.privateLookupIn(ReactionClassifier.class, MethodHandles.lookup());
        var write = lookup.findVirtual(ReactionClassifier.class, "putindexbits",
                MethodType.methodType(void.class, int.class, int.class, int.class)).bindTo(c);
        lookup.findSetter(ReactionClassifier.class, "mUnitRxn", int.class).invokeExact(c, 0);
        int[] word = c.getClassificationResult().mIndex[0][0];
        var seen = new BitSet(RANGE);
        for (int i = 0; i < RANGE; i++) {
            write.invokeExact((int)'n', 32, i);
            write.invokeExact((int)'l', 1, 1);
            check(word[0], pin ? original(i) : i);
            check(word[1], Integer.MIN_VALUE);
            seen.set(word[0]);
        }
        check(seen.cardinality(), pin ? 25 : RANGE);
        // Exercise both a partial and a full second word after a split field.
        for (int bits = 1; bits <= 31; bits++) {
            for (int pattern : new int[]{0, 1, -1, 0x55555555, 0xaaaaaaaa}) {
                write.invokeExact((int)'n', 32, 1);
                write.invokeExact((int)' ', 31, 5);
                write.invokeExact((int)' ', bits, pattern);
                write.invokeExact((int)'l', 2, 2);
                long packed = ((5L << bits | (pattern & ((1L << bits) - 1))) << 2 | 2) << (31 - bits);
                check(word[1], (int)(packed >>> 32));
                check(word[2], (int)packed);
            }
        }
        System.out.printf("calls=%d unique=%d splitFields=155%n", calls, seen.cardinality());
    }
}
