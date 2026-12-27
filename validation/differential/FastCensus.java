import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.mcs.MCSFast;
import java.util.*;

public class FastCensus {
    // Rooted tree words. A lexicographic minimum over roots removes the choice of root.
    record Tree(String atoms, int[] parents) {
        StereoMolecule build() {
            var m = new StereoMolecule();
            for (char c : atoms.toCharArray()) m.addAtom(c == 'C' ? 6 : 7);
            for (int i=0; i<parents.length; i++) m.addBond(i+1,parents[i],Molecule.cBondTypeSingle);
            m.ensureHelperArrays(Molecule.cHelperRings);
            return m;
        }

        String rooted(int a, int previous, int selected) {
            List<String> children = new ArrayList<>();
            for (int e=0; e<parents.length; e++) {
                if ((selected & (1<<e)) == 0) continue;
                int next = a == e+1 ? parents[e] : a == parents[e] ? e+1 : -1;
                if (next >= 0 && next != previous) children.add(rooted(next,a,selected));
            }
            Collections.sort(children);
            return atoms.charAt(a) + "(" + String.join("",children) + ")";
        }

        Map<Integer,String> words() {
            Map<Integer,String> result = new TreeMap<>();
            for (int bits=1; bits<(1<<parents.length); bits++) {
                int letters = 3 * (1 + Integer.bitCount(bits));
                for (int i=0; i<atoms.length(); i++) {
                    String w = rooted(i,-1,bits);
                    if (w.length()==letters)
                        result.merge(bits,w,(a,b) -> a.compareTo(b)<0 ? a : b);
                }
            }
            return result;
        }
    }

    static String observe(StereoMolecule m) {
        if (m == null) return "";
        if (m.getBonds()!=m.getAtoms()-1) throw new AssertionError("edge count");
        int n = m.getAtoms();
        int[] number = new int[n], order = new int[n], parents = new int[n-1];
        Arrays.fill(number,-1);
        number[0]=0;
        int size=1;
        StringBuilder word = new StringBuilder();
        for (int i=0; i<size; i++) {
            int at = order[i];
            word.append(switch (m.getAtomicNo(at)) {
                case 6 -> 'C';
                case 7 -> 'N';
                default -> throw new AssertionError();
            });
            for (int j=0; j<m.getConnAtoms(at); j++) {
                int next = m.getConnAtom(at,j);
                if (number[next]>=0) continue;
                number[next]=size;
                parents[size-1]=i;
                order[size++]=next;
            }
        }
        if (size!=n) throw new AssertionError("disconnected");
        return new Tree(word.toString(),parents).words().get((1<<(n-1))-1);
    }

    static Set<String> maximal(Map<Integer,String> words, Set<String> common) {
        Set<String> result = new HashSet<>(common);
        // A smaller word is excluded if any embedding occurs in a larger common word.
        for (var large : words.entrySet()) if (common.contains(large.getValue()))
            for (var small : words.entrySet())
                if (!small.getKey().equals(large.getKey())
                        && (small.getKey() & large.getKey()) == small.getKey())
                    result.remove(small.getValue());
        return result;
    }

    public static void main(String[] args) {
        if (args.length!=1 || !(args[0].equals("original") || args[0].equals("corrected")))
            throw new IllegalArgumentException("Choose original or corrected");
        boolean original = args[0].equals("original");
        List<Tree> trees = new ArrayList<>();
        for (int[] parents : List.of(new int[]{0,1,2,3}, new int[]{0,1,1,3}, new int[]{0,0,0,0})) {
            // The first atom, also the centre of the star, is always carbon.
            for (int bits=0; bits<16; bits++)
                trees.add(new Tree("C"+Integer.toBinaryString(16|bits).substring(1)
                        .replace('0','C').replace('1','N'),parents));
        }
        var maps = trees.stream().map(Tree::words).toList();
        int wrong=0, missing=0, invalid=0, none=0, scores=0;
        MCSFast engine = new MCSFast();
        for (int i=0;i<trees.size();i++) for (int j=0;j<trees.size();j++) {
            Set<String> common = new HashSet<>(maps.get(i).values());
            common.retainAll(maps.get(j).values());
            int length = common.stream().mapToInt(String::length).max().orElse(0);
            Set<String> expected = maximal(maps.get(j),common);
            if (length==0) none++;
            engine.set(trees.get(i).build(),trees.get(j).build());
            String best = observe(engine.getMCS());
            if (best.length()!=length) wrong++;
            if (!best.isEmpty() && !common.contains(best)) invalid++;
            try {
                if (engine.getScore()!=Math.max(0,length/3-1)/4.0) scores++;
            } catch (NullPointerException e) {
                if (!common.isEmpty()) throw e;
                scores++;
            }
            Set<String> actual = new HashSet<>();
            var all = engine.getAllCommonSubstructures();
            if (all!=null) for (var m : all) actual.add(observe(m));
            if (!expected.equals(actual)) missing++;
        }
        if (trees.size()!=48 || none!=72 || invalid!=0 || wrong!=(original ? 1 : 0)
                || scores!=(original ? 73 : 0) || missing!=(original ? 35 : 0))
            throw new AssertionError(Arrays.asList(none,wrong,invalid,scores,missing));
        System.out.println(trees.size()*trees.size()+" none "+none+" wrong "+wrong+" invalid "+invalid
                +" score "+scores+" sets "+missing);
    }
}
