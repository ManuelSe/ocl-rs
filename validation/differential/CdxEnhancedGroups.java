import com.actelion.research.chem.Molecule;
import com.actelion.research.chem.SmilesParser;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.reaction.Reaction;
import com.actelion.research.gui.clipboard.external.ChemDrawCDX;
import java.nio.file.Files;
import java.nio.file.Path;

/** Emit real binary CDX for the optional independent reader check. */
public class CdxEnhancedGroups {
    private static final int ABS = Molecule.cESRTypeAbs;
    private static final int AND = Molecule.cESRTypeAnd;
    private static final int OR = Molecule.cESRTypeOr;

    public static void main(String[] args) throws Exception {
        Path root = Files.createDirectory(Path.of(args[0]));
        for (int prep = 0; prep < 5; prep++) {
            for (int left : new int[]{ABS, AND, OR}) {
                for (int right : new int[]{-1, ABS, AND, OR}) {
                    boolean pair = right != -1;
                    for (int l = 0; l < 2; l++) {
                        for (int r = 0; r < (pair ? 2 : 1); r++) {
                            emit(root, prep, left, right, l, r, 0);
                            if (left == right && left != ABS)
                                emit(root, prep, left, right, l, r, 1);
                        }
                    }
                }
            }
        }
    }

    private static void emit(Path root, int prep, int left, int right,
                             int l, int r, int split) throws Exception {
        String first = l == 0 ? "@" : "@@";
        String second = r == 0 ? "@" : "@@";
        String smiles = right == -1 ? "F[C" + first + "](Cl)(Br)I"
                : "F[C" + first + "H](Cl)C[C" + second + "H](Br)I";
        StereoMolecule mol = new SmilesParser().parseMolecule(smiles);
        if (prep == 4)
            mol.ensureHelperArrays(Molecule.cHelperCIP);
        mol.setAtomESR(1, left, 0);
        if (right != -1)
            mol.setAtomESR(4, right, split);
        if (prep == 1)
            mol.ensureHelperArrays(Molecule.cHelperNeighbours);
        if (prep == 2)
            mol.ensureHelperArrays(Molecule.cHelperCIP);
        if (prep == 3)
            mol.ensureHelperArrays(Molecule.cHelperSymmetryStereoHeterotopicity);

        String id = prep + "_" + left + "_" + right + "_" + l + "_" + r + "_" + split;
        ChemDrawCDX writer = new ChemDrawCDX();
        Files.write(root.resolve(id + ".cdx"), writer.getChemDrawBuffer(mol));
        Reaction reaction = new Reaction();
        reaction.addReactant(mol);
        reaction.addProduct(new StereoMolecule(mol));
        Files.write(root.resolve(id + ".r.cdx"), writer.getChemDrawBuffer(reaction));
        // Validation itself can prepare helpers. Keep it after the exports.
        mol.validate();
    }
}
