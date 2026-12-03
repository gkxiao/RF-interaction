import com.actelion.research.chem.Molecule3D;
import com.actelion.research.chem.StereoMolecule;
import com.actelion.research.chem.io.SDFileParser;
import com.actelion.research.chem.io.pdb.parser.PDBFileEntry;
import com.actelion.research.chem.io.pdb.parser.PDBFileParser;
import com.actelion.research.chem.io.pdb.parser.StructureAssembler;
import org.openmolecules.chem.interaction.rf.RFInteraction;
import org.openmolecules.chem.interaction.rf.RFInteractionList;

import java.io.File;
import java.util.List;
import java.util.Map;

public class RFInteractAnalyzer {

    public static void main(String[] args) throws Exception {
        if (args.length < 2) {
            System.err.println("Usage: java RFInteractAnalyzer <receptor.pdb> <ligand.sdf> [shortestOnly=false]");
            System.exit(1);
        }
        boolean shortestOnly = args.length > 2 && Boolean.parseBoolean(args[2]);

        StereoMolecule protein = readProtein(args[0]);
        StereoMolecule ligand  = readLigand(args[1]);

        System.err.println("protein atoms: " + protein.getAllAtoms()
                + ", ligand atoms: " + ligand.getAllAtoms());

        // 注意参数顺序：ligand 在前，protein 在后
        RFInteractionList interactions = new RFInteractionList(ligand, protein, shortestOnly);

        System.out.println("idx\tPAtom\tLAtom\tPType\tLType\tDistance\tRelDistance\tP2LGeom\tL2PGeom\tRawRF\tRF");
        for (int i = 0; i < interactions.size(); i++) {
            RFInteraction it = interactions.get(i);
            System.out.printf("%d\t%d\t%d\t%d\t%d\t%.3f\t%.3f\t%s\t%s\t%.4f\t%.4f%n",
                    i,
                    it.getPAtom(), it.getLAtom(),
                    it.getPType(), it.getLType(),
                    it.getDistance(), it.getRelDistance(),
                    it.getP2LGeometryName(), it.getL2PGeometryName(),
                    it.getRawRFValue(),
                    it.getRFValue(new double[1], new double[1]));
        }
        System.err.println("Total interactions: " + interactions.size());
    }

    /** PDB -> Molecule3D(extends StereoMolecule)。水不并入蛋白，共价配体不剥离。 */
    private static StereoMolecule readProtein(String path) throws Exception {
        PDBFileEntry entry = new PDBFileParser().parse(new File(path));

        // (detachCovalentLigands=false, assignHappyWaterToProtein=false)
        Map<String, List<Molecule3D>> groups = entry.extractMols(false, false);

        List<Molecule3D> proteins = groups.get(StructureAssembler.PROTEIN_GROUP);
        if (proteins == null || proteins.isEmpty())
            throw new IllegalStateException("No protein group found in " + path
                    + "; available groups: " + groups.keySet());

        StereoMolecule protein = proteins.get(0);   // Molecule3D 即 StereoMolecule
        protein.ensureHelperArrays(StereoMolecule.cHelperRings);
        return protein;
    }

    private static StereoMolecule readLigand(String path) throws Exception {
        SDFileParser sdf = new SDFileParser(path);
        if (!sdf.next())
            throw new IllegalArgumentException("No molecule in " + path);
        StereoMolecule ligand = sdf.getMolecule();
        ligand.ensureHelperArrays(StereoMolecule.cHelperRings);
        return ligand;
    }
}
