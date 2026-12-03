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

        Molecule3D protein = readProtein(args[0]);
        StereoMolecule ligand  = readLigand(args[1]);

        System.err.println("protein atoms: " + protein.getAllAtoms()
                + ", ligand atoms: " + ligand.getAllAtoms());

        RFInteractionList interactions = new RFInteractionList(ligand, protein, shortestOnly);

        // 输出表头
        System.out.println("idx\tPAtom\tChain\tResidue\tPAtomName\tLAtom\tPType\tLType\tDistance\tRelDistance\tP2LAngle\tL2PAngle\tP2LTorsion\tL2PTorsion\tRawRF\tRF");
        for (int i = 0; i < interactions.size(); i++) {
            RFInteraction it = interactions.get(i);
            int pAtom = it.getPAtom();

            // 蛋白残基信息
            String chain = protein.getAtomChainId(pAtom);
            String residue = protein.getAtomAmino(pAtom);
            int resSeq = protein.getResSequence(pAtom);
            String atomName = protein.getAtomName(pAtom);
            String resFull = residue + resSeq;

            // 角度信息（原始值为弧度，转换为度）
            double p2lAngleRad = it.getP2LAngle();
            double l2pAngleRad = it.getL2PAngle();
            double p2lTorsionRad = it.getP2LTorsion();
            double l2pTorsionRad = it.getL2PTorsion();

            double p2lAngle = p2lAngleRad * 57.29577951308232;
            double l2pAngle = l2pAngleRad * 57.29577951308232;
            double p2lTorsion = p2lTorsionRad * 57.29577951308232;
            double l2pTorsion = l2pTorsionRad * 57.29577951308232;

            System.out.printf("%d\t%d\t%s\t%s\t%s\t%d\t%d\t%d\t%.3f\t%.3f\t%.1f\t%.1f\t%.1f\t%.1f\t%.4f\t%.4f%n",
                    i,
                    pAtom,
                    chain,
                    resFull,
                    atomName,
                    it.getLAtom(),
                    it.getPType(), it.getLType(),
                    it.getDistance(), it.getRelDistance(),
                    p2lAngle,
                    l2pAngle,
                    p2lTorsion,
                    l2pTorsion,
                    it.getRawRFValue(),
                    it.getRFValue(new double[1], new double[1]));
        }
        System.err.println("Total interactions: " + interactions.size());
    }

    /** PDB -> Molecule3D */
    private static Molecule3D readProtein(String path) throws Exception {
        PDBFileEntry entry = new PDBFileParser().parse(new File(path));
        Map<String, List<Molecule3D>> groups = entry.extractMols(false, false);
        List<Molecule3D> proteins = groups.get(StructureAssembler.PROTEIN_GROUP);
        if (proteins == null || proteins.isEmpty())
            throw new IllegalStateException("No protein group found in " + path
                    + "; available groups: " + groups.keySet());
        Molecule3D protein = proteins.get(0);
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
