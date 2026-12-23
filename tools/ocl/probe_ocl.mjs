import OCL from "openchemlib";
import fs from "node:fs";

const raw = fs.readFileSync(0, "utf8");
const smilesList = JSON.parse(raw);

const out = smilesList.map((smi) => {
  try {
    const mol = OCL.Molecule.fromSmiles(smi);
    if (!mol || mol.getAllAtoms() === 0) {
      return { ok: false, formula: null, canonical: null, idcode: null };
    }
    const formula = mol.getMolecularFormula().formula;
    const canonical = mol.toIsomericSmiles();
    const idcode = mol.getIDCode();
    return { ok: true, formula, canonical, idcode };
  } catch {
    return { ok: false, formula: null, canonical: null, idcode: null };
  }
});

process.stdout.write(JSON.stringify(out));
