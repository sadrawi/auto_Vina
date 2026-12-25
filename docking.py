"""Core docking logic. No Streamlit imports here, so this module can be tested headlessly."""

import json
import os
import shutil
import stat
import subprocess
import urllib.request
from math import dist

VINA_VERSION = "1.2.7"
VINA_URL = (
    "https://github.com/ccsb-scripps/AutoDock-Vina/releases/download/"
    f"v{VINA_VERSION}/vina_{VINA_VERSION}_linux_x86_64"
)

AMINO_ACIDS = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    "MSE", "SEC", "PYL",
}

SOLVENT = {
    "HOH", "WAT", "DOD", "SO4", "PO4", "GOL", "EDO", "PEG", "MPD", "TRS",
    "ACT", "DMS", "IOD", "CL", "NA", "K", "MG", "CA", "ZN", "MN", "FE",
    "NO3", "FMT", "ACY", "BME", "CIT", "EPE", "IMD", "NH4", "CO3",
}


# ---------------------------------------------------------------- binary

def ensure_vina(cache_dir):
    """Download the statically linked Vina binary once, return its path."""
    os.makedirs(cache_dir, exist_ok=True)
    target = os.path.join(cache_dir, f"vina_{VINA_VERSION}")

    if not os.path.exists(target):
        tmp = target + ".part"
        urllib.request.urlretrieve(VINA_URL, tmp)
        os.replace(tmp, target)

    mode = os.stat(target).st_mode
    os.chmod(target, mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    return target


def vina_version(vina_path):
    result = subprocess.run([vina_path, "--version"], capture_output=True, text=True)
    return result.stdout.strip().splitlines()[0] if result.stdout else "unknown"


def check_dependencies():
    """Report anything Meeko needs but pip did not install.

    Meeko 0.9.0 ships no dependency metadata, so pip installs none of its
    requirements. Worse, it imports gemmi and scipy lazily from inside
    functions, so a missing one surfaces as a traceback partway through a run
    rather than at import time. Check up front instead.

    Returns (missing_scripts, missing_modules)."""
    import importlib.util

    missing_scripts = []
    for script in ("mk_prepare_ligand.py", "mk_prepare_receptor.py", "mk_export.py"):
        if shutil.which(script) is None:
            missing_scripts.append(script)

    missing_modules = []
    for module in ("rdkit", "numpy", "scipy", "gemmi"):
        try:
            if importlib.util.find_spec(module) is None:
                missing_modules.append(module)
        except (ImportError, ValueError):
            missing_modules.append(module)

    return missing_scripts, missing_modules


def run(cmd, timeout=900):
    """Run a command, raise RuntimeError carrying its output on failure."""
    result = subprocess.run([str(c) for c in cmd], capture_output=True,
                            text=True, timeout=timeout)
    if result.returncode != 0:
        raise RuntimeError(
            f"{os.path.basename(str(cmd[0]))} failed (exit {result.returncode})\n\n"
            f"{result.stdout}\n{result.stderr}"
        )
    return result.stdout


# ---------------------------------------------------------------- structures

def fetch_pdb(pdb_id):
    pdb_id = pdb_id.strip().upper()
    if len(pdb_id) != 4 or not pdb_id.isalnum():
        raise ValueError(f"'{pdb_id}' is not a 4-character PDB code")

    url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
    with urllib.request.urlopen(url, timeout=60) as handle:
        return handle.read().decode("utf-8", errors="replace")


def structure_title(pdb_text):
    parts = []
    for line in pdb_text.splitlines():
        if line.startswith("TITLE"):
            parts.append(line[10:].strip())
    return " ".join(parts).strip()


def list_chains(pdb_text):
    chains = set()
    for line in pdb_text.splitlines():
        if line.startswith("ATOM") and line[17:20].strip() in AMINO_ACIDS:
            chains.add(line[21])
    return sorted(chains)


def list_hetatm_ligands(pdb_text, min_atoms=6):
    """Candidate bound molecules, biggest first. These mark where the pockets are."""
    counts = {}
    for line in pdb_text.splitlines():
        if not line.startswith("HETATM"):
            continue
        resname = line[17:20].strip()
        if resname in SOLVENT or resname in AMINO_ACIDS:
            continue
        if line[76:78].strip() == "H":
            continue
        key = (resname, line[21], line[22:26].strip())
        counts[key] = counts.get(key, 0) + 1

    found = []
    for key, natoms in counts.items():
        if natoms >= min_atoms:
            found.append({"resname": key[0], "chain": key[1],
                          "resnum": key[2], "natoms": natoms})

    found.sort(key=lambda item: item["natoms"], reverse=True)
    return found


def split_structure(pdb_text, chains, ligand=None):
    """Return (receptor_pdb_text, ligand_pdb_text). ligand may be None."""
    chains = set(chains)
    receptor_lines = []
    ligand_lines = []

    for line in pdb_text.splitlines(keepends=True):
        record = line[0:6].strip()
        if record not in ("ATOM", "HETATM"):
            continue
        if line[16] not in (" ", "A"):
            continue

        resname = line[17:20].strip()
        chain = line[21]
        resnum = line[22:26].strip()

        if record == "ATOM" and resname in AMINO_ACIDS and chain in chains:
            receptor_lines.append(line)
        elif ligand is not None and record == "HETATM":
            same = (resname == ligand["resname"]
                    and chain == ligand["chain"]
                    and resnum == ligand["resnum"])
            if same:
                ligand_lines.append(line)

    if not receptor_lines:
        raise ValueError("no protein atoms left after filtering -- check the chain selection")

    receptor = "".join(receptor_lines) + "END\n"
    bound = "".join(ligand_lines) + "END\n" if ligand_lines else ""
    return receptor, bound


# ---------------------------------------------------------------- preparation

def prepare_receptor(workdir, receptor_pdb_text, ligand_pdb_text=None,
                     padding=4.0, box_center=None, box_size=None):
    """Write receptor.pdbqt and a Vina config. Returns (pdbqt_path, box dict)."""
    receptor_pdb = os.path.join(workdir, "receptor_clean.pdb")
    with open(receptor_pdb, "w") as handle:
        handle.write(receptor_pdb_text)

    cmd = ["mk_prepare_receptor.py",
           "--read_pdb", receptor_pdb,
           "-o", os.path.join(workdir, "receptor"),
           "-p", "-v", "-x"]

    if ligand_pdb_text:
        ref_pdb = os.path.join(workdir, "ref_ligand.pdb")
        with open(ref_pdb, "w") as handle:
            handle.write(ligand_pdb_text)
        cmd += ["--box_enveloping", ref_pdb, "--padding", str(padding)]
    else:
        if box_center is None or box_size is None:
            raise ValueError("without a reference ligand you must give a box centre and size")
        cmd += ["--box_center", str(box_center[0]), str(box_center[1]), str(box_center[2]),
                "--box_size", str(box_size[0]), str(box_size[1]), str(box_size[2])]

    run(cmd)

    pdbqt = os.path.join(workdir, "receptor.pdbqt")
    config = os.path.join(workdir, "receptor.box.txt")
    if not os.path.exists(pdbqt):
        raise RuntimeError("Meeko did not write receptor.pdbqt")

    box = {}
    for line in open(config):
        if "=" in line:
            key, value = line.split("=")
            box[key.strip()] = float(value)

    return pdbqt, box


def prepare_ligand(workdir, smiles, name="ligand", seed=0xC0FFEE):
    """SMILES -> 3D -> PDBQT. Returns (pdbqt_path, heavy_atoms, torsions)."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError("RDKit could not parse that SMILES string")

    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    if AllChem.EmbedMolecule(mol, params) != 0:
        params.useRandomCoords = True
        if AllChem.EmbedMolecule(mol, params) != 0:
            raise RuntimeError("could not generate a 3D conformer for this molecule")

    AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)

    sdf = os.path.join(workdir, f"{name}.sdf")
    writer = Chem.SDWriter(sdf)
    writer.write(mol)
    writer.close()

    pdbqt = os.path.join(workdir, f"{name}.pdbqt")
    run(["mk_prepare_ligand.py", "-i", sdf, "-o", pdbqt])

    torsions = 0
    for line in open(pdbqt):
        if line.startswith("BRANCH"):
            torsions += 1

    return pdbqt, mol.GetNumHeavyAtoms(), torsions


def ligand_smiles_from_pdb(comp_id):
    """Ask RCSB for the SMILES of a bound molecule, so it need not be typed by hand."""
    url = f"https://data.rcsb.org/rest/v1/core/chemcomp/{comp_id.strip().upper()}"
    try:
        with urllib.request.urlopen(url, timeout=30) as handle:
            data = json.load(handle)
    except Exception:
        return None

    found = []
    for entry in data.get("pdbx_chem_comp_descriptor", []) or []:
        if "SMILES" in (entry.get("type") or ""):
            if entry.get("descriptor"):
                found.append(entry["descriptor"])

    descriptor = data.get("rcsb_chem_comp_descriptor") or {}
    for key in ("SMILES_stereo", "SMILES"):
        if descriptor.get(key):
            found.append(descriptor[key])

    if not found:
        return None
    return max(found, key=len)


# ---------------------------------------------------------------- docking

def dock(vina_path, workdir, receptor_pdbqt, ligand_pdbqt,
         exhaustiveness=8, num_modes=9, seed=42, cpu=None, out_name="docked"):
    if cpu is None:
        try:
            cpu = len(os.sched_getaffinity(0))
        except AttributeError:
            cpu = os.cpu_count() or 1

    out_pdbqt = os.path.join(workdir, f"{out_name}.pdbqt")
    log = run([
        vina_path,
        "--receptor", receptor_pdbqt,
        "--ligand", ligand_pdbqt,
        "--config", os.path.join(workdir, "receptor.box.txt"),
        "--exhaustiveness", exhaustiveness,
        "--num_modes", num_modes,
        "--seed", seed,
        "--cpu", cpu,
        "--out", out_pdbqt,
    ])
    return out_pdbqt, log


def read_affinities(pdbqt_path):
    affinities = []
    for line in open(pdbqt_path):
        if line.startswith("REMARK VINA RESULT:"):
            affinities.append(float(line.split()[3]))
    return affinities


def export_poses(docked_pdbqt, sdf_path):
    run(["mk_export.py", docked_pdbqt, "-s", sdf_path])
    return sdf_path


def pose_rmsd(poses_sdf, ref_ligand_pdb_text, smiles, workdir):
    """RMSD of each pose against the crystal pose, without superposition.

    Returns a list the same length as the poses, with None where it could not
    be computed (the crystal ligand often has atoms missing)."""
    from rdkit import Chem
    from rdkit.Chem import AllChem, rdMolAlign

    ref_path = os.path.join(workdir, "_rmsd_ref.pdb")
    with open(ref_path, "w") as handle:
        handle.write(ref_ligand_pdb_text)

    poses = []
    for pose in Chem.SDMolSupplier(poses_sdf):
        poses.append(pose)

    try:
        reference = Chem.MolFromPDBFile(ref_path, removeHs=True, sanitize=False)
        template = Chem.MolFromSmiles(smiles)
        reference = AllChem.AssignBondOrdersFromTemplate(template, reference)
        reference = Chem.RemoveHs(reference)
    except Exception:
        return [None for _ in poses]

    values = []
    for pose in poses:
        if pose is None:
            values.append(None)
            continue
        try:
            values.append(rdMolAlign.CalcRMS(Chem.RemoveHs(pose), reference))
        except Exception:
            values.append(None)
    return values


def viewer_html(receptor_txt, pose_molblock=None, crystal_txt=None,
                pocket_resi=None, box=None, show_surface=True, height=520):
    """Build a standalone 3Dmol.js page for embedding in Streamlit."""
    import py3Dmol

    view = py3Dmol.view(width="100%", height=height)
    view.setBackgroundColor("#0e1117")

    view.addModel(receptor_txt, "pdb")
    view.setStyle({"model": 0}, {"cartoon": {"color": "#58697a", "opacity": 0.9}})

    model_index = 0
    pose_model = None

    if pose_molblock:
        model_index += 1
        pose_model = model_index
        view.addModel(pose_molblock, "mol")
        view.setStyle({"model": model_index},
                      {"stick": {"colorscheme": "cyanCarbon", "radius": 0.2}})

    if crystal_txt:
        model_index += 1
        view.addModel(crystal_txt, "pdb")
        view.setStyle({"model": model_index},
                      {"stick": {"colorscheme": "magentaCarbon", "radius": 0.12}})

    if show_surface and pocket_resi:
        view.addSurface(py3Dmol.MS, {"opacity": 0.9, "color": "#e0a458"},
                        {"model": 0, "resi": list(pocket_resi)})

    if box:
        view.addBox({
            "center": {"x": box["center_x"], "y": box["center_y"], "z": box["center_z"]},
            "dimensions": {"w": box["size_x"], "h": box["size_y"], "d": box["size_z"]},
            "color": "orange", "opacity": 0.15,
        })

    if pose_model is not None:
        view.zoomTo({"model": pose_model})
        view.zoom(0.6)
    elif crystal_txt:
        view.zoomTo({"model": model_index})
        view.zoom(0.6)
    else:
        view.zoomTo()

    return view._make_html()


def pocket_residues(receptor_pdb_text, ligand_pdb_text, cutoff=5.0):
    """Residue numbers with an atom within cutoff Angstrom of the bound molecule."""
    protein = []
    for line in receptor_pdb_text.splitlines():
        if line.startswith("ATOM"):
            protein.append((int(line[22:26]), line[17:20].strip(),
                            float(line[30:38]), float(line[38:46]), float(line[46:54])))

    ligand = []
    for line in ligand_pdb_text.splitlines():
        if line.startswith(("ATOM", "HETATM")):
            ligand.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))

    if not ligand:
        return [], []

    near = {}
    for resnum, resname, x, y, z in protein:
        if resnum in near:
            continue
        for lx, ly, lz in ligand:
            if dist((x, y, z), (lx, ly, lz)) <= cutoff:
                near[resnum] = resname
                break

    numbers = sorted(near)
    labels = []
    for number in numbers:
        labels.append(f"{near[number]}{number}")
    return numbers, labels
