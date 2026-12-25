"""Streamlit front end for AutoDock Vina docking."""

import os
import tempfile
import time

import matplotlib.pyplot as plt
import pandas as pd
import streamlit as st
import streamlit.components.v1 as components

import docking as D

st.set_page_config(page_title="Vina docking", page_icon="*", layout="wide")

PRESETS = {
    "1IEP - Abl kinase + imatinib (leukemia)": {
        "pdb_id": "1IEP",
        "smiles": "CC1=C(C=C(C=C1)NC(=O)C2=CC=C(C=C2)CN3CCN(CC3)C)NC4=NC=CC(=N4)C5=CN=CC=C5",
        "label": "imatinib",
    },
    "1M17 - EGFR kinase + erlotinib (lung cancer)": {
        "pdb_id": "1M17",
        "smiles": "C#Cc1cccc(Nc2ncnc3cc(OCCOC)c(OCCOC)cc23)c1",
        "label": "erlotinib",
    },
    "1EVE - acetylcholinesterase + donepezil (Alzheimer's)": {
        "pdb_id": "1EVE",
        "smiles": "COc1cc2c(cc1OC)C(=O)C(CC1CCN(Cc3ccccc3)CC1)C2",
        "label": "donepezil",
    },
    "3LN1 - COX-2 + celecoxib (inflammation)": {
        "pdb_id": "3LN1",
        "smiles": "Cc1ccc(-c2cc(C(F)(F)F)nn2-c2ccc(S(N)(=O)=O)cc2)cc1",
        "label": "celecoxib",
    },
}


# ---------------------------------------------------------------- setup

@st.cache_resource(show_spinner="Fetching the Vina binary...")
def get_vina():
    cache_dir = os.path.join(tempfile.gettempdir(), "vina_bin")
    path = D.ensure_vina(cache_dir)
    return path, D.vina_version(path)


@st.cache_data(show_spinner="Downloading structure from RCSB...", ttl=3600)
def get_pdb(pdb_id):
    return D.fetch_pdb(pdb_id)


@st.cache_data(show_spinner="Looking up the bound molecule...", ttl=3600)
def get_component_smiles(comp_id):
    return D.ligand_smiles_from_pdb(comp_id)


def workdir():
    if "workdir" not in st.session_state:
        st.session_state["workdir"] = tempfile.mkdtemp(prefix="dock_")
    return st.session_state["workdir"]


def reset_receptor():
    for key in ("receptor_pdbqt", "box", "receptor_txt", "ligand_txt",
                "pocket_labels", "results"):
        st.session_state.pop(key, None)


# ---------------------------------------------------------------- sidebar

st.sidebar.header("Target")

mode = st.sidebar.radio("Structure source", ["Preset", "PDB code", "Upload a PDB file"],
                        on_change=reset_receptor)

pdb_text = None
preset = None

if mode == "Preset":
    choice = st.sidebar.selectbox("Known complex", list(PRESETS), on_change=reset_receptor)
    preset = PRESETS[choice]
    try:
        pdb_text = get_pdb(preset["pdb_id"])
    except Exception as error:
        st.sidebar.error(f"Download failed: {error}")

elif mode == "PDB code":
    code = st.sidebar.text_input("4-character code", value="1IEP",
                                 on_change=reset_receptor).strip().upper()
    if code:
        try:
            pdb_text = get_pdb(code)
        except Exception as error:
            st.sidebar.error(f"Download failed: {error}")

else:
    upload = st.sidebar.file_uploader("PDB file", type=["pdb", "ent"],
                                      on_change=reset_receptor)
    if upload is not None:
        pdb_text = upload.getvalue().decode("utf-8", errors="replace")

if pdb_text is None:
    st.title("Molecular docking with AutoDock Vina")
    st.info("Pick a structure in the sidebar to begin.")
    st.stop()

chains = D.list_chains(pdb_text)
if not chains:
    st.error("No protein chains found in this file.")
    st.stop()

picked_chains = st.sidebar.multiselect(
    "Chains to keep", chains, default=chains[:1], on_change=reset_receptor,
    help="Most structures hold several copies. Keep one, unless the pocket sits "
         "between two chains.")

candidates = D.list_hetatm_ligands(pdb_text)
options = ["(none - set the box by hand)"]
for item in candidates:
    options.append(f"{item['resname']} {item['chain']}{item['resnum']}  "
                   f"({item['natoms']} atoms)")

picked_ligand = st.sidebar.selectbox(
    "Bound molecule marking the pocket", options, index=1 if candidates else 0,
    on_change=reset_receptor,
    help="A molecule already sitting in the structure shows where the pocket is, "
         "and doubles as the answer key for validation.")

ligand_record = None
if picked_ligand != options[0]:
    ligand_record = candidates[options.index(picked_ligand) - 1]

padding = 4.0
box_center = None
box_size = None

if ligand_record is not None:
    padding = st.sidebar.slider("Box padding around it (A)", 0.0, 10.0, 4.0, 0.5,
                                on_change=reset_receptor)
else:
    st.sidebar.caption("No reference molecule, so give the box yourself.")
    col_a, col_b = st.sidebar.columns(2)
    box_center = (col_a.number_input("center x", value=0.0, on_change=reset_receptor),
                  col_a.number_input("center y", value=0.0, on_change=reset_receptor),
                  col_a.number_input("center z", value=0.0, on_change=reset_receptor))
    box_size = (col_b.number_input("size x", value=22.0, min_value=6.0, max_value=40.0,
                                   on_change=reset_receptor),
                col_b.number_input("size y", value=22.0, min_value=6.0, max_value=40.0,
                                   on_change=reset_receptor),
                col_b.number_input("size z", value=22.0, min_value=6.0, max_value=40.0,
                                   on_change=reset_receptor))

st.sidebar.divider()
st.sidebar.header("Search")
exhaustiveness = st.sidebar.slider("Exhaustiveness", 1, 32, 8,
                                   help="Independent search runs. More is more reliable "
                                        "and slower, roughly linearly.")
num_modes = st.sidebar.slider("Poses to keep", 1, 20, 9)
seed = st.sidebar.number_input("Random seed", value=42, step=1,
                               help="Fixed seed means repeatable results.")


# ---------------------------------------------------------------- main

st.title("Molecular docking with AutoDock Vina")

title = D.structure_title(pdb_text)
if title:
    st.caption(title)

missing_scripts, missing_modules = D.check_dependencies()

if missing_modules:
    st.error(
        "Missing Python packages: **" + ", ".join(missing_modules) + "**\n\n"
        "Meeko ships no dependency metadata, so pip does not install these for you. "
        "Add them to `requirements.txt` and redeploy."
    )
    st.stop()

if missing_scripts:
    st.error("Meeko command line scripts are not on PATH: " + ", ".join(missing_scripts))
    st.stop()

vina_path, vina_label = get_vina()

tab_dock, tab_pocket, tab_about = st.tabs(["Dock", "Pocket", "About"])

with tab_dock:
    left, right = st.columns([1, 1])

    with left:
        st.subheader("1. Prepare the receptor")
        st.caption(f"{vina_label} - {len(picked_chains)} chain(s) selected")

        if st.button("Prepare receptor", type="secondary", use_container_width=True):
            if not picked_chains:
                st.error("Select at least one chain.")
            else:
                try:
                    receptor_txt, ligand_txt = D.split_structure(
                        pdb_text, picked_chains, ligand_record)

                    with st.spinner("Adding hydrogens, assigning charges, building the box..."):
                        receptor_pdbqt, box = D.prepare_receptor(
                            workdir(), receptor_txt, ligand_txt or None,
                            padding=padding, box_center=box_center, box_size=box_size)

                    st.session_state["receptor_pdbqt"] = receptor_pdbqt
                    st.session_state["box"] = box
                    st.session_state["receptor_txt"] = receptor_txt
                    st.session_state["ligand_txt"] = ligand_txt

                    if ligand_txt:
                        numbers, labels = D.pocket_residues(receptor_txt, ligand_txt)
                        st.session_state["pocket_resi"] = numbers
                        st.session_state["pocket_labels"] = labels
                except Exception as error:
                    st.error(str(error))

        if "box" in st.session_state:
            box = st.session_state["box"]
            volume = box["size_x"] * box["size_y"] * box["size_z"]
            st.success(f"Receptor ready. Box volume {volume:,.0f} A^3")
            st.dataframe(pd.DataFrame([{
                "center x": round(box["center_x"], 2),
                "center y": round(box["center_y"], 2),
                "center z": round(box["center_z"], 2),
                "size x": round(box["size_x"], 2),
                "size y": round(box["size_y"], 2),
                "size z": round(box["size_z"], 2),
            }]), hide_index=True, use_container_width=True)

    with right:
        st.subheader("2. Choose the molecule to dock")

        default_smiles = preset["smiles"] if preset else ""
        if not default_smiles and ligand_record is not None:
            if st.button(f"Fetch SMILES for {ligand_record['resname']} from RCSB"):
                fetched = get_component_smiles(ligand_record["resname"])
                if fetched:
                    st.session_state["smiles_box"] = fetched
                else:
                    st.warning("RCSB had no SMILES for that component.")

        smiles = st.text_area(
            "SMILES", value=st.session_state.get("smiles_box", default_smiles),
            height=100, key="smiles_box",
            help="Build ligands from SMILES or SDF, never from a PDB file -- PDB "
                 "carries no bond orders.")

        ligand_name = st.text_input("Name", value=(preset["label"] if preset else "ligand"))

        ready = "receptor_pdbqt" in st.session_state and bool(smiles.strip())
        if st.button("Dock", type="primary", disabled=not ready,
                     use_container_width=True):
            try:
                with st.spinner("Building a 3D conformer..."):
                    ligand_pdbqt, heavy, torsions = D.prepare_ligand(
                        workdir(), smiles.strip(), "ligand")

                started = time.time()
                with st.spinner(f"Docking: {exhaustiveness} runs, "
                                f"{torsions} rotatable bonds. This takes a while."):
                    out_pdbqt, log = D.dock(
                        vina_path, workdir(), st.session_state["receptor_pdbqt"],
                        ligand_pdbqt, exhaustiveness=exhaustiveness,
                        num_modes=num_modes, seed=int(seed))
                elapsed = time.time() - started

                affinities = D.read_affinities(out_pdbqt)
                sdf_path = D.export_poses(out_pdbqt,
                                          os.path.join(workdir(), "poses.sdf"))

                rmsds = [None for _ in affinities]
                if st.session_state.get("ligand_txt"):
                    rmsds = D.pose_rmsd(sdf_path, st.session_state["ligand_txt"],
                                        smiles.strip(), workdir())

                st.session_state["results"] = {
                    "affinities": affinities,
                    "rmsds": rmsds,
                    "sdf_path": sdf_path,
                    "out_pdbqt": out_pdbqt,
                    "elapsed": elapsed,
                    "heavy": heavy,
                    "torsions": torsions,
                    "name": ligand_name,
                    "log": log,
                }
            except Exception as error:
                st.error(str(error))

        if "receptor_pdbqt" not in st.session_state:
            st.caption("Prepare the receptor first.")

    results = st.session_state.get("results")

    if results:
        st.divider()
        st.subheader("3. Results")

        best = results["affinities"][0]
        efficiency = -best / results["heavy"] if results["heavy"] else 0.0

        col1, col2, col3, col4 = st.columns(4)
        col1.metric("Best score", f"{best:.2f}", help="kcal/mol, more negative is tighter")
        col2.metric("Ligand efficiency", f"{efficiency:.3f}",
                    help="kcal/mol per heavy atom; corrects for molecule size")
        col3.metric("Rotatable bonds", results["torsions"])
        col4.metric("Run time", f"{results['elapsed']:.0f} s")

        top_rmsd = results["rmsds"][0] if results["rmsds"] else None
        if top_rmsd is not None:
            if top_rmsd < 2.0:
                st.success(f"Redocking check: top pose is {top_rmsd:.2f} A from the "
                           "crystal pose. Under 2 A, so this setup reproduces reality.")
            elif top_rmsd < 3.0:
                st.warning(f"Redocking check: {top_rmsd:.2f} A. Borderline -- check "
                           "protonation, box size and alternate conformations.")
            else:
                st.error(f"Redocking check: {top_rmsd:.2f} A. Something is wrong with "
                         "the setup; fix it before trusting any score.")
        elif st.session_state.get("ligand_txt"):
            st.caption("RMSD could not be computed -- the crystal ligand usually has "
                       "atoms missing, so the SMILES template did not match.")

        rows = []
        for index, affinity in enumerate(results["affinities"]):
            rmsd = results["rmsds"][index] if index < len(results["rmsds"]) else None
            rows.append({
                "mode": index + 1,
                "affinity (kcal/mol)": affinity,
                "RMSD to crystal (A)": None if rmsd is None else round(rmsd, 2),
            })
        table = pd.DataFrame(rows)

        chart_col, table_col = st.columns([1, 1])

        with table_col:
            st.dataframe(table, hide_index=True, use_container_width=True)

        with chart_col:
            fig, axis = plt.subplots(figsize=(5, 3.2))
            fig.patch.set_alpha(0.0)
            axis.set_facecolor("none")
            plt.bar(table["mode"], table["affinity (kcal/mol)"], color="#e0a458")
            plt.xlabel("binding mode", color="#e6edf3")
            plt.ylabel("Vina score (kcal/mol)", color="#e6edf3")
            plt.axhline(0, color="#8b9bab", linewidth=0.8)
            axis.tick_params(colors="#8b9bab")
            for side in ("top", "right"):
                axis.spines[side].set_visible(False)
            for side in ("left", "bottom"):
                axis.spines[side].set_color("#26323f")
            axis.invert_yaxis()
            plt.tight_layout()
            st.pyplot(fig, use_container_width=True)
            plt.close(fig)

        st.subheader("Best pose")
        show_surface = st.checkbox("Show the pocket walls", value=True)
        show_crystal = st.checkbox("Show the crystal pose for comparison",
                                   value=bool(st.session_state.get("ligand_txt")),
                                   disabled=not st.session_state.get("ligand_txt"))

        try:
            from rdkit import Chem
            poses = []
            for pose in Chem.SDMolSupplier(results["sdf_path"]):
                poses.append(pose)

            pose_index = 0
            if len(poses) > 1:
                pose_index = st.select_slider(
                    "Pose", options=list(range(len(poses))),
                    format_func=lambda i: f"mode {i + 1} "
                                          f"({results['affinities'][i]:.2f})")

            molblock = Chem.MolToMolBlock(poses[pose_index]) if poses[pose_index] else None

            html = D.viewer_html(
                st.session_state["receptor_txt"],
                pose_molblock=molblock,
                crystal_txt=st.session_state.get("ligand_txt") if show_crystal else None,
                pocket_resi=st.session_state.get("pocket_resi"),
                box=st.session_state.get("box"),
                show_surface=show_surface,
            )
            components.html(html, height=540)
            st.caption("cyan = docked pose | magenta = crystal pose | "
                       "orange = pocket walls and search box")
        except Exception as error:
            st.warning(f"Could not render the 3D view: {error}")

        st.subheader("Downloads")
        down1, down2, down3 = st.columns(3)
        with down1:
            st.download_button("Poses (SDF)", open(results["sdf_path"], "rb").read(),
                               file_name=f"{results['name']}_poses.sdf",
                               use_container_width=True)
        with down2:
            st.download_button("Poses (PDBQT)", open(results["out_pdbqt"], "rb").read(),
                               file_name=f"{results['name']}_docked.pdbqt",
                               use_container_width=True)
        with down3:
            st.download_button("Receptor (PDBQT)",
                               open(st.session_state["receptor_pdbqt"], "rb").read(),
                               file_name="receptor.pdbqt", use_container_width=True)

        with st.expander("Vina log"):
            st.code(results["log"])


with tab_pocket:
    st.subheader("The pocket")

    if "receptor_txt" not in st.session_state:
        st.info("Prepare the receptor on the Dock tab first.")
    elif not st.session_state.get("ligand_txt"):
        st.info("Pocket residues are found from the bound molecule. Select one in the "
                "sidebar to see them.")
    else:
        labels = st.session_state.get("pocket_labels", [])
        st.write(f"**{len(labels)} residues** have an atom within 5 A of "
                 f"the bound molecule. These form the walls of the pocket.")
        st.code("  ".join(labels), language=None)

        html = D.viewer_html(
            st.session_state["receptor_txt"],
            crystal_txt=st.session_state["ligand_txt"],
            pocket_resi=st.session_state.get("pocket_resi"),
            box=st.session_state.get("box"),
            show_surface=True,
            height=560,
        )
        components.html(html, height=580)
        st.caption("magenta = the bound molecule | orange = pocket walls and search box")


with tab_about:
    st.markdown(
        """
### What this does

Docking is a stochastic optimiser over an empirical scoring function. The ligand gets
a pose vector of 3 translations, 4 quaternion components and one dihedral per rotatable
bond, so the search runs in 12-20 dimensions. Vina samples it by iterated local search
and scores each pose with five fitted pairwise terms evaluated on a 0.375 A grid.

**The score is not a free energy.** Typical error is 2-3 kcal/mol, which is about three
orders of magnitude in binding constant, so -9.2 and -8.7 are the same number. It is
useful for ranking a library, not for predicting affinity.

### Why the redocking check matters

A score on its own says nothing about whether the setup is right. Dock the molecule that
was crystallised in this structure back into it and measure how far it lands from where
it actually sits:

* under 2 A - the setup reproduces reality
* 2 to 3 A - borderline; check protonation, box size, alternate conformations
* over 3 A - something is wrong; fix it before trusting anything else

### Common mistakes

1. Building the ligand from a PDB file. No bond orders, so aromaticity and protonation
   get guessed wrong.
2. Wrong protonation state. Vina has no pH model; put the charge in the SMILES yourself.
3. Box too large. Grid points and search volume both scale with it, so at fixed
   exhaustiveness the sampling spreads thin.
4. Rigid receptor. Side chains cannot move, so a pocket that must open stays shut.
5. No seed, so results change between runs.
6. No redocking check, so every number downstream is unverified.
        """
    )
