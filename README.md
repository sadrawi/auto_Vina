# Vina docking — Streamlit app

Molecular docking with AutoDock Vina in the browser. Pick a protein, give a SMILES
string, dock it, and check the result against the crystal pose.

Built as a teaching tool: the redocking validation is a first-class part of the
interface rather than an afterthought, because a docking score means nothing until
you know the setup reproduces a case with a known answer.

## What it does

1. Fetches a structure from RCSB (or takes an uploaded PDB file).
2. Splits it into protein and bound molecule, dropping waters, ions and buffer.
3. Prepares the receptor with Meeko — hydrogens, Gasteiger charges, AutoDock atom
   types — and derives the search box from the bound molecule.
4. Builds the ligand in 3D from SMILES with RDKit (ETKDGv3 + MMFF).
5. Docks with Vina and reports scores, ligand efficiency, and RMSD to the crystal pose.
6. Shows the result in 3D with the pocket walls and search box drawn in.

## Files

| File | Purpose |
|---|---|
| `app.py` | Streamlit UI |
| `docking.py` | All the logic — no Streamlit imports, so it can be tested headlessly |
| `requirements.txt` | Python dependencies |
| `packages.txt` | apt packages for Streamlit Community Cloud |
| `.streamlit/config.toml` | Dark theme, upload limit |

## Deploy on Streamlit Community Cloud

1. Push this folder to a public GitHub repository.
2. Go to [share.streamlit.io](https://share.streamlit.io) and create a new app
   pointing at your repo, branch, and `app.py`.
3. Under **Advanced settings**, set the Python version to **3.12**.
4. Deploy. The first build takes a few minutes (RDKit is a large wheel).

The Vina binary is **not** in the repo. It is downloaded from the GitHub release on
first use and cached in the container's temp directory, so it costs a few seconds once
per app restart and nothing after that.

### Resource notes

Docking a flexible ligand such as imatinib at exhaustiveness 8 takes **40–60 seconds**
on two cores. Community Cloud gives you modest CPU, so:

- Keep exhaustiveness at 8 for interactive use. Raise it only when you need reliability.
- Drop it to 4 for a quick pass over several molecules.
- The app blocks while docking. That is expected — Vina has no progress callback.

If the app sleeps from inactivity, the cached Vina binary is lost and gets re-downloaded
on the next wake. That is normal.

## Run locally

```bash
git clone <your repo>
cd vina-docking-app
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
streamlit run app.py
```

Linux or WSL. The Vina binary this app downloads is `linux_x86_64`; on macOS or
Windows, install Vina yourself and point `docking.ensure_vina` at it.

## Presets

Four complexes where the medicine was crystallised in place, so the redocking check
has an answer key:

| Target | Medicine | Disease |
|---|---|---|
| `1IEP` Abl kinase | imatinib | chronic myeloid leukemia |
| `1M17` EGFR kinase | erlotinib | lung cancer |
| `1EVE` acetylcholinesterase | donepezil | Alzheimer's |
| `3LN1` COX-2 | celecoxib | inflammation |

Any other 4-character PDB code works too. If the structure holds no bound molecule,
set the box centre and size by hand in the sidebar.

## Reading the numbers

The Vina score is an empirical fit, in kcal/mol, not a free energy. Typical error is
2–3 kcal/mol — roughly three orders of magnitude in binding constant — so −9.2 and
−8.7 are the same number. Use it to rank a library, not to predict affinity.

The redocking RMSD is the number that tells you whether to trust anything else:

- **under 2 Å** — the setup reproduces reality
- **2–3 Å** — borderline; check protonation, box size, alternate conformations
- **over 3 Å** — something is wrong; fix it before reading any score

## Known limitations

- The receptor is rigid. Pockets that must open to admit a ligand will not.
- No pH model. If your ligand should be charged at pH 7.4, put the charge in the SMILES.
- Only one ligand at a time. For a real virtual screen, run Vina in a loop offline.
- Chains are filtered to the ones you pick, and alternate locations other than `A` are
  dropped. For a pocket that sits between two chains, select both.
