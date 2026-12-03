import py3Dmol
import streamlit as st
import streamlit.components.v1 as components
import pandas as pd
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign

st.set_page_config(page_title="DockPose Studio", page_icon="🧪", layout="wide")

# --- Core Ligand Extraction & RMSD Engine ---
def extract_ligand(uploaded_file):
    name = uploaded_file.name.lower()
    raw = uploaded_file.getvalue().decode("utf-8", errors="ignore")

    if name.endswith(".mol2"):
        mol = Chem.MolFromMol2Block(raw, sanitize=False, removeHs=True)
    elif name.endswith(".pdb"):
        mol = Chem.MolFromPDBBlock(raw, sanitize=False, removeHs=True)
    elif name.endswith(".pdbqt"):
        pdb_block = "\n".join(
            l[:66] for l in raw.splitlines() if l.startswith(("ATOM", "HETATM"))
        )
        mol = Chem.MolFromPDBBlock(pdb_block, sanitize=False, removeHs=True)
    elif name.endswith(".sdf"):
        suppl = Chem.SDMolSupplier()
        suppl.SetData(raw, sanitize=False, removeHs=True)
        mol = suppl[0] if len(suppl) > 0 else None
    else:
        raise ValueError("Unsupported file format. Upload .mol2, .pdb, .sdf, or .pdbqt")

    if mol is None:
        raise ValueError(f"Could not parse '{uploaded_file.name}'. Try uploading a .pdb file instead.")

    # Split disconnected fragments (Protein chains vs Ligand vs Waters)
    fragments = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=False)
    if len(fragments) == 1:
        lig = fragments[0]
    else:
        # Filter for small-molecule ligand size (10 to 100 heavy atoms)
        ligands = [f for f in fragments if 10 <= f.GetNumHeavyAtoms() <= 100]
        if not ligands:
            raise ValueError(f"No small-molecule ligand (10–100 heavy atoms) found in '{uploaded_file.name}'.")
        lig = max(ligands, key=lambda m: m.GetNumHeavyAtoms())

    # Remove any lingering hydrogens and sanitize only the extracted small-molecule ligand
    lig = Chem.RemoveHs(lig, sanitize=False)
    try:
        Chem.SanitizeMol(lig)
    except Exception:
        pass
    return lig

def compute_symmetry_rmsd_and_atom_shifts(ref_mol, docked_mol):
    # Match bond orders and atom mapping cleanly
    try:
        docked_mapped = AllChem.AssignBondOrdersFromTemplate(ref_mol, docked_mol)
    except Exception:
        docked_mapped = docked_mol

    # Symmetry-corrected RDKit RMSD with direct coordinate fallback
    try:
        rmsd = rdMolAlign.CalcRMS(ref_mol, docked_mapped)
    except Exception:
        ref_coords = ref_mol.GetConformer().GetPositions()
        dock_coords = docked_mapped.GetConformer().GetPositions()
        rmsd = float(np.sqrt(np.mean(np.sum((ref_coords - dock_coords) ** 2, axis=1))))

    # Find best symmetry-matched atom mapping to calculate per-atom distance shifts
    matches = ref_mol.GetSubstructMatches(docked_mapped, uniquify=False)
    ref_conf = ref_mol.GetConformer()
    dock_conf = docked_mapped.GetConformer()

    best_shifts = None
    if matches:
        min_msd = float("inf")
        for match in matches:
            shifts = []
            for dock_idx, ref_idx in enumerate(match):
                p1 = np.array(ref_conf.GetAtomPosition(ref_idx))
                p2 = np.array(dock_conf.GetAtomPosition(dock_idx))
                dist = np.linalg.norm(p1 - p2)
                shifts.append((dock_idx, ref_idx, dist))
            msd = np.mean([s[2] ** 2 for s in shifts])
            if msd < min_msd:
                min_msd = msd
                best_shifts = shifts
    else:
        best_shifts = []
        for idx in range(docked_mapped.GetNumAtoms()):
            p1 = np.array(ref_conf.GetAtomPosition(idx))
            p2 = np.array(dock_conf.GetAtomPosition(idx))
            best_shifts.append((idx, idx, np.linalg.norm(p1 - p2)))

    rows = []
    for dock_idx, ref_idx, dist in best_shifts:
        atom = docked_mapped.GetAtomWithIdx(dock_idx)
        rows.append({
            "Atom Index": dock_idx + 1,
            "Element": atom.GetSymbol(),
            "Hybridization": str(atom.GetHybridization()),
            "Aromatic": atom.GetIsAromatic(),
            "Shift Distance (Å)": round(float(dist), 3),
            "Status": "Aligned (< 2.0 Å)" if dist <= 2.0 else "Shifted (> 2.0 Å)"
        })

    return rmsd, docked_mapped, pd.DataFrame(rows)

def render_3d_viewer(ref_mol, docked_mol):
    ref_block = Chem.MolToMolBlock(ref_mol)
    dock_block = Chem.MolToMolBlock(docked_mol)

    view = py3Dmol.view(width=620, height=450)
    view.setBackgroundColor("#0e1117")

    view.addModel(ref_block, "sdf")
    view.setStyle({"model": 0}, {"stick": {"color": "#00ffcc", "radius": 0.22}})

    view.addModel(dock_block, "sdf")
    view.setStyle({"model": 1}, {"stick": {"color": "#ff4b4b", "radius": 0.22}})

    view.zoomTo()
    html = view._make_html()

    legend = """
    <div style="display:flex; gap:20px; padding:8px 4px; font-family:sans-serif; font-size:14px; color:#111;">
      <span><b style="color:#00a88f;">■ Cyan:</b> Reference (Crystal) Ligand</span>
      <span><b style="color:#ff4b4b;">■ Red:</b> Docked Ligand Pose</span>
    </div>
    """
    components.html(html + legend, height=500)

# --- Streamlit Sidebar & Main UI ---
with st.sidebar:
    st.header("📂 Upload Structures")
    ref_file = st.file_uploader("1. Reference File (Crystal)", type=["mol2", "pdb", "sdf", "pdbqt"])
    docked_file = st.file_uploader("2. Docked File (AutoDock)", type=["mol2", "pdb", "sdf", "pdbqt"])
    st.caption("Tip: You can upload either ligand-only files or full protein-ligand complexes.")

st.title("🧪 DockPose Studio — 3D Ligand RMSD & Pose Analyzer")
st.markdown("Compare your docked ligand pose against a reference crystal structure with **symmetry-corrected RMSD**, **interactive 3D overlay**, and **per-atom deviation diagnostics**.")

if ref_file and docked_file:
    try:
        ref_mol = extract_ligand(ref_file)
        docked_mol = extract_ligand(docked_file)

        if ref_mol.GetNumHeavyAtoms() != docked_mol.GetNumHeavyAtoms():
            st.error(
                f"Atom count mismatch: Reference has **{ref_mol.GetNumHeavyAtoms()}** heavy atoms, "
                f"but Docked has **{docked_mol.GetNumHeavyAtoms()}** heavy atoms."
            )
        else:
            rmsd, docked_mapped, df_atoms = compute_symmetry_rmsd_and_atom_shifts(ref_mol, docked_mol)

            # Top Summary Metrics
            c1, c2, c3, c4 = st.columns(4)
            c1.metric("Overall Heavy-Atom RMSD", f"{rmsd:.3f} Å")
            c2.metric("Heavy Atoms Matched", ref_mol.GetNumHeavyAtoms())
            c3.metric("Max Atom Shift", f"{df_atoms['Shift Distance (Å)'].max():.3f} Å")
            c4.metric("Validation Status", "PASS (≤ 2.0 Å)" if rmsd <= 2.0 else "HIGH (> 2.0 Å)")

            st.divider()

            # Two-Column Layout: 3D Viewer + Per-Atom Table
            left, right = st.columns([1.2, 1])

            with left:
                st.subheader("3D Pose Overlay (Drag to Rotate, Scroll to Zoom)")
                render_3d_viewer(ref_mol, docked_mapped)

            with right:
                st.subheader("Per-Atom Deviation Breakdown")
                st.dataframe(df_atoms.sort_values(by="Shift Distance (Å)", ascending=False), height=430, use_container_width=True)

                csv = df_atoms.to_csv(index=False).encode("utf-8")
                st.download_button(
                    label="📥 Download Atom-Shift Report (CSV)",
                    data=csv,
                    file_name="dockpose_rmsd_report.csv",
                    mime="text/csv",
                    use_container_width=True
                )

    except Exception as e:
        st.error(f"Processing Error: {e}")
else:
    st.info("👈 Upload both your **Reference** and **Docked** files in the left sidebar to launch the 3D analysis.")
st.divider()
st.caption("© 2026 Created by ARIVAZHAGAN . All rights reserved.")
