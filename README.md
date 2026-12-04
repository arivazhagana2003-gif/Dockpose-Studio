# 🧪 DockPose Studio

**Symmetry-Corrected Heavy-Atom RMSD, Interactive 3D Structural Overlay, and Per-Atom Spatial Deviation Analysis**

[![Streamlit App](https://streamlit.io)](https://streamlit.app)
![Python](https://shields.io)
![RDKit](https://shields.io)
![py3Dmol](https://shields.io)
![License](https://shields.io)
[![DOI](https://zenodo.org/badge/github/1481642262.svg)](https://doi.org/10.5281/zenodo.24824392)


**DockPose Studio** is an open-access, browser-based cheminformatics and structural bioinformatics web application engineered to streamline molecular docking validation. It eliminates manual atom-renaming, hydrogen-count mismatches, and multi-tool file conversions when evaluating how accurately a docked ligand reproduces its native co-crystallized binding mode.

🌐 **Launch Live Web App:** [https://streamlit.app](https://streamlit.app)(https://dockpose-studio-a2003cs8.streamlit.app/)

---

## 🖥️ Interface Preview

> <img width="1920" height="748" alt="d1" src="https://github.com/user-attachments/assets/ec018081-3851-41b1-8b41-fb6468ea69a8" />


---

## ✨ Key Capabilities

* **Zero-Friction Multi-Format Parsing:** Supports `.mol2`, `.pdb`, `.sdf`, and `.pdbqt` formats. Upload either isolated ligand files or full protein–ligand complexes—the backend automatically isolates the primary small-molecule ligand and removes all hydrogens for standardized heavy-atom comparison.
* **Symmetry-Corrected Heavy-Atom RMSD:** Uses molecular graph isomorphism (`RDKit`) to map chemically equivalent atoms across symmetric functional groups (such as flipped phenyl or terminal rings), preventing false-positive RMSD inflation.
* **Interactive 3D Pose Overlay:** Inspect co-crystallized (**cyan**) vs. predicted (**red**) ligand conformations directly inside the browser using `py3Dmol` with full mouse-controlled rotation, zoom, and pan—no desktop plugins required.
* **Per-Atom Spatial Deviation Diagnostics:** Computes exact Euclidean shift distances (in Ångströms) for every heavy atom—pinpointing whether core scaffolds remain anchored while terminal groups rotate—and exports a downloadable **CSV validation report**.
* **Automated Crystallographic Threshold Check:** Evaluates docking pose recovery against the standard structural biology benchmark (**RMSD ≤ 2.0 Å**).

---

## 📐 Methodology & Validation Workflow

1. **Fragment Isolation & Sanitization:** Disconnected molecular components are separated via `Chem.GetMolFrags()`. When a full receptor–ligand complex is uploaded, water molecules (`HOH`), ions, and macromolecular protein chains are filtered out to isolate the small-molecule ligand (`10–100` heavy atoms).
2. **Template Bond-Order Assignment:** `AllChem.AssignBondOrdersFromTemplate()` standardizes bond orders and atomic indexing between the crystal reference and docked pose.
3. **Symmetry-Aware RMSD Calculation:** Heavy-atom root-mean-square deviation is calculated in place (without translational/rotational fitting of the ligand itself) across all valid substructure automorphisms:

\[\text{RMSD} = \sqrt{\frac{1}{N} \sum_{i=1}^{N} \left\Vert \mathbf{r}_{i,\text{docked}} - \mathbf{r}_{i,\text{ref}} \right\Vert^2}\]

where \(N\) is the total number of matched heavy atoms and \(\mathbf{r}_i\) denotes the 3D Cartesian coordinates of atom \(i\).

---

## ⚠️ Usage Notes & Scope

* **Shared Receptor Coordinate Frame:** Both the reference and docked structures must occupy the same 3D receptor coordinate system. If the target receptor was translated or rotated prior to docking, superimpose the protein backbones before uploading.
* **Heavy-Atom Count Parity:** Both structures must represent the exact same chemical ligand (identical heavy-atom count).
* **Ligand Size Filter:** Automatic complex extraction targets drug-like small molecules between **10 and 100 heavy atoms**.

---

## 🚀 Quick Start (Local Installation)

1. **Clone the repository:**
   ```bash
   git clone https://github.com
   cd Dockpose-Studio
   ```

2. **Install required dependencies:**
   ```bash
   pip install -r requirements.txt
   ```

3. **Run the Streamlit application:**
   ```bash
   streamlit run app.py
   ```
   The application will open automatically in your default web browser at `http://localhost:8501`.

---

## 📂 Repository Structure

```text
Dockpose-Studio/
├── app.py              # Main Streamlit UI, RDKit RMSD engine, per-atom diagnostics & py3Dmol viewer
├── requirements.txt    # Python package dependencies (streamlit, rdkit, pandas, numpy, py3Dmol)
└── README.md           # Project documentation, methodology & citation guide
```

---

## 📖 How to Cite

If you use **DockPose Studio** in your research, thesis, or publications, please cite it as:

> Arivazhagan, A. (2026). *DockPose Studio: An Interactive Web Application for Symmetry-Corrected Heavy-Atom RMSD and 3D Docking Pose Validation* (v1.0.0). Hespere Bio Inc. / Zenodo. https://doi.org | Live App: https://streamlit.app

---


## 👨‍💻 Author & Affiliation

**Arivazhagan A**  
Co-Founder, **Hespere Bio** 
Design Engineer, **TANCAM**
M.Tech Food Bio-Technology | Computational Biology & Cheminformatics Researcher  

* 🌐 **Live Web Tool:** [https://streamlit.app](https://streamlit.app)
* 💻 **GitHub Portfolio:** [https://github.com](https://github.com)

---

© 2026 Arivazhagan A | Hespere Bio Inc. All rights reserved.
