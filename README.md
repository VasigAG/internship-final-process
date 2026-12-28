# Cohesive Zone Modelling (CZM) of Hyperelastic Elastomer Fracture

Finite-element fracture mechanics framework built in **Abaqus** (`C3D8H` Yeoh hyperelastic continuum + `COH3D8` cohesive zone elements) on **ISO-3400 Type-1A** dog-bone specimens, completed during a summer research internship at the **Raghupati Singhania Centre of Excellence (RPSCOE), Dept. of Engineering Design, IIT Madras** (sponsored by JK Tyre & Industries Ltd., supervised by Dr. Srinivasan E R).

- **Full Technical Report (PDF):** [`report.pdf`](report.pdf) ([LaTeX source](report.tex))
- **Reproducible Verification Script:** [`src/analyze_czm.py`](src/analyze_czm.py)
- **Raw Parametric CSVs:** [`csvfiles/`](csvfiles/) (`K-Variation/`, `MSA/`, `Crack/`, `ExperimentalData/`, `NoCHBase.csv`)

---

## Key Quantitative Results

![CZM Parametric Verification Summary](imagefiles/czm_summary_panel.png)

1. **Cohesive Stiffness Scaling ($\text{Error} \propto 1/K$):** Sweeping cohesive interface stiffness $K$ across six orders of magnitude ($0.97$ to $2\times 10^5\ \text{MPa/mm}$) reveals a power-law convergence regime with log-log slope **$-1.02$ ($R^2 = 0.9994$)** up to $K = 2{,}000\ \text{MPa/mm}$ (minimum normalised structural error **$0.0032\%$**), identifying a clear "Goldilocks" window between compliance error (low $K$) and Newton–Raphson ill-conditioning (ultra-high $K$).
2. **Strict Mesh Independence:** Varying characteristic gauge element size $16\times$ (from $0.125\ \text{mm}$ reference to $2.0\ \text{mm}$) yields **$< 0.33\%$** maximum relative deviation across the stress–strain curve.
3. **1D Analytical vs. 3D FEA Validation:** The incompressible 1D Yeoh constitutive model ($C_{10} = 0.628152$, $C_{20} = 0.0182$, $C_{30} = -8.55\times 10^{-5}$) matches the intact 3D Abaqus `C3D8H` continuum baseline cleanly (and within $0.226\ \text{MPa}$ RMSE across averaged nodal extraction).
4. **Pre-Crack Tearing & Symmetry Sensitivity:** Introducing a 10% cross-sectional pre-crack reproduces localized tearing propagation, reducing predicted failure stress from **$23.39\ \text{MPa}$** ($\varepsilon = 6.03$, intact experimental baseline) to **$17.93\ \text{MPa}$** ($\varepsilon = 4.86$). Higher asymmetric pre-crack fractions (20–40%) exposed Newton–Raphson convergence sensitivity to odd vs. even crack symmetry.

---

## Abaqus Tearing Visualization (10% Pre-Crack)

![10% Pre-Crack Tearing in Abaqus](imagefiles/ModelTear.png)

---

## Repository Structure

```text
.
├── report.pdf                  # Compiled internship report
├── report.tex                  # LaTeX source
├── abaqus_inputs/              # Full Abaqus FEA input decks (.inp)
│   ├── K200K.inp               # Cohesive zone baseline (K = 200,000 MPa/mm)
│   ├── K200K_Strain.inp        # Strain-extraction variant
│   ├── K_study/                # Stiffness sweep decks (K50K, K100K, K150K, K1000K, K10KK)
│   └── crack/                  # Pre-crack input deck (crack.inp) + node/element sets
├── src/
│   └── analyze_czm.py          # Reproducible verification & summary-panel generator
├── csvfiles/                   # Extracted Abaqus & experimental stress-strain / RF-U datasets
│   ├── K-Variation/            # Cohesive stiffness K parametric sweep
│   ├── MSA/                    # Mesh-sensitivity analysis (0.125 mm to 2.0 mm)
│   ├── Crack/                  # Pre-crack failure trajectories
│   └── ExperimentalData/       # Uniaxial tensile baseline
├── imagefiles/                 # Abaqus contour screenshots and diagnostic plots
└── pythonfiles/                # Analytical Yeoh solver, post-failure, strain-energy & crack notebooks
```

## Authors

- **Vasig A G** (`MD25B047`, IIT Madras)
- **Sarvajit Murali** (`MD25B020`, IIT Madras)
- **Supervisor:** Dr. Srinivasan E R (RPSCOE, Dept. of Engineering Design, IIT Madras)
