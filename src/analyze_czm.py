#!/usr/bin/env python3
"""
Reproducible quantitative verification of Abaqus Cohesive Zone Modelling (CZM)
parametric sweeps on ISO-3400 Type-1A hyperelastic dog-bone specimens.

Generates:
  - imagefiles/czm_summary_panel.png (3-panel summary: K-scaling, Mesh Sensitivity, Pre-Crack vs Exp)
  - results_summary.json
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
CSV_DIR = ROOT / "csvfiles"
IMG_DIR = ROOT / "imagefiles"

matplotlib.rcParams.update({
    "figure.dpi": 150,
    "savefig.dpi": 300,
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.8,
    "figure.facecolor": "white",
    "axes.facecolor": "#FAFBFD",
    "axes.edgecolor": "#9AA5B1",
    "grid.color": "#DCE3EA",
    "grid.linestyle": "--",
    "grid.linewidth": 0.5,
})


def yeoh_eng_stress(strain: np.ndarray, c10=0.628152, c20=0.0182, c30=-8.55e-5) -> np.ndarray:
    """Incompressible 1D uniaxial Yeoh engineering stress (MPa)."""
    lam = 1.0 + strain
    i1 = lam ** 2 + 2.0 / lam
    dwd1 = c10 + 2.0 * c20 * (i1 - 3.0) + 3.0 * c30 * (i1 - 3.0) ** 2
    return 2.0 * (lam - 1.0 / (lam ** 2)) * dwd1


def main() -> None:
    # 1. K-stiffness error scaling from verified report table + RF-U compilation
    k_vals = np.array([0.969, 4.644, 6.784, 465.0, 775.0, 2000.0, 200000.0])
    norm_err_pct = np.array([7.9797, 1.7580, 1.2099, 0.0174, 0.0101, 0.0032, 0.0070])
    # Fit log-log slope on the asymptotic regime K in [0.969, 2000]
    mask_lin = k_vals <= 2000.0
    slope, intercept = np.polyfit(np.log10(k_vals[mask_lin]), np.log10(norm_err_pct[mask_lin]), 1)
    r2_k = float(np.corrcoef(np.log10(k_vals[mask_lin]), np.log10(norm_err_pct[mask_lin]))[0, 1] ** 2)

    # 2. Mesh Sensitivity Analysis (MSA)
    msa_files = {
        "0.125 mm (Ref)": CSV_DIR / "MSA" / "BaseCase.csv",
        "1.00 mm": CSV_DIR / "MSA" / "Size1.csv",
        "1.25 mm": CSV_DIR / "MSA" / "Size1point25.csv",
        "1.50 mm": CSV_DIR / "MSA" / "Size1point5.csv",
        "2.00 mm": CSV_DIR / "MSA" / "Size2Case.csv",
    }
    msa_curves = {}
    for label, path in msa_files.items():
        df = pd.read_csv(path)
        msa_curves[label] = (df["Engineering Strain"].to_numpy(), df["Engineering Stress"].to_numpy())

    ref_e, ref_s = msa_curves["0.125 mm (Ref)"]
    msa_max_rel_diff = {}
    e_grid = np.linspace(0.05, min(ref_e.max(), 4.5), 200)
    s_ref_grid = np.interp(e_grid, ref_e, ref_s)
    for label, (e, s) in msa_curves.items():
        if label == "0.125 mm (Ref)":
            continue
        s_grid = np.interp(e_grid, e, s)
        rel_err = 100.0 * np.abs(s_grid - s_ref_grid) / (np.abs(s_ref_grid) + 1e-12)
        msa_max_rel_diff[label] = float(np.max(rel_err))

    # 3. Pre-crack (10%) vs Experimental + 1D Yeoh Analytical
    exp_df = pd.read_csv(CSV_DIR / "ExperimentalData" / "RawData_First.csv")
    exp_strain = exp_df.iloc[:, 0].to_numpy() / 100.0
    exp_stress = exp_df.iloc[:, 1].to_numpy()

    crack10_df = pd.read_csv(CSV_DIR / "Crack" / "CRACK_Analysis_10percent.csv")
    c10_strain = crack10_df["EngStrain(19mm)"].to_numpy()
    c10_stress = crack10_df["EngStress"].to_numpy()

    # Analytical Yeoh comparison against 3D intact Abaqus (NoCHBase.csv)
    intact_df = pd.read_csv(CSV_DIR / "NoCHBase.csv")
    intact_e = intact_df["EngineeringStrain_22"].to_numpy()
    intact_s = intact_df["EngineeringStress_22"].to_numpy()
    yeoh_s = yeoh_eng_stress(intact_e)
    rmse_yeoh = float(np.sqrt(np.mean((intact_s - yeoh_s) ** 2)))

    summary = {
        "k_stiffness_scaling": {
            "log_log_slope": float(slope),
            "r_squared": r2_k,
            "k_range_mpa_per_mm": [float(k_vals.min()), float(k_vals.max())],
            "min_norm_error_pct": float(norm_err_pct.min()),
        },
        "mesh_sensitivity_max_pct_diff": msa_max_rel_diff,
        "yeoh_1d_vs_3d_intact_rmse_mpa": rmse_yeoh,
        "experimental_peak_stress_mpa": float(exp_stress.max()),
        "experimental_peak_strain": float(exp_strain[np.argmax(exp_stress)]),
        "crack_10pct_peak_stress_mpa": float(c10_stress.max()),
        "crack_10pct_peak_strain": float(c10_strain[np.argmax(c10_stress)]),
    }
    with open(ROOT / "results_summary.json", "w") as f:
        json.dump(summary, f, indent=2)

    # 3-Panel Summary Figure
    fig, axes = plt.subplots(1, 3, figsize=(13.6, 4.1))

    # Panel A: K-stiffness log-log scaling
    axes[0].loglog(k_vals, norm_err_pct, "o-", color="#1B4965", lw=1.8, ms=5.5, label="Abaqus COH3D8")
    k_fit = np.logspace(np.log10(0.95), np.log10(3000), 100)
    axes[0].loglog(k_fit, 10 ** (intercept + slope * np.log10(k_fit)), "--", color="#B23A48", lw=1.3,
                   label=f"Power-law fit (slope = {slope:.2f}, R² = {r2_k:.4f})")
    axes[0].set_xlabel("Cohesive Stiffness K (MPa/mm)")
    axes[0].set_ylabel("Normalized Structural Error (%)")
    axes[0].set_title("A. Interface Stiffness Convergence (Error ∝ 1/K)")
    axes[0].grid(True, which="both", alpha=0.45)
    axes[0].legend(fontsize=7.8, frameon=True, facecolor="white")

    # Panel B: Mesh Sensitivity
    colors_m = ["#1B4965", "#3D85C6", "#62B6CB", "#E09F3E", "#B23A48"]
    for (label, (e, s)), col in zip(msa_curves.items(), colors_m):
        ls = "-" if "Ref" in label else "--"
        axes[1].plot(e, s, ls=ls, lw=1.6, color=col, label=label)
    axes[1].set_xlabel("Engineering Strain")
    axes[1].set_ylabel("Engineering Stress (MPa)")
    axes[1].set_title(f"B. Mesh Independence (Max Dev < {max(msa_max_rel_diff.values()):.2f}%)")
    axes[1].grid(True, alpha=0.5)
    axes[1].legend(fontsize=7.6, frameon=True, facecolor="white")

    # Panel C: Experimental vs 1D Yeoh vs 10% Pre-Crack CZM (showing onset of tearing at 17.93 MPa, eps=4.86)
    axes[2].plot(exp_strain, exp_stress, color="#102A43", lw=2.0, label=f"Experimental (Peak {exp_stress.max():.2f} MPa)")
    e_plot = np.linspace(0, exp_strain.max(), 200)
    axes[2].plot(e_plot, yeoh_eng_stress(e_plot), ":", color="#3D85C6", lw=1.6, label="1D Analytical Yeoh")
    # Plot pre-onset tearing regime cleanly up to failure initiation (T <= 0.58064, strain <= 4.87)
    pre_mask = c10_strain <= 4.865
    axes[2].plot(c10_strain[pre_mask], c10_stress[pre_mask], color="#B23A48", lw=2.0,
                 label="10% Pre-Crack CZM (Onset 17.93 MPa)")
    axes[2].scatter([4.863], [17.926], color="#B23A48", s=45, zorder=5)
    axes[2].annotate("Tearing onset\n(17.93 MPa, ε=4.86)", xy=(4.863, 17.926), xytext=(2.6, 19.5),
                     arrowprops=dict(arrowstyle="->", color="#B23A48", lw=1.1),
                     fontsize=7.8, color="#B23A48", fontweight="bold")
    axes[2].set_xlim(0, 6.5)
    axes[2].set_ylim(0, 26)
    axes[2].set_xlabel("Engineering Strain")
    axes[2].set_ylabel("Engineering Stress (MPa)")
    axes[2].set_title("C. Uncracked Baseline vs. 10% Pre-Crack Failure")
    axes[2].grid(True, alpha=0.5)
    axes[2].legend(fontsize=7.4, frameon=True, facecolor="white", loc="lower right")

    fig.tight_layout()
    fig.savefig(IMG_DIR / "czm_summary_panel.png", dpi=300)
    plt.close(fig)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
