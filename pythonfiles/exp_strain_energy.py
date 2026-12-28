import pandas as pd
import numpy as np

# =========================
# INPUT
# =========================

filename = "firststrainpercentstress.csv"

gauge_length = 20.0       # mm
cross_section_area = 10.0 # mm^2

# =========================
# READ DATA
# =========================

# Actual file is TAB-separated
df = pd.read_csv(filename, sep=",", header=None)

# Keep first two columns and force numeric
strain_percent = pd.to_numeric(df.iloc[:, 0], errors="coerce")
stress = pd.to_numeric(df.iloc[:, 1], errors="coerce")

# Remove invalid/header rows
valid = strain_percent.notna() & stress.notna()
strain_percent = strain_percent[valid].to_numpy()
stress = stress[valid].to_numpy()

# Convert strain from % to dimensionless
strain = strain_percent / 100.0

# Sort by strain
order = np.argsort(strain)
strain = strain[order]
stress = stress[order]

# Add origin if not already present
if strain[0] > 0:
    strain = np.insert(strain, 0, 0.0)
    stress = np.insert(stress, 0, 0.0)

# =========================
# STRAIN ENERGY DENSITY
# =========================

# Integral of stress with respect to strain
# stress: MPa = N/mm^2
# strain: dimensionless
#
# Therefore energy density: N/mm^2 = mJ/mm^3

energy_density = np.trapezoid(stress, strain)

# =========================
# TOTAL STRAIN ENERGY
# =========================

gauge_volume = gauge_length * cross_section_area

# (N/mm^2) * (mm^3) = N*mm = mJ
total_energy_mJ = energy_density * gauge_volume

# Convert mJ -> J
total_energy_J = total_energy_mJ / 1000.0

# =========================
# RESULTS
# =========================

print(f"Number of data points  = {len(strain)}")
print(f"Maximum strain         = {strain_percent.max():.6f} %")
print(f"Maximum stress         = {stress.max():.6f} MPa")
print()
print(f"Strain energy density  = {energy_density:.8f} N/mm²")
print(f"Gauge volume           = {gauge_volume:.2f} mm³")
print()
print(f"Total strain energy    = {total_energy_mJ:.8f} mJ")
print(f"                       = {total_energy_J:.8f} J")