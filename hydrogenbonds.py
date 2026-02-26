import MDAnalysis as mda
from MDAnalysis.analysis.hydrogenbonds import HydrogenBondAnalysis
import matplotlib.pyplot as plt
import numpy as np

# Load universe
u = mda.Universe("md.tpr", "md_nojump.xtc")

print("Total atoms:", len(u.atoms))
print("Protein atoms:", len(u.select_atoms("protein")))

# Hydrogen bond analysis (intra-protein)
hb = HydrogenBondAnalysis(
    universe=u,
    donors_sel="protein",
    acceptors_sel="protein",
    update_selections=True
)

hb.run()

print("Total H-bonds detected:", len(hb.results.hbonds))

# Extract data
times = hb.times / 1000   # ps → ns
counts = hb.count_by_time()

# Save data
np.savetxt(
    "hbonds_vs_time.dat",
    np.column_stack((times, counts)),
    header="Time(ns)  Hbond_Count"
)

# Plot
plt.figure(figsize=(8,5))
plt.plot(times, counts)
plt.xlabel("Time (ns)")
plt.ylabel("Number of Hydrogen Bonds")
plt.title("HydrogenBonds vs Time")
plt.grid(True)
plt.tight_layout()

# SAVE the figure
plt.savefig("hbonds_vs_time.png", dpi=300)

# SHOW the figure
plt.show()

# Close figure (important)
plt.close()
