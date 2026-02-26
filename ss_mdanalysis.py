import MDAnalysis as mda
from MDAnalysis.analysis import dssp
import matplotlib.pyplot as plt
import numpy as np

u=mda.Universe("md.tpr", "md.xtc")

protein=u.select_atoms("protein")

dsspanalysis = dssp.DSSP(protein).run()

ss = dsspanalysis.results.dssp

helix_count = np.sum(np.isin(ss, ['H', 'G', 'I']), axis=1)

time = np.arange(len(helix_count)) * u.trajectory.dt

plt.plot(time, helix_count)
plt.xlabel("Time (ps)")
plt.ylabel("Number of helical residues")
plt.title("Helical content vs time")
plt.tight_layout()
plt.savefig("helix vs time.png")
plt.show()
