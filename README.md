# mmgbsa_H3

## Explicit-solvent PABPC1–RNA MD and trajectory MM/GBSA

Read the [workflow guide](pabpc1_md/README.md) before running. Each MD notebook runs the same 25-case panel as a separately seeded replicate; the matching MM/GBSA notebook analyzes that replica's completed trajectories. The Colab links below use the notebooks on the default branch.

| Replica | Explicit-solvent GROMACS MD | Trajectory MM/GBSA |
|---|---|---|
| 1 | [Open MD 1](https://colab.research.google.com/github/JaredSia/mmgbsa_H3/blob/main/pabpc1_md/notebooks/PABPC1_MD_replica_1.ipynb) | [Open MM/GBSA 1](https://colab.research.google.com/github/JaredSia/mmgbsa_H3/blob/main/pabpc1_md/notebooks/PABPC1_MMGBSA_replica_1.ipynb) |
| 2 | [Open MD 2](https://colab.research.google.com/github/JaredSia/mmgbsa_H3/blob/main/pabpc1_md/notebooks/PABPC1_MD_replica_2.ipynb) | [Open MM/GBSA 2](https://colab.research.google.com/github/JaredSia/mmgbsa_H3/blob/main/pabpc1_md/notebooks/PABPC1_MMGBSA_replica_2.ipynb) |
| 3 | [Open MD 3](https://colab.research.google.com/github/JaredSia/mmgbsa_H3/blob/main/pabpc1_md/notebooks/PABPC1_MD_replica_3.ipynb) | [Open MM/GBSA 3](https://colab.research.google.com/github/JaredSia/mmgbsa_H3/blob/main/pabpc1_md/notebooks/PABPC1_MMGBSA_replica_3.ipynb) |

These are research notebooks requiring further validation on the actual user-supplied complexes and Colab GPU. The guide documents the assay approximations, force fields, practical runtime limits and test evidence.
