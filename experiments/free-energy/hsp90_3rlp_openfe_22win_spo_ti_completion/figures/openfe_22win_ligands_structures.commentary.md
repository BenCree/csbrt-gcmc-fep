# 2D Chemical Structures of All Five Plotted HSP90 (3RLP) Ligands

All five ligands evaluated in the thirteen 22-window HSP90 transformations share a conserved resorcinol-quinazoline scaffold.
System: HSP90 N-terminal domain (PDB 3RLP, hsp90_kung benchmark). Cohort: 5 plotted small molecules (< 10 molecules, all shown per Standing Rule 11).
Mark definitions: each structure is an RDKit 2D depiction aligned to the common maximum common substructure of cmpd 17; text labels beneath each molecule report the ligand identifier, heavy-atom count (HA), 22-window replicate mean MBAR relative binding free energy +/- 1 replicate SEM in kcal/mol, and experimental relative binding free energy in kcal/mol.

| Ligand | Heavy atoms (1) | SMILES | Edge participation | 22-win MBAR ddG +/- SEM (kcal/mol) | Experimental ddG (kcal/mol) |
|---|---:|---|---|---:|---:|
| cmpd 10 | 23 | `COc1cc(-c2nc(C)nc3[nH]cc(C(C)=O)c23)c(Cl)cc1Cl` | cmpd 12 -> cmpd 10 (product, n=2) | +1.57 +/- 0.09 | +0.00 |
| cmpd 12 | 21 | `COc1cc(-c2nc(C)nc3[nH]cc(Cl)c23)c(Cl)cc1Cl` | cmpd 12 -> cmpd 10 (reactant, n=2) | +1.57 +/- 0.09 | +0.00 |
| cmpd 13 | 22 | `COc1cc(-c2nc(C)nc3[nH]cc(C#N)c23)c(Cl)cc1Cl` | cmpd 13 -> cmpd 17 (reactant, n=6) | +6.17 +/- 0.37 | −0.59 |
| cmpd 16 | 23 | `COc1cc(-c2nc(C)nc3[nH]c(C)c(C#N)c23)c(Cl)cc1Cl` | cmpd 16 -> cmpd 17 (reactant, n=5) | +0.97 +/- 1.10 | −0.41 |
| cmpd 17 | 24 | `CCc1[nH]c2nc(C)nc(-c3cc(OC)c(Cl)cc3Cl)c2c1C#N` | common product of 16 -> 17 (n=5) and 13 -> 17 (n=6) | +0.97 +/- 1.10 / +6.17 +/- 0.37 | −0.41 / −0.59 |
