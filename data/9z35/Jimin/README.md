|---------------------------|------------------------------------------------------------------------------------------------------------------------------|
|  PDB file                 | description                                                                                                                  |
|---------------------------|------------------------------------------------------------------------------------------------------------------------------|
| `9z35_ConfA_refmac2.pdb`  | single conformation (A, 35%) refined using 20 refmac cycles                                                        |
| `9z35_ConfA_refmac3C.pdb` | single conformation (A, 35%) refined using 20 refmac cycles **with CaMn<sub>4</sub>O<sub>5</sub>+[Ores] omitted** |
| `9z35_ConfA_refmac3C_all_LINKs.pdb` | refmac3C model **with full set of LINK records (including for omitted atoms)** |
| `9z35_ConfA_refmac4C.pdb` | refmac3C model **with CaMn<sub>4</sub>O<sub>5</sub> reconstructed at highest ED peaks in omit density** |
| `9z35_New1C_4F.pdb`       | refmac3C + OECA2 + OECB2 + some additional modification far away from OECs |
| `9z35_OECA2.pdb`          | OEX A 602+[res] site (A, 35%) manually fitted from omit density (no refinement)                                                |
| `9z35_OECB2.pdb`          | OEX a 602+[res] site (A, 35%) manually fitted from omit density (no refinement)                                                |
|---------------------------|------------------------------------------------------------------------------------------------------------------------------|

[Ores]: oxygens in A189, A333, A342, A344, C354 & NE in A332 + waters A712, A738, A814, A817, A856

## OEC LINK target distances (Å)

In `9z35_ConfA_refmac3C_all_LINKs.pdb`, chain A (`OEX A 602`) and chain a (`OEX a 602`) carry the same target for each pair. `9z35_OECA2.pdb` is `OEI A 602`; `9z35_OECB2.pdb` is `OEO a 602`.

| Atom pair | all_LINKs | OECA2 | OECB2 |
|---|---:|---:|---:|
| OD1 ASP 170 — MN4 | 1.74 | 1.718 | 1.755 |
| OD2 ASP 170 — CA1 | 2.420 | 2.403 | 2.391 |
| OE1 GLU 189 — CA1 | 2.42 | 2.829 | 2.951 |
| OE2 GLU 189 — MN1 | 1.740 | 1.824 | 1.677 |
| NE2 HIS 332 — MN1 | 1.78 | 2.151 | 2.102 |
| OE1 GLU 333 — MN3 | 1.741 | 2.027 | 2.097 |
| OE2 GLU 333 — MN4 | 1.742 | 2.027 | 1.995 |
| OD1 ASP 342 — MN2 | 1.741 | 1.876 | 1.960 |
| OD2 ASP 342 — MN1 | 1.742 | 1.925 | 1.883 |
| O ALA 344 — CA1 | 2.42 | 2.378 | 2.261 |
| OXT ALA 344 — MN2 | 1.740 | 1.793 | 1.804 |
| O HOH A712 / a702 — MN4 | 1.74 | 1.896 | 2.109 |
| O HOH A814 / a765 — MN4 | 1.74 | 1.978 | 2.145 |
| O HOH A856 / a816 — CA1 | 2.420 | 2.429 | 2.529 |
| O HOH A738 / a729 — CA1 | 2.420 | 2.372 | 2.331 |
| OE1 GLU C/c 354 — MN2 | 1.74 | 2.109 | 2.104 |
| OE2 GLU C/c 354 — MN3 | 1.740 | 1.689 | 1.854 |