# Parameters

Every choice is a field on the workflow form. CCP4, Coot, and PyMOL read those values, so a new site or a new contour does not require an edit to the programs.

Shared crystallographic meaning is on the [background](concepts.md) page. Each workflow page says which of these choices change that map.

## Names

| Form field | Meaning |
| --- | --- |
| Dark name, or omit-model name | Label used in output file names |
| Light name, or observed-data name | Label used in output file names |
| Structure name | Label for the single-structure map |
| CCP4 directory | Suite prefix. Default `/Applications/ccp4-9` |
| Resolution | Subframe on every workflow. The source is the structure-factor file or explicit cutoffs |
| Low-resolution cutoff (Å) | Shown only for explicit cutoffs. Larger number |
| High-resolution cutoff (Å) | Shown only for explicit cutoffs. Smaller number |
| Set a custom FFT grid resolution for the final map (Å) | Switch on every workflow. Off samples at the high-resolution limit with `fft`. On, a smaller number sums that finer grid directly, with zero amplitude beyond the coefficients |
| Extended map border (Å) | In the Resolution subframe. Padding around the model, in ångströms. Default 5 |
| Phase source | Fo−Fo only. Default is the light validation file |
| Sharpening ΔB (Å²) | 2mFo−DFc only. Default −40 |
| REFMAC refinement | Omit map and reconstruction. The section starts off, which sets zero cycles. On shows cycles, B-factor refinement, refinement type, hydrogen handling, restraints, atoms excluded from restraints, van der Waals pair exclusions, the protein harmonic restraint, and the custom dictionary |
| B-factor refinement | `REFI BREF`. ISOTropic (default), ANISotropic, MIXEd, or OVERall |
| Refinement type | `REFI TYPE`. RESTrained (default) or UNREstrained |
| Hydrogen handling | `MAKE HYDROGEN`. `NO` (default) ignores input hydrogens, `YES` uses only input hydrogens, and `ALL` adds and uses riding hydrogens. `MAKE HOUT NO` still omits hydrogens from output coordinates |
| REFMAC cycles | Shown while REFMAC refinement is on. `0` does not move atoms. The section off forces `0`. The reconstruction has three counts: the initial omit model, each later step, and the finished model |
| Number of atoms to reconstruct | Reconstruction only. How many heavy atoms to insert. Default 1 |
| Density cutoff | Reconstruction only. Voxel density below which the located peak is noise. Reconstruction of that site stops and the atom is not added. When the additional site is also being reconstructed, the run continues with that site. A peak equal to the cutoff is kept. Default 0 |
| Map check interval | Reconstruction only. `0` shows the viewer at the end. A positive integer pauses after that many search iterations |
| Neighborhood size | Reconstruction only, in Density peak search. Odd integer, the side of the local-maximum cube. Default 3 |
| Spline maximum | Reconstruction only, in Density peak search. Off by default. On places the atom at the spline maximum |
| Spline order | Reconstruction only. Integer from 0 through 5. Default 3. Shown only while the spline maximum is on |
| Harmonic restraints, atoms added earlier | Reconstruction only, inside REFMAC refinement. Off by default. Holds each atom added in an earlier iteration. Default sigma 0.1 Å. Used only when the cycle count is greater than zero |
| Harmonic restraints, specified atoms | Omit map and reconstruction, inside REFMAC refinement. Off by default. One atom per line, `chain residue atom`, with an optional sigma and an optional altloc. `*` selects every atom in that residue. A blank sigma uses 0.1 Å on the omit map and 0.03 Å on the reconstruction |
| Protein harmonic restraints | Omit map and reconstruction, inside REFMAC refinement. Off by default. On holds every protein atom, in every chain, at its coordinates in the model. The main site and the additional site stay free. Neighbouring residues are restrained with the rest of the protein. Waters, ligands, and other non-protein residues are left out |
| Protein harmonic sigma (Å) | Default 0.1. Shown only while the protein harmonic switch is on, and used only when the cycle count is greater than zero |
| Distance restraints | Omit map and reconstruction. The lines are shown only while the switch is on. One pair per line. A distance and sigma on the line replace the fields for that pair. The omit-map switch starts on. The reconstruction switch starts off |
| Distance sigma (Å) | Default 0.50. Used when a distance line does not give its own sigma |
| Angle restraints | Omit map and reconstruction. The lines are shown only while the switch is on. One angle per line. An angle and sigma on the line, in degrees, replace the fields for that angle. The omit-map switch starts on. The reconstruction switch starts off |
| Angle sigma (degrees) | Default 25. Used when an angle line does not give its own sigma |
| Dihedral restraints | Omit map and reconstruction. The lines are shown only while the switch is on. One torsion per line, four atoms. An angle and sigma on the line, in degrees, replace the fields for that torsion. The switch starts off |
| Dihedral sigma (degrees) | Default 10. Used when a dihedral line does not give its own sigma |
| Custom dictionary | Omit map and reconstruction, inside REFMAC refinement. Off by default. The file fields are shown only while that switch is on, and only while the REFMAC section is on. Read only when the cycle count is greater than zero, and read before the external restraints |
| Chain, residue | Site residue. The clip is centered on its geometric centre unless a Cartesian map center is set |
| Map center | Omit map and reconstruction, for the main site and the additional site. Geometric centre of the site residue, or a Cartesian point in the model frame |
| Label | File-name tag such as `OEC` or `heme` |
| Additional site | Off until the switch is on. A second clip, prefilled from Monomer B in `data/9z35/9z35_ConfA_OEX_site.txt` |
| Neighbouring residues | Sticks drawn beside the site |
| Clip radius (Å) | Coot sphere. Default 10 |
| Carve radius (Å) | PyMOL skin around displayed atoms. Default 3 |
| PNG sigma levels | Contours drawn in the PyMOL PNG |
| Positive levels only, negative levels only | Difference maps. Blank means the PNG sigma levels |
| Viewer sigma minimum, viewer sigma maximum | Inclusive range of the one isosurface in the browser. The minimum must be lower than the maximum. The result panel can show that range as σ of the clip or as e/Å³ |
| Contour | Sigma, after PyMOL normalises the map, or absolute map units. The browser starts in this choice |
| Surface | Mesh or solid, for the PyMOL PNG. The viewer has its own solid/mesh switch |
| Draw Mn/Ca–O bonds | Skipped when the atom names are absent |
| Draw the default distances | Mn1–O5 and Glu OE2 distances when those atoms exist |
| Figure width, figure height | Pixels, from 200 to 4000 |
| Ray-trace the figure | Falls back to an untraced render if the display cannot ray-trace |
| Recompute the map | Off reuses an extended CCP4 map with the same name |
| Recompute the Coot fragment | Off reuses the `.map` clip |

## Resolution

The structure-factor file is the default resolution source on every form. The two cutoff fields are hidden until explicit cutoffs are chosen. The FFT-grid number is hidden until its switch is on. Extended map border stays visible in the same section.

- Fo−Fo uses the common shell of the two structure-factor MTZs: the poorer low-resolution limit and the poorer high-resolution limit.
- The omit map and the reconstruction use the observed reflection MTZ. An mmCIF is converted with `cif2mtz` first; an MTZ supplied on the form is that file. Resolution is read before `ctruncate`. The reconstruction repeats that shell on every iteration.
- The 2mFo−DFc map uses the structure-factor MTZ as the cutoff. The coefficients that are transformed are `FWT` / `PHWT`, and the log warns if the high-resolution cutoff is finer than the `FWT` file.
- Every workflow can set a custom FFT grid for the final map. The switch starts off, and the grid then matches the high-resolution limit of the coefficients, which `fft` writes. A smaller number is finer than the reflections: `fft` is not run, and the density is summed directly on a site cube at about one third of that spacing. Reciprocal-space points beyond the coefficients contribute zero amplitude. A number coarser than the coefficient limit is rejected. The extended-map name gains `_grid` and that limit, so the finer map is not reused in place of the ordinary one.

Explicit resolution requires the low-resolution cutoff to be larger than the high-resolution cutoff, and both to be positive. The explicit numbers stored on the forms, used only in that mode, are 20.0–2.10 Å (Fo−Fo), 30.0–1.89 Å (omit map and reconstruction), and 30.0–2.09 Å (2mFo−DFc).

## Site

`SITE_CHAIN` is a single character, as stored in the PDB file. `SITE_RESI` is the residue sequence number, which changes between entries that contain the same chemical group.

Every form opens on the conformation-A oxygen-evolving complex in `data/9z35/9z35_ConfA_OEX_site.txt`. The main site is chain `A`, residue `602`, label `OEX`. Neighbouring residues are the rest of the Monomer A list: `A 170 ASP`, `A 189 GLU`, `A 332 HIS`, `A 333 GLU`, `A 342 ASP`, `A 344 ALA`, `C 354 GLU`, and the waters `A 712`, `A 738`, `A 814`, and `A 856`. The worked examples on the other pages use different entries. Replace these fields when the coordinate file is not that conformation.

Neighbouring residues are one per line:

```text
A 170 ASP
```

The third field is a label used in the scene. It must start with a letter and contain only letters, digits, and underscores.

The additional site starts off. Turn it on to calculate a second clip. Its fields are prefilled from Monomer B in the same file: chain `a`, residue `602`, label `OEX`, and the neighbours `a 170 ASP`, `a 189 GLU`, `a 332 HIS`, `a 333 GLU`, `a 342 ASP`, `a 344 ALA`, `c 354 GLU`, and the waters `a 702`, `a 729`, `a 765`, and `a 816`. The viewer can switch between the two clips. Leaving the switch off ignores those fields.

The residue scan lists non-water `HETATM` records and hides common lipids and pigments (`LMT`, `LHG`, `SQD`, `DGD`, `BCR`, `CLA`, `CHL`, `PHO`, `STE`, `LMG`, `PL9`, `FME`, `BCT`). A cluster stored as `ATOM` records will not appear. Set the chain and residue from the file in that case.

## Contours

Difference-map PNG levels are positive numbers. The negative surface is drawn at the same magnitudes unless the negative list is set. The Fo−Fo form uses `3, 4, 5`. The omit-map and reconstruction forms use `3.5`.

The 2mFo−DFc list may contain a negative level, which is drawn red. The form uses `2.0, 3.5` and a solid surface. A classical unsharpened envelope is nearer `1` to `1.5`.

Sigma mode normalises the map so the root-mean-square is 1. Absolute mode uses raw map units. Mesh is `isomesh`. Solid is a transparent `isosurface`.

The viewer sigma minimum and maximum bound a different contour: the single isosurface in the browser. Difference maps default to \(-5\) and \(5\). The sharpened map defaults to \(1\) and \(5\). The starting viewer level is the PNG level closest to zero that lies inside that range. On the result panel, **σ** is the sigma of the loaded clip and **e/Å³** is the absolute density of that clip. Switching converts the level, so the surface stays put. Blue/red and temperature colouring, the unit switch, and the viewer’s own solid/mesh switch are chosen there. They are not form fields.

Colours, from the lowest magnitude to the highest:

| Map | Positive or density | Negative |
| --- | --- | --- |
| Fo−Fo and mFo−DFc | forest, cyan, blue, then density | red, salmon, magenta, then hotpink |
| 2mFo−DFc | marine, blue, deepblue, then density | red, and only if a level is negative |

## Reconstruction search

The neighborhood size must be a positive odd integer. The spline maximum is off by default, and the spline order field is hidden until that switch is on. The order must be from 0 through 5. Leaving the switch off places each atom at the voxel centre. The map-check interval must be zero or positive. The number of atoms must be at least 1.

Harmonic restraints sit inside REFMAC refinement. The section starts off, which hides those switches and forces zero cycles. Each harmonic switch is off by default, and its sigma field is hidden until the switch is on. The restraint is still skipped when the cycle count is 0. On a reconstruction, one switch holds atoms added in earlier iterations, at 0.1 Å unless that field is changed. The omit map and the reconstruction can also list specific atoms. A line is `chain residue atom`, optionally an altloc, and optionally a sigma, as in `A 416 MN1` or `A 416 O5 B 0.05`. `*` in place of the atom name selects every atom in that residue, as in `A 416 *`. Each of those atoms is written as its own restraint. An atom named on its own line keeps that line. A line without a sigma uses 0.1 Å on the omit map and 0.03 Å on the reconstruction. The protein switch holds every protein atom in every chain except the main site and the additional site. Neighbouring residues are restrained with the rest of the protein. Waters, ligands, and metals stored as hetero atoms are left out. A standard amino acid still counts when the file stores it as `HETATM`, which is how selenomethionine is often written. Every altloc of a restrained residue is held, including hydrogens. An insertion code is not part of the free-residue list, so every insertion at a listed residue number stays free.

The density cutoff is the voxel value of the located peak, the same number written in the reconstruction table. A peak below it stops the search. The 1 Å warning and the 3 Å stop are not parameters. Hydrogens, deuterium, and atoms with occupancy 0 or less are never candidates.

The reconstruction form does not show the switches for Mn/Ca–O bonds, ray tracing, map recomputation, or fragment recomputation. Every iteration recomputes the map and the clip, ray-traces the figure, and draws bonds from covalent radii.

## Omit-map restraints

These fields are inside REFMAC refinement, on the omit map and the reconstruction. The section starts off. While it is off the fields are hidden, nothing from the section is submitted, and the app uses zero cycles and `MAKE HYDROGEN NO`. Turn the section on to set cycles, `REFI BREF`, `REFI TYPE`, `MAKE HYDROGEN`, the restraints, the exclusions, the protein harmonic restraint, and a custom dictionary. `REFI BREF` is ISOTropic, ANISotropic, MIXEd, or OVERall, and the default is ISOTropic. `REFI TYPE` is RESTrained or UNREstrained, and the default is RESTrained. The Fo−Fo zero-cycle job is not this section. It stays `REFI TYPE REST`, `BREF ANIS`, and `MAKE HYDROGEN NO`.

Each atom is `chain residue atom`, for example `A 416 MN1`. The two atoms of a distance, and the atoms of an angle or a dihedral, can sit in different residues. A distance row has two atoms, an optional distance in ångströms, and an optional sigma. An angle row has three atoms, an optional angle in degrees, and an optional sigma. A dihedral row has four atoms, an optional angle from −180 to 180 degrees, and an optional sigma.

The torsion is the angle between the plane of the first three atoms and the plane of the last three. A blank distance, angle, or dihedral keeps the value in the starting model. A blank sigma uses the form-wide sigma for that restraint. A number written on the row replaces that default for that restraint. Each group is applied only while its switch is on. The restraints name atoms anywhere in the model and replace the CCP4 monomer library for those atoms.

Van der Waals exclusions and restraint exclusions start off. A van der Waals row names two atoms, each as `chain residue atom`. The two atoms can be in different residues. Each pair is written as `vdwrestraints exclude between atoms`. A restraint-exclusion line is `chain residue atoms`, for example `A 416 *` or `A 189 CA CB CG`. A star means every atom in that residue. Each line is written as `restraint exclude residue <number> <chain> atoms <names>`, which turns off every restraint on those atoms. Both apply to the whole model and are sent only while their switch is on and the REFMAC section is on.

A custom dictionary is passed to REFMAC as `LIBIN` when **Use a custom dictionary** is on, including at zero cycles. REFMAC can still check ligand definitions when it calculates a map without refining coordinates. With the switch off, REFMAC uses only its built-in library. The external restraints are read after the dictionary, so they replace matching distances, angles, and dihedrals in that file.

The protein harmonic switch is off on both forms. Its sigma field is hidden until the switch is on. The default sigma is 0.1 Å, and a blank field keeps that default. A sigma of zero or less is rejected while the switch is on. The lines are `exte harm` restraints, one per protein atom outside the main site and the additional site. Neighbouring residues are included. They are written only when the cycle count is greater than zero. On a reconstruction, an atom that already has a harmonic line from an earlier iteration keeps that line.

The omit-map form opens with the distance and angle switches on. The rows name chain `A` residue `416`, the `6w1v` cluster, with the distance and angle fields blank: Mn1–O5, Mn3–O5, Mn4–O5, and Ca1–O5, and the angles Mn3–O5–Mn4, Mn3–O5–Ca1, Mn4–O5–Ca1, O5–Ca1–O1, O2–Mn3–O5, O3–Mn3–O5, O4–Mn3–O5, and O4–Mn4–O5. A blank value keeps the geometry in the starting model, and a blank sigma uses 0.50 Å or 25°. Those residue numbers do not match the prefilled `OEX` 602 site, so change the rows when the coordinate file is not `6w1v`. The reconstruction form opens with the same switches off and the rows empty.

## Re-runs

Building the MTZ files, running REFMAC, and transforming the map are the slow steps. Clipping and rendering are cheaper.

- Leave map recomputation off to reuse an extended CCP4 file of the same name.
- Leave fragment recomputation off to reuse the Coot clip while you change colours, contours, or the camera.
- PyMOL runs for Fo−Fo, the omit map, and the sharpened map. In a reconstruction it writes a script every iteration and runs that script only when the iteration pauses for a map check.
- Changing $\Delta B$, the resolution shell, the FFT grid, the cycle count, or the restraints changes the map. Turn recomputation on for that run. The 2mFo−DFc file name contains $\Delta B$. A finer FFT grid adds `_grid` and that limit on every workflow, so the finer map is a different file.
- The reconstruction recomputes the map and the fragment on every iteration. Each iteration writes a new `r-iteration-NN` directory, so an earlier iteration is not overwritten.

## What the output directory contains

Every job writes logs beside the maps. The names follow the labels you set.

| Workflow | Extended map | Figure |
| --- | --- | --- |
| Fo−Fo | `{light}_minus_{dark}[_grid{limit}]_extended.ccp4` | `{light}_minus_{dark}_{site}_{chain}{resi}_diffmap.png` |
| mFo−DFc | `{light}_DELFWT_{dark}[_grid{limit}]_extended.ccp4` | `{light}_DELFWT_{dark}_{site}_{chain}{resi}_diffmap.png` |
| Reconstruction | The omit-map name, inside `r-iteration-01` and so on. Two reconstructed sites use `r-site0-iteration-01` and `r-site1-iteration-01` | The omit-map figure name, in the same iteration directory, and only when that iteration pauses |
| 2mFo−DFc | `{id}_2fofc_{btag}[_grid{limit}]_extended.ccp4` | `{id}_2fofc_{btag}_{site}_{chain}{resi}.png` |

`_grid{limit}` is present only when the FFT grid is finer than the coefficients. The limit replaces the decimal point with `p`, as in `_grid1p20`. The omit-map job also writes `{dark}_refined.pdb` and the external-restraint text. A reconstruction iteration writes those same omit-map files, plus `reconstruction.log` and, when a peak was found, `density_sections_stepNN.txt`. When an atom is added it also writes `{dark}_refined_added_{atom}_stepNN.pdb`, the refined coordinates with that atom at the peak, and the next iteration starts from that file. PDB, CCP4, map, and that density-section file in the iteration directory have `_stepNN` before the extension. When the additional site is reconstructed as well, those suffixes are `_site0_stepNN` and `_site1_stepNN`. A positive final cycle count writes that refinement in `r-final`, with names ending in `_final`. The output directory also receives `{dark}_working.pdb` and, at the end, `{dark}_reconstructed_final.pdb`. The last iteration of a site inserts no atom. The same directory then receives `{dark}_reconstruction.csv` and `{dark}_reconstruction.xlsx`. The columns are the step, the time, the final R-factor and R-free, the added atom, its coordinates, its distance to the reference atom, the voxel density, and the note. A step that adds no atom leaves those cells blank. The CSV writes the precision shown in the viewer. The Excel file stores the numbers as numbers and displays that precision. The web application adds `webapp_manifest.json` listing the figure, the extended map, the fragment, and the PyMOL script.
