"""Reconstruction workflow: peak placement, atom insertion, and the form."""

import csv
import json
import math
import shutil
import tempfile
import unittest
import zipfile
from pathlib import Path

import gemmi
import numpy as np

from xfel_web.ccp4 import Ccp4Session, reasonable_bond_commands, reasonable_bond_specs
from xfel_web.pipelines import _omit_model_refinement, _viewer_scene
from xfel_web.restraints import (
    expand_harmonic_atoms,
    external_harmonic_keywords,
    protein_harmonic_lines,
    site_and_additional_residues,
)
from xfel_web.forms import FormError, parse_job
from xfel_web.peaks import DensityMap
from xfel_web.reconstruction import (
    _section_directions,
    apply_link_records,
    site_link_distance_keywords,
    update_site_link_distances,
    closest_atom,
    describe_atom,
    insert_atom_record,
    place_record_at,
    read_link_records,
    remove_atom_identity,
    locate_peak,
    missing_atoms,
    coordinate_rmsd,
    omit_refinement_summary,
    read_pdb_atoms,
    read_refmac_refinement,
    read_refmac_rfactors,
    run_reconstruct,
    write_cross_sections,
    format_duration,
    write_reconstruction_table,
    write_reconstruction_inputs,
)


def _link_line(
    name1, res1, name2, res2, distance,
    resname1="OEX", resname2="OEX", chain1="A", chain2="A", sym1="1555", sym2="1555",
):
    line = [" "] * 78
    line[0:6] = list("LINK  ")
    line[12:16] = list(f"{name1:>4}"[:4])
    line[17:20] = list(f"{resname1:>3}"[:3])
    line[21] = chain1
    line[22:26] = list(f"{res1:4d}")
    line[42:46] = list(f"{name2:>4}"[:4])
    line[47:50] = list(f"{resname2:>3}"[:3])
    line[51] = chain2
    line[52:56] = list(f"{res2:4d}")
    line[58:65] = list(f"{sym1:>7}"[:7])
    line[66:73] = list(f"{sym2:>7}"[:7])
    line[73:78] = list(f"{distance:5.2f}"[:5])
    return "".join(line)


def _pdb_line(serial, name, x, y, z, element, resname="OEX", resi=416, alt=" "):
    line = [" "] * 80
    line[0:6] = list("HETATM")
    line[6:11] = list(f"{serial:5d}")
    line[12:16] = list(f"{name:>4}")
    line[16] = alt
    line[17:20] = list(f"{resname:>3}")
    line[21] = "A"
    line[22:26] = list(f"{resi:4d}")
    line[30:38] = list(f"{x:8.3f}")
    line[38:46] = list(f"{y:8.3f}")
    line[46:54] = list(f"{z:8.3f}")
    line[54:60] = list(f"{1.0:6.2f}")
    line[60:66] = list(f"{20.0:6.2f}")
    line[76:78] = list(f"{element:>2}")
    return "".join(line)


def _write_map(path: Path, grid: gemmi.FloatGrid) -> None:
    ccp4 = gemmi.Ccp4Map()
    ccp4.grid = grid
    ccp4.update_ccp4_header(2)
    ccp4.write_ccp4_map(str(path))


def _spike_map(path: Path) -> None:
    _spike_at(path, 8, 8, 8)


def _spike_at(path: Path, i: int, j: int, k: int) -> None:
    grid = gemmi.FloatGrid(16, 16, 16)
    grid.set_unit_cell(gemmi.UnitCell(32, 32, 32, 90, 90, 90))
    grid.spacegroup = gemmi.SpaceGroup("P 1")
    grid.set_value(i, j, k, 5.0)
    _write_map(path, grid)


def _x_ramp_map(path: Path) -> None:
    """Orthogonal map whose value at each node is that node's Cartesian x, in Å."""
    grid = gemmi.FloatGrid(16, 16, 16)
    grid.set_unit_cell(gemmi.UnitCell(32, 32, 32, 90, 90, 90))
    grid.spacegroup = gemmi.SpaceGroup("P 1")
    for i in range(16):
        for j in range(16):
            for k in range(16):
                grid.set_value(i, j, k, 2.0 * i)
    _write_map(path, grid)


def _polymer_line(
    serial,
    name,
    element,
    resname="ALA",
    resi=10,
    chain="B",
    alt=" ",
    icode=" ",
    record="ATOM",
):
    line = [" "] * 80
    line[0:6] = list(f"{record:<6}"[:6])
    line[6:11] = list(f"{serial:5d}")
    line[12:16] = list(f"{name:>4}")
    line[16] = alt
    line[17:20] = list(f"{resname:>3}")
    line[21] = chain
    line[22:26] = list(f"{resi:4d}")
    line[26] = icode
    line[30:38] = list(f"{1.0:8.3f}")
    line[38:46] = list(f"{2.0:8.3f}")
    line[46:54] = list(f"{3.0:8.3f}")
    line[76:78] = list(f"{element:>2}")
    return "".join(line)


class HarmonicTests(unittest.TestCase):
    def test_a_harmonic_line_holds_the_added_atom_with_the_given_sigma(self):
        text = external_harmonic_keywords(
            [{"chain": "A", "resi": 416, "name": "O5", "alt": "B", "icode": ""}],
            0.1,
        )
        self.assertEqual(text, "exte harm chain A residue 416 atom O5 altcode B sigma 0.100")
        self.assertEqual(external_harmonic_keywords([], 0.1), "")
        mixed = external_harmonic_keywords(
            [
                {"chain": "A", "resi": 416, "name": "MN1", "sigma": 0.03},
                {"chain": "A", "resi": 189, "name": "O5"},
            ],
            0.1,
        )
        self.assertEqual(
            mixed,
            "exte harm chain A residue 416 atom MN1 sigma 0.030\n"
            "exte harm chain A residue 189 atom O5 sigma 0.100",
        )

    def test_a_star_selects_every_atom_in_the_residue(self):
        lines = [
            _polymer_line(1, "N", "N", chain="A", resi=416),
            _polymer_line(2, "CA", "C", chain="A", resi=416),
            _polymer_line(3, "CA", "C", chain="A", resi=416),
            _polymer_line(4, "CB", "C", chain="A", resi=416, alt="B"),
            _polymer_line(5, "H", "H", chain="A", resi=416),
            _polymer_line(6, "MN", "MN", resname="OEX", chain="A", resi=416, record="HETATM"),
            _polymer_line(7, "O", "O", resname="HOH", chain="A", resi=416, record="HETATM"),
            _polymer_line(8, "CA", "C", chain="A", resi=416, icode="A"),
            _polymer_line(9, "CA", "C", chain="A", resi=189),
            _polymer_line(10, "O", "O", resname="HOH", chain="B", resi=416, record="HETATM"),
            "END",
        ]
        with tempfile.TemporaryDirectory() as tmp:
            pdb = Path(tmp) / "model.pdb"
            pdb.write_text("\n".join(lines) + "\n", encoding="utf-8")
            selected = expand_harmonic_atoms(
                pdb,
                [{"chain": "A", "resi": 416, "name": "*", "alt": "", "icode": "", "sigma": 0.04}],
            )
            only_b = expand_harmonic_atoms(
                pdb,
                [{"chain": "A", "resi": 416, "name": "*", "alt": "B", "icode": ""}],
            )
            mixed = expand_harmonic_atoms(
                pdb,
                [
                    {"chain": "A", "resi": 416, "name": "*", "alt": "", "icode": ""},
                    {"chain": "A", "resi": 416, "name": "CA", "alt": "", "icode": "", "sigma": 0.01},
                ],
            )
            kept = expand_harmonic_atoms(
                pdb,
                [
                    {"chain": "A", "resi": 416, "name": "O5", "alt": "", "icode": ""},
                    {"chain": "A", "resi": 416, "name": "*", "alt": "", "icode": ""},
                ],
            )
            plain = [{"chain": "A", "resi": 416, "name": "MN1", "alt": "", "icode": ""}]
            self.assertEqual(expand_harmonic_atoms(pdb, plain), plain)
            with self.assertRaises(ValueError) as missing:
                expand_harmonic_atoms(
                    pdb, [{"chain": "A", "resi": 999, "name": "*", "alt": "", "icode": ""}]
                )
            with self.assertRaises(ValueError) as missing_alt:
                expand_harmonic_atoms(
                    pdb, [{"chain": "A", "resi": 416, "name": "*", "alt": "Q", "icode": ""}]
                )
        self.assertEqual(
            [(atom["name"], atom["alt"], atom["icode"]) for atom in selected],
            [
                ("N", "", ""),
                ("CA", "", ""),
                ("CB", "B", ""),
                ("H", "", ""),
                ("MN", "", ""),
                ("O", "", ""),
                ("CA", "", "A"),
            ],
        )
        self.assertTrue(all(atom["sigma"] == 0.04 for atom in selected))
        self.assertTrue(all(atom["chain"] == "A" and atom["resi"] == 416 for atom in selected))
        text = external_harmonic_keywords(selected, 0.1)
        self.assertIn("exte harm chain A residue 416 atom N sigma 0.040", text)
        self.assertIn("exte harm chain A residue 416 atom CB altcode B sigma 0.040", text)
        self.assertIn("exte harm chain A residue 416 atom MN sigma 0.040", text)
        self.assertIn("exte harm chain A residue 416 atom O sigma 0.040", text)
        self.assertIn("exte harm chain A residue 416 insertion A atom CA sigma 0.040", text)
        self.assertNotIn("residue 189", text)
        self.assertEqual(text.count("atom CA"), 2)
        self.assertEqual([(atom["name"], atom["alt"]) for atom in only_b], [("CB", "B")])
        by_key = {(atom["name"], atom["alt"], atom["icode"]): atom for atom in mixed}
        self.assertEqual(by_key[("CA", "", "")]["sigma"], 0.01)
        self.assertNotIn("sigma", by_key[("N", "", "")])
        self.assertEqual(sum(1 for atom in mixed if atom["name"] == "CA" and atom["icode"] == ""), 1)
        self.assertEqual(kept[0]["name"], "O5")
        self.assertIn("MN", [atom["name"] for atom in kept])
        self.assertNotIn("O5", [atom["name"] for atom in kept[1:]])
        self.assertIn("residue 999", str(missing.exception))
        self.assertIn("altloc Q", str(missing_alt.exception))

    def test_protein_atoms_outside_the_site_are_restrained_in_every_chain(self):
        cfg = {
            "site_chain": "A",
            "site_resi": 416,
            "site_copies": [("A", 416), ("D", 416)],
            "extra_residues": [{"chain": "A", "resi": 189, "label": "GLU189"}],
            "harmonic_protein_sigma": 0.2,
        }
        self.assertEqual(site_and_additional_residues(cfg), [("A", 416), ("D", 416)])
        lines = [
            _polymer_line(1, "N", "N", chain="B", resi=10),
            _polymer_line(2, "CA", "C", chain="B", resi=10),
            _polymer_line(3, "CA", "C", chain="B", resi=10),
            _polymer_line(4, "H", "H", chain="B", resi=10),
            _polymer_line(5, "CA", "C", chain="B", resi=11, alt="B"),
            _polymer_line(6, "CA", "C", resname="ALA", chain="A", resi=416),
            _polymer_line(7, "CA", "C", resname="GLU", chain="A", resi=189),
            _polymer_line(8, "CA", "C", resname="GLU", chain="A", resi=189, icode="A"),
            _polymer_line(9, "CA", "C", chain="D", resi=416),
            _polymer_line(10, "O", "O", resname="HOH", chain="A", resi=1, record="HETATM"),
            _polymer_line(11, "MN", "MN", resname="OEX", chain="A", resi=416, record="HETATM"),
            _polymer_line(12, "SE", "SE", resname="MSE", chain="C", resi=20, record="HETATM"),
            _polymer_line(13, "N9", "N", resname="DG", chain="C", resi=1),
            _polymer_line(14, "P", "P", resname="SEP", chain="C", resi=30),
            _polymer_line(15, "P", "P", resname="SEP", chain="C", resi=31, record="HETATM"),
            "END",
        ]
        with tempfile.TemporaryDirectory() as tmp:
            pdb = Path(tmp) / "model.pdb"
            pdb.write_text("\n".join(lines) + "\n", encoding="utf-8")
            text = protein_harmonic_lines(pdb, cfg)
            held = protein_harmonic_lines(
                pdb,
                cfg,
                skip=[{"chain": "B", "resi": 10, "name": "CA", "alt": "", "icode": ""}],
            )
        self.assertIn("exte harm chain B residue 10 atom N sigma 0.200", text)
        self.assertIn("exte harm chain B residue 10 atom CA sigma 0.200", text)
        self.assertEqual(text.count("chain B residue 10 atom CA"), 1)
        self.assertIn("exte harm chain B residue 10 atom H sigma 0.200", text)
        self.assertIn("exte harm chain B residue 11 atom CA altcode B sigma 0.200", text)
        self.assertIn("exte harm chain C residue 20 atom SE sigma 0.200", text)
        self.assertIn("exte harm chain C residue 30 atom P sigma 0.200", text)
        self.assertNotIn("residue 416", text)
        self.assertIn("exte harm chain A residue 189 atom CA sigma 0.200", text)
        self.assertIn("exte harm chain A residue 189 insertion A atom CA sigma 0.200", text)
        self.assertNotIn("HOH", text)
        self.assertNotIn("OEX", text)
        self.assertNotIn("residue 1 atom", text)
        self.assertNotIn("residue 31", text)
        self.assertNotIn("chain B residue 10 atom CA", held)
        self.assertIn("chain B residue 10 atom N", held)

    def test_the_additional_site_is_left_free(self):
        cfg = {
            "site_copies": [("A", 10)],
            "extra_residues": [],
            "additional_site": {
                "chain": "B",
                "resi": 20,
                "extra_residues": [{"chain": "B", "resi": 21, "label": "B21"}],
            },
        }
        self.assertEqual(site_and_additional_residues(cfg), [("A", 10), ("B", 20)])

    def test_an_empty_protein_selection_adds_no_line(self):
        cfg = {"site_copies": [("A", 10)], "extra_residues": [], "harmonic_protein_sigma": 0.1}
        with tempfile.TemporaryDirectory() as tmp:
            pdb = Path(tmp) / "model.pdb"
            pdb.write_text(_polymer_line(1, "CA", "C", chain="A", resi=10) + "\nEND\n", encoding="utf-8")
            self.assertEqual(protein_harmonic_lines(pdb, cfg), "")


class BondTests(unittest.TestCase):
    def test_nearby_heavy_atoms_are_bonded_and_distant_or_hydrogen_atoms_are_not(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "site.pdb"
            path.write_text(
                "\n".join(
                    [
                        _pdb_line(1, "MN1", 0, 0, 0, "MN"),
                        _pdb_line(2, "O5", 1.9, 0, 0, "O"),
                        _pdb_line(3, "MN4", 2.8, 0, 0, "MN"),
                        _pdb_line(4, "H1", 1.0, 0, 0, "H"),
                        _pdb_line(5, "O1", 0, 1.8, 0, "O", alt="A"),
                        _pdb_line(6, "O1", 0, 1.8, 0, "O", alt="B"),
                        "END",
                    ]
                )
                + "\n"
            )
            commands = reasonable_bond_commands(path, "A", 416, [])
            specs = reasonable_bond_specs(path, "A", 416, [])
        self.assertIn("bond site and name MN1, site and name O5", commands)
        self.assertFalse(any("MN4" in command and "MN1" in command for command in commands))
        self.assertFalse(any("name H1" in command for command in commands))
        self.assertNotIn("bond site and alt A and name O1, site and alt B and name O1", commands)
        self.assertIn({"a": {"chain": "A", "resi": 416, "atom": "MN1"}, "b": {"chain": "A", "resi": 416, "atom": "O5"}}, specs)
        self.assertFalse(any(spec["a"]["atom"] == "MN1" and spec["b"]["atom"] == "MN4" for spec in specs))

    def test_the_reference_scene_bonds_the_reference_coordinates(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "reference.pdb"
            path.write_text(
                "\n".join([_pdb_line(1, "MN1", 0, 0, 0, "MN"), _pdb_line(2, "O5", 1.9, 0, 0, "O"), "END"]) + "\n"
            )
            cfg = {
                "positive_levels": [3.5],
                "negative_levels": None,
                "viewer_sigma_min": -5,
                "viewer_sigma_max": 5,
                "contour_mode": "sigma",
                "surface": "mesh",
                "site_chain": "A",
                "site_resi": 416,
                "extra_residues": [],
                "geometry_bonds": True,
                "viewer_light_label": "Reference site",
            }
            scene = _viewer_scene(
                model_pdb=path,
                fragment=path,
                cfg=cfg,
                positive_colors=["blue"],
                negative_colors=["red"],
                light_pdb=path,
            )
            self.assertEqual(scene["light_label"], "Reference site")
            self.assertEqual(len(scene["light_bonds"]), 1)
            plain = dict(cfg)
            plain["geometry_bonds"] = False
            other = _viewer_scene(
                model_pdb=path,
                fragment=path,
                cfg=plain,
                positive_colors=["blue"],
                negative_colors=["red"],
                light_pdb=path,
            )
            self.assertNotIn("light_bonds", other)


class AtomTests(unittest.TestCase):
    def test_missing_atoms_skip_hydrogens_and_atoms_already_present(self):
        reference = read_pdb_atoms_from(
            [
                _pdb_line(1, "MN1", 0, 0, 0, "MN"),
                _pdb_line(2, "O5", 1, 0, 0, "O"),
                _pdb_line(3, "H1", 1.2, 0, 0, "H"),
            ]
        )
        omit = read_pdb_atoms_from([_pdb_line(1, "MN1", 0, 0, 0, "MN")])
        missing = missing_atoms(reference, omit, set())
        self.assertEqual([atom.name for atom in missing], ["O5"])
        eligible = missing_atoms(reference, omit, set(), include_present=True)
        self.assertEqual([atom.name for atom in eligible], ["MN1", "O5"])
        atom, distance = closest_atom(missing, (1.2, 0, 0))
        self.assertEqual(atom.name, "O5")
        self.assertAlmostEqual(distance, 0.2, places=3)
        self.assertIn("O5 OEX chain A residue 416", describe_atom(atom))

    def test_inserted_record_keeps_its_coordinates_and_gets_a_new_serial(self):
        original = _pdb_line(1, "MN1", 0, 0, 0, "MN") + "\nEND\n"
        added = insert_atom_record(original, _pdb_line(7, "O5", 1.5, 2.5, 3.5, "O"))
        lines = [line for line in added.splitlines() if line.startswith("HETATM")]
        self.assertEqual(len(lines), 2)
        self.assertEqual(lines[1][6:11], "    2")
        self.assertEqual(lines[1][12:16], "  O5")
        self.assertIn("   1.500", lines[1])
        self.assertTrue(added.strip().endswith("END"))

    def test_removing_an_identity_drops_every_altloc_and_keeps_other_atoms(self):
        text = "\n".join(
            [
                _pdb_line(1, "MN1", 0, 0, 0, "MN"),
                _pdb_line(2, "O1", 1, 0, 0, "O", alt="A"),
                _pdb_line(3, "O1", 2, 0, 0, "O", alt="B"),
                _pdb_line(4, "O5", 3, 0, 0, "O"),
                "END",
            ]
        )
        kept = read_pdb_atoms_from(remove_atom_identity(text, ("A", 416, " ", "O1")).splitlines())
        self.assertEqual([atom.name for atom in kept], ["MN1", "O5"])

    def test_a_placed_record_uses_the_peak_coordinates(self):
        source = _pdb_line(7, "O5", 1.5, 2.5, 3.5, "O")
        placed = place_record_at(source, (8.25, -0.5, 12))
        self.assertEqual(placed[12:30], source[12:30])
        self.assertEqual(placed[30:54], "   8.250  -0.500  12.000")
        self.assertEqual(placed[54:].rstrip(), source[54:].rstrip())


def read_pdb_atoms_from(lines: list[str]):
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "model.pdb"
        path.write_text("\n".join(lines) + "\nEND\n")
        return read_pdb_atoms(path)


class PeakTests(unittest.TestCase):
    def test_spike_is_the_selected_voxel_and_the_section_passes_through_it(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "spike.ccp4"
            _spike_map(path)
            peak = locate_peak(path, 3, False, 3)
            self.assertIsNotNone(peak)
            self.assertAlmostEqual(peak["density"], 5.0, places=4)
            sections = Path(tmp) / "density_sections.txt"
            write_cross_sections(peak["map"], peak["xyz"], sections, header=["# test"])
            text = sections.read_text()
            self.assertIn("density_xy_p", text)
            self.assertIn("density_xyz_ppp", text)
            rows = [line.split() for line in text.splitlines() if line[:1].isdigit() or line.startswith(" ")]
            center = [row for row in rows if abs(float(row[0])) < 1e-6][0]
            self.assertEqual(len(center), 14)
            for value in center[1:]:
                self.assertAlmostEqual(float(value), 5.0, places=4)
            voxel = np.asarray(peak["map"].to_cart(np.asarray(peak["index"], dtype=float)), dtype=float).reshape(3)
            np.testing.assert_allclose(peak["voxel_xyz"], voxel, atol=1e-5)
            np.testing.assert_allclose(peak["xyz"], peak["voxel_xyz"], atol=1e-5)
            refined = locate_peak(path, 3, True, 3)
            self.assertAlmostEqual(refined["density"], 5.0, places=4)
            refined_voxel = np.asarray(
                refined["map"].to_cart(np.asarray(refined["index"], dtype=float)),
                dtype=float,
            ).reshape(3)
            np.testing.assert_allclose(refined["voxel_xyz"], refined_voxel, atol=1e-5)
            self.assertTrue(np.all(np.isfinite(refined["xyz"])))

    def test_diagonal_offsets_are_distances_in_angstroms(self):
        directions = _section_directions()
        self.assertEqual(
            [name for name, _vector in directions],
            [
                "density_x",
                "density_y",
                "density_z",
                "density_xy_p",
                "density_xy_m",
                "density_xz_p",
                "density_xz_m",
                "density_yz_p",
                "density_yz_m",
                "density_xyz_ppp",
                "density_xyz_ppm",
                "density_xyz_pmp",
                "density_xyz_pmm",
            ],
        )
        for _name, vector in directions:
            self.assertAlmostEqual(float(np.linalg.norm(vector)), 1.0, places=8)

        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "ramp.ccp4"
            _x_ramp_map(path)
            density_map = DensityMap(path)
            origin = density_map.to_cart((8, 8, 8))
            sections = Path(tmp) / "density_sections.txt"
            write_cross_sections(density_map, origin, sections, header=["# ramp"])
            rows = [
                line.split()
                for line in sections.read_text().splitlines()
                if line[:1].isdigit() or line.startswith(" ") or line.startswith("-")
            ]
            row = [item for item in rows if abs(float(item[0]) - 1.0) < 1e-6][0]
            by_name = {name: float(row[index + 1]) for index, (name, _vector) in enumerate(directions)}
            self.assertAlmostEqual(by_name["density_x"], 17.0, places=5)
            self.assertAlmostEqual(by_name["density_y"], 16.0, places=5)
            self.assertAlmostEqual(by_name["density_xy_p"], 16.0 + 1.0 / math.sqrt(2.0), places=5)
            self.assertAlmostEqual(by_name["density_xy_m"], 16.0 + 1.0 / math.sqrt(2.0), places=5)
            self.assertAlmostEqual(by_name["density_yz_p"], 16.0, places=5)
            self.assertAlmostEqual(by_name["density_xyz_ppp"], 16.0 + 1.0 / math.sqrt(3.0), places=5)
            self.assertAlmostEqual(by_name["density_xyz_pmm"], 16.0 + 1.0 / math.sqrt(3.0), places=5)


class LinkRecordTests(unittest.TestCase):
    def test_supplied_records_replace_link_lines_and_leave_linkr_in_place(self):
        kept = "LINK         OE2 GLU A 189                 MN1 OEY A 416     1555   1555  2.15"
        dropped = "LINK         O5  OEY A 416                 MN1 OEY A 416     1555   1555  1.80"
        atom = _pdb_line(1, "MN1", 0, 0, 0, "MN")
        source = "\n".join(
            [
                "HEADER    TEST",
                "LINKR        not a LINK record",
                atom,
                "LINK         OLD GLU A 189                 MN1 OEY A 416",
                "END",
            ]
        ) + "\n"
        updated = apply_link_records(source, [kept, dropped])
        self.assertIn("LINKR        not a LINK record", updated)
        self.assertNotIn("OLD GLU", updated)
        self.assertLess(updated.index(atom), updated.index(kept))
        self.assertLess(updated.index(dropped), updated.index("END"))
        self.assertEqual(updated.count("HETATM"), 1)
        self.assertEqual(apply_link_records(source, []), source)

    def test_a_file_without_link_records_receives_them_before_the_first_atom(self):
        dropped = "LINK         O5  OEY A 416                 MN1 OEY A 416     1555   1555  1.80"
        atom = _pdb_line(1, "MN1", 0, 0, 0, "MN")
        source = "\n".join(["HEADER    TEST", atom, "END"]) + "\n"
        updated = apply_link_records(source, [dropped])
        self.assertLess(updated.index(dropped), updated.index("HETATM"))
        self.assertEqual(updated.count(dropped), 1)

    def test_replacement_removes_existing_records_and_writes_each_record_once(self):
        kept = "LINK         OE2 GLU A 189                 MN1 OEY A 416     1555   1555  2.15"
        dropped = "LINK         O5  OEY A 416                 MN1 OEY A 416     1555   1555  1.80"
        extra = "LINK         O   HOH A 814                 MN1 OEY A 416     1555   1555  2.10"
        atom = _pdb_line(1, "MN1", 0, 0, 0, "MN")
        source = "\n".join(["HEADER    TEST", atom, kept, kept, extra, "END"]) + "\n"
        updated = apply_link_records(source, [kept, dropped, kept])
        links = [line for line in updated.splitlines() if line.startswith("LINK")]
        self.assertEqual(links, [kept, dropped])
        self.assertNotIn(extra, updated)
        self.assertEqual(updated.count("HETATM"), 1)

    def test_an_indented_link_line_is_read_and_linkr_is_not(self):
        dropped = "LINK         O5  OEY A 416                 MN1 OEY A 416     1555   1555  1.80"
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "links.txt"
            path.write_text(
                "\n".join(["LINKR        skip", f"  {dropped}", "REMARK no"]) + "\n",
                encoding="utf-8",
            )
            self.assertEqual(read_link_records(path), [dropped])


class DurationTests(unittest.TestCase):
    def test_duration_reads_as_seconds_then_minutes(self):
        self.assertEqual(format_duration(0), "0.0 s")
        self.assertEqual(format_duration(12.34), "12.3 s")
        self.assertEqual(format_duration(90), "1 min 30 s")
        self.assertEqual(format_duration(3661), "1 h 1 min 1 s")


class LoopTests(unittest.TestCase):
    def _run(
        self,
        root: Path,
        xyz,
        extra_atoms,
        n_atoms=1,
        n_check=0,
        density_cutoff=0.0,
        pause=None,
        report_step=None,
        report_row=None,
        harmonic=False,
        candidate_atoms="missing",
        omit_lines=(),
        shift_refined=0.0,
        calls=None,
        restore_links=None,
        link_records=None,
        update_link_distances=False,
        link_restraints=None,
        drop_links=False,
        extra_refined_lines=(),
        refmac_ncyc=0,
        initial_refmac_ncyc=None,
        final_refmac_ncyc=None,
        harmonic_positions=None,
        cycle_counts=None,
        additional_reconstruction=None,
        additional_site=False,
        alt_source=None,
    ):
        source = root / "spike.ccp4"
        _spike_map(source)
        omit = root / "omit.pdb"
        reference = root / "reference.pdb"
        keeper = _pdb_line(1, "MN1", 0, 0, 0, "MN")
        omit.write_text("\n".join([keeper, *omit_lines, "END"]) + "\n")
        reference_lines = [keeper, _pdb_line(2, "O5", *xyz, "O"), *extra_atoms, "END"]
        reference.write_text("\n".join(reference_lines) + "\n")
        if calls is None:
            calls = []

        def omit_runner(cfg, emit):
            emit("omit map")
            dest = Path(cfg["output_dir"]) / "fragment.ccp4"
            shutil.copy2(source, dest)
            refined = Path(cfg["output_dir"]) / f"{cfg['dark_id']}_refined.pdb"
            source_text = Path(cfg["files"]["dark_pdb"]).read_text(encoding="utf-8")
            if drop_links:
                source_text = "\n".join(
                    line for line in source_text.splitlines() if line[:6].strip() != "LINK"
                ) + "\n"
            if shift_refined:
                shifted_lines = []
                for line in source_text.splitlines():
                    if line.startswith(("ATOM", "HETATM")) and len(line) >= 54:
                        x = float(line[30:38]) + shift_refined
                        line = f"{line[:30]}{x:8.3f}{line[38:]}"
                    shifted_lines.append(line)
                refined.write_text("\n".join(shifted_lines) + "\n", encoding="utf-8")
            else:
                refined.write_text(source_text, encoding="utf-8")
            if extra_refined_lines:
                existing = refined.read_text(encoding="utf-8")
                refined.write_text(
                    existing.rstrip("\n") + "\n" + "\n".join(extra_refined_lines) + "\n",
                    encoding="utf-8",
                )
            if cycle_counts is not None:
                cycle_counts.append(int(cfg["refmac_ncyc"]))
            log_path = Path(cfg["output_dir"]) / (
                f"{cfg['dark_id']}_vs_{cfg['light_id']}_refmac{int(cfg['refmac_ncyc'])}.log"
            )
            log_path.write_text(
                "$TEXT:Result: $$ Final results $$\n"
                " Initial Final\n"
                " R factor 0.2102 0.1631\n"
                " R free 0.2508 0.2185\n"
                " $$\n",
                encoding="utf-8",
            )
            calls.append(Path(cfg["files"]["dark_pdb"]).read_text())
            if link_restraints is not None:
                link_restraints.append(cfg.get("link_distance_restraints") or "")
            self.last_harmonics.append(cfg.get("harmonic_atoms"))
            self.render_flags.append(bool(cfg.get("render_png")))
            payload = {
                "caption": "omit caption",
                "figure": str(dest),
                "final_map": str(dest),
                "fragment": str(dest),
                "pymol_script": str(dest),
                "output_dir": str(cfg["output_dir"]),
                "files": [],
                "viewer": {"model": str(cfg["files"]["dark_pdb"]), "map": str(dest)},
            }
            if cfg.get("additional_site"):
                alt = Path(cfg["output_dir"]) / "additional.ccp4"
                shutil.copy2(alt_source if alt_source is not None else source, alt)
                payload["additional_fragment"] = str(alt)
            return payload

        logs = []
        self.last_harmonics = []
        self.render_flags = []
        job = {
            "output_dir": root / "out",
            "dark_id": "omit",
            "light_id": "ref",
            "n_atoms": n_atoms,
            "n_check_map": n_check,
            "density_cutoff": density_cutoff,
            "neighborhood_size": 3,
            "spline_seed": False,
            "spline_order": 3,
            "harmonic_added": harmonic,
            "harmonic_sigma": 0.1,
            "candidate_atoms": candidate_atoms,
            "refmac_ncyc": refmac_ncyc,
            "files": {"dark_pdb": omit, "light_pdb": reference, "light_sf": reference},
        }
        if initial_refmac_ncyc is not None:
            job["initial_refmac_ncyc"] = initial_refmac_ncyc
        if final_refmac_ncyc is not None:
            job["final_refmac_ncyc"] = final_refmac_ncyc
        if harmonic_positions is not None:
            job["harmonic_positions"] = True
            job["harmonic_position_sigma"] = harmonic_positions.get("sigma", 0.03)
            job["harmonic_position_atoms"] = harmonic_positions["atoms"]
        if additional_reconstruction is not None or additional_site:
            job["additional_site"] = {
                "chain": "A",
                "resi": 189,
                "label": "GLU",
                "map_center": "residue",
                "map_center_xyz": None,
                "extra_residues": [],
            }
        if additional_reconstruction is not None:
            job["additional_reconstruction"] = additional_reconstruction
        if restore_links is not None:
            job["restore_links"] = restore_links
        if link_records is not None:
            job["link_records"] = link_records
        if update_link_distances:
            job["update_link_distances"] = True
            job["site_chain"] = "A"
            job["site_resi"] = 416
        result = run_reconstruct(
            job,
            logs.append,
            pause=pause,
            omit_runner=omit_runner,
            report_step=report_step,
            report_row=report_row,
        )
        return result, calls, logs

    def test_the_initial_omit_model_uses_its_own_cycle_count(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "spike.ccp4"
            _spike_map(source)
            peak = locate_peak(source, 3, False, 3)
            cycles = []
            self._run(
                root,
                peak["xyz"],
                [],
                refmac_ncyc=2,
                initial_refmac_ncyc=8,
                cycle_counts=cycles,
            )
            self.assertTrue((root / "out" / "inputs" / "sites.json").is_file())
            self.assertTrue((root / "out" / "inputs" / "form_inputs.json").is_file())
        self.assertEqual(cycles, [8, 2])

    def test_the_finished_model_is_refined_after_every_site(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            main_peak, alt_peak, alt = self._two_peaks(root)
            cycles = []
            reported = []
            result, calls, logs = self._run(
                root,
                main_peak["xyz"],
                [_pdb_line(3, "O6", *alt_peak["xyz"], "O")],
                n_atoms=1,
                refmac_ncyc=2,
                final_refmac_ncyc=5,
                cycle_counts=cycles,
                alt_source=alt,
                additional_reconstruction={
                    "n_atoms": 1,
                    "density_cutoff": 0.0,
                    "candidate_atoms": "missing",
                },
                report_step=lambda step, site=None: reported.append((site, step)),
            )
            out = root / "out"
            self.assertEqual(cycles, [2, 2, 2, 2, 5])
            self.assertEqual(reported, [(0, 1), (0, 2), (1, 1), (1, 2), (None, "final")])
            final_omit = (out / "r-final" / "omit_omit_final.pdb").read_text(encoding="utf-8")
            self.assertIn("O5", final_omit)
            self.assertIn("O6", final_omit)
            refined = out / "r-final" / "omit_refined_final.pdb"
            self.assertTrue(refined.is_file())
            self.assertEqual((out / "omit_reconstructed_final.pdb").read_text(), refined.read_text())
            self.assertEqual(result["view_id"], "final-refinement")
            self.assertTrue(result["final_refinement"])
            self.assertNotIn("site", result)
            self.assertEqual(result["steps"][-1]["step_label"], "final")
            self.assertIn("Final refinement", result["steps"][-1]["note"])
            self.assertIn("Residual map", result["steps"][3]["note"])
            joined = "\n".join(logs)
            self.assertLess(joined.index("Site 1"), joined.index("Final refinement of the reconstructed model"))
            with (out / "omit_reconstruction.csv").open(encoding="utf-8", newline="") as handle:
                rows = list(csv.reader(handle))
            self.assertEqual(rows[-1][0], "final")

    def test_specified_harmonic_atoms_are_restrained_from_the_first_step(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "spike.ccp4"
            _spike_map(source)
            peak = locate_peak(source, 3, False, 3)
            self._run(
                root,
                peak["xyz"],
                [],
                harmonic=True,
                harmonic_positions={
                    "sigma": 0.03,
                    "atoms": [
                        {"chain": "A", "resi": 416, "name": "MN1"},
                        {"chain": "A", "resi": 416, "name": "O5", "alt": "", "sigma": 0.05},
                    ],
                },
            )
            first = {atom["name"]: atom for atom in self.last_harmonics[0]}
            self.assertEqual(set(first), {"MN1", "O5"})
            self.assertEqual(first["MN1"]["sigma"], 0.03)
            self.assertEqual(first["O5"]["sigma"], 0.05)
            later = {atom["name"]: atom for atom in self.last_harmonics[1]}
            self.assertEqual(set(later), {"MN1", "O5"})
            self.assertEqual(later["O5"]["sigma"], 0.05)

    def test_the_finished_table_is_written_as_csv_and_excel(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "spike.ccp4"
            _spike_map(source)
            peak = locate_peak(source, 3, False, 3)
            result, _calls, _logs = self._run(root, peak["xyz"], [])
            csv_path = root / "out" / "omit_reconstruction.csv"
            xlsx_path = root / "out" / "omit_reconstruction.xlsx"
            self.assertTrue(csv_path.is_file())
            self.assertTrue(xlsx_path.is_file())
            roles = [item["role"] for item in result["files"]]
            self.assertIn("Reconstruction table (CSV)", roles)
            self.assertIn("Reconstruction table (Excel)", roles)
            with csv_path.open(encoding="utf-8", newline="") as handle:
                rows = list(csv.reader(handle))
            self.assertEqual(
                rows[0],
                [
                    "Step",
                    "Time",
                    "R-factor",
                    "R-free",
                    "Added atom",
                    "Coordinates (Å)",
                    "Distance to reference (Å)",
                    "Voxel density",
                    "Note",
                ],
            )
            self.assertEqual(rows[1][0], "1")
            self.assertRegex(rows[1][1], r" s$")
            self.assertEqual(rows[1][2], "0.1631")
            self.assertEqual(rows[1][3], "0.2185")
            self.assertIn("O5", rows[1][4])
            self.assertEqual(rows[2][4], "")
            self.assertIn("Residual map", rows[2][8])
            with zipfile.ZipFile(xlsx_path) as book:
                sheet = book.read("xl/worksheets/sheet1.xml").decode("utf-8")
                styles = book.read("xl/styles.xml").decode("utf-8")
            self.assertIn("Residual map", sheet)
            self.assertIn("0.1631", sheet)
            self.assertIn('formatCode="0.0000"', styles)

    def test_a_blank_cell_and_markup_stay_intact_in_both_tables(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            csv_path, xlsx_path = write_reconstruction_table(
                root,
                "job",
                [
                    {
                        "step": 1,
                        "r_factor": None,
                        "r_free": None,
                        "atom": "CA <ALA>",
                        "coordinates": None,
                        "distance": None,
                        "density": float("nan"),
                        "note": "a & b",
                    }
                ],
            )
            text = csv_path.read_text(encoding="utf-8")
            self.assertIn("CA <ALA>", text)
            self.assertIn("a & b", text)
            with csv_path.open(encoding="utf-8", newline="") as handle:
                row = list(csv.reader(handle))[1]
            self.assertEqual(row[1], "")
            self.assertEqual(row[2], "")
            self.assertEqual(row[7], "")
            with zipfile.ZipFile(xlsx_path) as book:
                sheet = book.read("xl/worksheets/sheet1.xml").decode("utf-8")
            self.assertIn("CA &lt;ALA&gt;", sheet)
            self.assertIn("a &amp; b", sheet)
            self.assertIn("<v>1</v>", sheet)
            self.assertNotIn("<v></v>", sheet)

    def test_a_peak_adds_the_reference_atom_and_a_final_map_is_calculated(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "spike.ccp4"
            _spike_map(source)
            peak = locate_peak(source, 3, False, 3)
            steps = []
            result, calls, logs = self._run(root, peak["xyz"], [], report_step=steps.append)
            self.assertEqual(steps, [1, 2])
            self.assertEqual(len(calls), 2)
            self.assertIn("O5", calls[1])
            self.assertNotIn("O5", calls[0])
            added_model = root / "out" / "r-iteration-01" / "omit_refined_added_O5_step01.pdb"
            self.assertTrue(added_model.is_file())
            self.assertEqual(calls[1], added_model.read_text(encoding="utf-8"))
            self.assertFalse((root / "out" / "r-iteration-02" / "omit_refined_added_O5_step02.pdb").is_file())
            self.assertEqual(result["view_id"], "final-2")
            self.assertFalse(result["checkpoint"])
            self.assertNotIn("voxel", result["viewer"])
            self.assertIn("O5", (root / "out" / "omit_reconstructed_final.pdb").read_text())
            self.assertTrue((root / "out" / "r-iteration-01" / "density_sections_step01.txt").is_file())
            self.assertFalse((root / "out" / "r-iteration-01" / "density_sections.txt").is_file())
            self.assertTrue((root / "out" / "r-iteration-01" / "omit_omit_step01.pdb").is_file())
            self.assertTrue((root / "out" / "r-iteration-01" / "fragment_step01.ccp4").is_file())
            self.assertTrue((root / "out" / "r-iteration-02" / "omit_refined_step02.pdb").is_file())
            self.assertFalse((root / "out" / "omit_reconstructed.pdb").is_file())
            self.assertEqual(
                (root / "out" / "omit_reconstructed_final.pdb").read_text(),
                (root / "out" / "r-iteration-02" / "omit_refined_step02.pdb").read_text(),
            )
            self.assertTrue(str(result["figure"]).endswith("fragment_step02.ccp4"))
            self.assertTrue(Path(result["fragment"]).is_file())
            self.assertEqual([row["step"] for row in result["steps"]], [1, 2])
            self.assertIn("O5", result["steps"][0]["atom"])
            self.assertAlmostEqual(result["steps"][0]["r_factor"], 0.1631)
            self.assertAlmostEqual(result["steps"][0]["r_free"], 0.2185)
            self.assertAlmostEqual(result["steps"][0]["distance"], 0.0, places=2)
            self.assertIsNone(result["steps"][0]["moved"])
            self.assertIsNone(result["steps"][1]["moved"])
            self.assertEqual(len(result["steps"][0]["coordinates"]), 3)
            self.assertEqual(result["steps"][1]["atom"], "")
            self.assertIn("Residual map", result["steps"][1]["note"])
            self.assertRegex(result["steps"][0]["time"], r" s$")
            self.assertRegex(result["steps"][1]["time"], r" s$")
            self.assertTrue(any("Added" in line and "O5" in line for line in logs))
            sections = (root / "out" / "r-iteration-01" / "density_sections_step01.txt").read_text()
            self.assertIn("# action added", sections)
            self.assertNotIn("has been adjusted", sections)
            self.assertIn("omit caption", result["caption"])

    def test_each_finished_iteration_is_reported_without_pausing(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "spike.ccp4"
            _spike_map(source)
            peak = locate_peak(source, 3, False, 3)
            reported = []
            calls = []

            def report_row(rows):
                reported.append(([row["step"] for row in rows], len(calls)))

            result, calls, _logs = self._run(
                root,
                peak["xyz"],
                [],
                report_row=report_row,
                calls=calls,
            )
            self.assertEqual(reported, [([1], 1), ([1, 2], 2)])
            self.assertEqual([row["step"] for row in result["steps"]], [1, 2])
            self.assertIn("Residual map", result["steps"][1]["note"])
            self.assertFalse(result["checkpoint"])

    def test_an_atom_farther_than_3_angstroms_stops_the_search(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "spike.ccp4"
            _spike_map(source)
            peak = locate_peak(source, 3, False, 3)
            far = (peak["xyz"][0] + 4.0, peak["xyz"][1], peak["xyz"][2])
            result, calls, logs = self._run(root, far, [])
            self.assertEqual(len(calls), 1)
            self.assertNotIn("O5", (root / "out" / "omit_reconstructed_final.pdb").read_text())
            self.assertFalse((root / "out" / "r-iteration-01" / "omit_refined_added_O5_step01.pdb").is_file())
            self.assertTrue(any("farther than 3" in line for line in logs))
            self.assertIn("not added", result["caption"])
            self.assertEqual(len(result["steps"]), 1)
            self.assertIn("O5", result["steps"][0]["atom"])
            self.assertGreater(result["steps"][0]["distance"], 3)
            self.assertIn("Not added", result["steps"][0]["note"])

    def test_a_peak_below_the_density_cutoff_stops_without_adding_an_atom(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "spike.ccp4"
            _spike_map(source)
            peak = locate_peak(source, 3, False, 3)
            result, calls, logs = self._run(
                root,
                peak["xyz"],
                [],
                n_atoms=2,
                density_cutoff=peak["density"] + 1.0,
            )
            self.assertEqual(len(calls), 1)
            self.assertNotIn("O5", (root / "out" / "omit_reconstructed_final.pdb").read_text())
            self.assertFalse((root / "out" / "r-iteration-01" / "omit_refined_added_O5_step01.pdb").is_file())
            self.assertTrue(any("treated as noise" in line for line in logs))
            self.assertIn("not added", result["caption"].lower())
            self.assertEqual(len(result["steps"]), 1)
            self.assertEqual(result["steps"][0]["atom"], "")
            self.assertAlmostEqual(result["steps"][0]["density"], peak["density"])
            self.assertIn("below the cutoff", result["steps"][0]["note"])
            sections = (root / "out" / "r-iteration-01" / "density_sections_step01.txt").read_text()
            self.assertIn("# action not_added", sections)

    def test_a_peak_equal_to_the_density_cutoff_is_added(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "spike.ccp4"
            _spike_map(source)
            peak = locate_peak(source, 3, False, 3)
            result, calls, _logs = self._run(
                root,
                peak["xyz"],
                [],
                density_cutoff=peak["density"],
            )
            self.assertEqual(len(calls), 2)
            self.assertIn("O5", result["steps"][0]["atom"])
            self.assertIn("Residual map", result["steps"][1]["note"])

    def test_an_atom_farther_than_1_angstrom_is_added_with_a_warning(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "spike.ccp4"
            _spike_map(source)
            peak = locate_peak(source, 3, False, 3)
            near = (peak["xyz"][0] + 1.5, peak["xyz"][1], peak["xyz"][2])
            _result, calls, logs = self._run(root, near, [])
            self.assertEqual(len(calls), 2)
            self.assertTrue(any(line.startswith("Warning:") and "1.50" in line for line in logs))
            rebuilt = read_pdb_atoms(root / "out" / "omit_reconstructed_final.pdb")
            added = [atom for atom in rebuilt if atom.name == "O5"]
            self.assertEqual(len(added), 1)
            self.assertAlmostEqual(added[0].xyz[0], peak["xyz"][0], places=3)
            self.assertAlmostEqual(added[0].xyz[1], peak["xyz"][1], places=3)
            self.assertAlmostEqual(added[0].xyz[2], peak["xyz"][2], places=3)
            self.assertGreater(abs(added[0].xyz[0] - near[0]), 1.0)
            self.assertIn("Farther than 1 Å", _result["steps"][0]["note"])

    def test_the_next_omit_model_keeps_the_refined_coordinates(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "spike.ccp4"
            _spike_map(source)
            peak = locate_peak(source, 3, False, 3)
            _result, calls, _logs = self._run(root, peak["xyz"], [], shift_refined=1.0)
            refined = read_pdb_atoms(root / "out" / "r-iteration-01" / "omit_refined_step01.pdb")
            carried = read_pdb_atoms(root / "out" / "r-iteration-01" / "omit_refined_added_O5_step01.pdb")
            final = read_pdb_atoms(root / "out" / "omit_reconstructed_final.pdb")
            self.assertAlmostEqual(next(atom.xyz[0] for atom in refined if atom.name == "MN1"), 1.0)
            self.assertAlmostEqual(next(atom.xyz[0] for atom in carried if atom.name == "MN1"), 1.0)
            placed = next(atom for atom in carried if atom.name == "O5")
            self.assertAlmostEqual(placed.xyz[0], peak["xyz"][0], places=3)
            self.assertAlmostEqual(placed.xyz[1], peak["xyz"][1], places=3)
            self.assertAlmostEqual(placed.xyz[2], peak["xyz"][2], places=3)
            self.assertEqual(
                calls[1],
                (root / "out" / "r-iteration-01" / "omit_refined_added_O5_step01.pdb").read_text(encoding="utf-8"),
            )
            self.assertAlmostEqual(next(atom.xyz[0] for atom in final if atom.name == "MN1"), 2.0)
            self.assertAlmostEqual(next(atom.xyz[0] for atom in final if atom.name == "O5"), peak["xyz"][0] + 1.0)
            self.assertEqual(
                (root / "out" / "omit_reconstructed_final.pdb").read_text(encoding="utf-8"),
                (root / "out" / "r-iteration-02" / "omit_refined_step02.pdb").read_text(encoding="utf-8"),
            )

    def test_pymol_draws_a_png_only_when_the_run_pauses_for_a_map_check(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "spike.ccp4"
            _spike_map(source)
            peak = locate_peak(source, 3, False, 3)

            def pause(partial):
                return None

            self._run(root, peak["xyz"], [])
            self.assertEqual(self.render_flags, [False, False])

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "spike.ccp4"
            _spike_map(source)
            peak = locate_peak(source, 3, False, 3)
            self._run(root, peak["xyz"], [], n_check=1, pause=pause)
            self.assertEqual(self.render_flags, [True, False])

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "spike.ccp4"
            _spike_map(source)
            peak = locate_peak(source, 3, False, 3)
            self._run(root, peak["xyz"], [], n_check=2, pause=pause)
            self.assertEqual(self.render_flags, [False, False])

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "spike.ccp4"
            _spike_map(source)
            peak = locate_peak(source, 3, False, 3)
            self._run(root, peak["xyz"], [], n_check=1)
            self.assertEqual(self.render_flags, [False, False])

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "spike.ccp4"
            _spike_map(source)
            peak = locate_peak(source, 3, False, 3)
            self._run(root, peak["xyz"], [], n_atoms=2, n_check=2, pause=pause)
            self.assertEqual(self.render_flags, [False, True])

    def test_a_map_check_pauses_before_the_atom_is_added(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "spike.ccp4"
            _spike_map(source)
            peak = locate_peak(source, 3, False, 3)
            pauses = []

            def pause(partial):
                pauses.append(partial)
                self.assertNotIn("O5", (root / "out" / "omit_working.pdb").read_text())

            result, calls, logs = self._run(root, peak["xyz"], [], n_check=1, pause=pause)
            self.assertEqual([item["view_id"] for item in pauses], ["checkpoint-1"])
            self.assertTrue(pauses[0]["checkpoint"])
            voxel = pauses[0]["viewer"]["voxel"]
            self.assertEqual(voxel["atom"], "O5")
            self.assertEqual(voxel["residue"], "OEX A416")
            self.assertAlmostEqual(voxel["distance"], 0.0, places=2)
            np.testing.assert_allclose(voxel["xyz"], peak["voxel_xyz"], atol=1e-4)
            self.assertNotIn("voxel", result["viewer"])
            self.assertTrue(any("closest reference atom (O5, OEX A416)" in line for line in logs))
            self.assertEqual(len(calls), 2)
            self.assertIn("O5", (root / "out" / "omit_reconstructed_final.pdb").read_text())

    def test_a_map_check_reports_the_distance_from_the_voxel(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "spike.ccp4"
            _spike_map(source)
            peak = locate_peak(source, 3, False, 3)
            shifted = (peak["xyz"][0] + 1.5, peak["xyz"][1], peak["xyz"][2])
            pauses = []

            def pause(partial):
                pauses.append(partial)
                self.assertNotIn("O5", (root / "out" / "omit_working.pdb").read_text())

            result, _calls, _logs = self._run(root, shifted, [], n_check=1, pause=pause)
            voxel = pauses[0]["viewer"]["voxel"]
            self.assertEqual(voxel["atom"], "O5")
            self.assertEqual(voxel["residue"], "OEX A416")
            self.assertAlmostEqual(voxel["distance"], 1.5, places=2)
            np.testing.assert_allclose(voxel["xyz"], peak["voxel_xyz"], atol=1e-4)
            self.assertNotIn("voxel", result["viewer"])

    def test_atoms_added_earlier_are_sent_as_harmonic_restraints(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "spike.ccp4"
            _spike_map(source)
            peak = locate_peak(source, 3, False, 3)
            self._run(root, peak["xyz"], [], harmonic=True)
            self.assertIsNone(self.last_harmonics[0])
            self.assertEqual(self.last_harmonics[1][0]["name"], "O5")
            self.assertEqual(self.last_harmonics[1][0]["resi"], 416)
            self.assertEqual(self.last_harmonics[1][0]["chain"], "A")
            self.assertEqual(self.last_harmonics[1][0]["sigma"], 0.1)

    def test_an_atom_already_in_the_omit_model_is_added_when_every_atom_is_eligible(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "spike.ccp4"
            _spike_map(source)
            peak = locate_peak(source, 3, False, 3)
            water = _pdb_line(3, "O", *peak["xyz"], "O", resname="HOH", resi=814)
            shifted = _pdb_line(3, "O", peak["xyz"][0] + 5, peak["xyz"][1], peak["xyz"][2], "O", resname="HOH", resi=814)
            far = (peak["xyz"][0] + 4.0, peak["xyz"][1], peak["xyz"][2])
            result, _calls, logs = self._run(
                root,
                far,
                [water],
                candidate_atoms="all",
                omit_lines=[shifted],
            )
            rebuilt = read_pdb_atoms(root / "out" / "omit_reconstructed_final.pdb")
            waters = [atom for atom in rebuilt if atom.resname == "HOH"]
            self.assertEqual(len(waters), 1)
            self.assertAlmostEqual(waters[0].xyz[0], peak["xyz"][0], places=3)
            self.assertAlmostEqual(waters[0].xyz[1], peak["xyz"][1], places=3)
            self.assertAlmostEqual(waters[0].xyz[2], peak["xyz"][2], places=3)
            manganese = next(atom for atom in rebuilt if atom.name == "MN1")
            self.assertAlmostEqual(manganese.xyz[0], 0.0, places=3)
            self.assertTrue(any("already in the working model" in line and "O chain A residue 814" in line for line in logs))
            logged = (root / "out" / "r-iteration-01" / "reconstruction.log").read_text()
            self.assertIn(
                "The identity O chain A residue 814 is already in the working model. That atom was moved 5.00 Å",
                logged,
            )
            self.assertAlmostEqual(result["steps"][0]["distance"], 0.0, places=2)
            self.assertAlmostEqual(result["steps"][0]["moved"], 5.0, places=2)
            self.assertIsNone(result["steps"][1]["moved"])
            self.assertTrue(any("Closest reference atom" in line and "HOH" in line for line in logs))
            sections = (root / "out" / "r-iteration-01" / "density_sections_step01.txt").read_text()
            self.assertIn(
                "# action position of an existing atom O chain A residue 814 has been adjusted",
                sections,
            )
            self.assertNotIn("# action added", sections)
            self.assertIn("has been adjusted by 5.00 Å", result["steps"][0]["note"])
            self.assertNotIn("O5", (root / "out" / "omit_reconstructed_final.pdb").read_text())

    def test_an_atom_already_in_the_omit_model_stays_ineligible_by_default(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "spike.ccp4"
            _spike_map(source)
            peak = locate_peak(source, 3, False, 3)
            water = _pdb_line(3, "O", *peak["xyz"], "O", resname="HOH", resi=814)
            shifted = _pdb_line(3, "O", peak["xyz"][0] + 5, peak["xyz"][1], peak["xyz"][2], "O", resname="HOH", resi=814)
            far = (peak["xyz"][0] + 4.0, peak["xyz"][1], peak["xyz"][2])
            _result, _calls, logs = self._run(root, far, [water], omit_lines=[shifted])
            rebuilt = read_pdb_atoms(root / "out" / "omit_reconstructed_final.pdb")
            self.assertEqual(len([atom for atom in rebuilt if atom.resname == "HOH"]), 1)
            self.assertTrue(any("farther than 3" in line for line in logs))
            self.assertTrue(any("O5" in line and "Closest missing atom" in line for line in logs))

    def test_link_records_are_copied_into_each_omit_model_before_refinement(self):
        kept = "LINK         OE2 GLU A 189                 MN1 OEY A 416     1555   1555  2.15"
        dropped = "LINK         O5  OEY A 416                 MN1 OEY A 416     1555   1555  1.80"
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "spike.ccp4"
            _spike_map(source)
            peak = locate_peak(source, 3, False, 3)
            _result, calls, logs = self._run(
                root,
                peak["xyz"],
                [],
                restore_links=True,
                omit_lines=[kept, dropped],
                drop_links=True,
            )
            self.assertIn(kept, calls[0])
            self.assertIn(dropped, calls[0])
            self.assertIn(kept, calls[1])
            self.assertIn(dropped, calls[1])
            added = (root / "out" / "r-iteration-01" / "omit_refined_added_O5_step01.pdb").read_text()
            self.assertNotIn("LINK ", added)
            step2 = (root / "out" / "r-iteration-02" / "omit_omit_step02.pdb").read_text(encoding="utf-8")
            self.assertEqual(step2, calls[1])
            self.assertIn("MN1", step2)
            logged = (root / "out" / "r-iteration-02" / "reconstruction.log").read_text(encoding="utf-8")
            self.assertIn(
                "Replaced the LINK records in omit_omit_step02.pdb with 2 LINK records before refinement.",
                logged,
            )
            self.assertTrue(any("2 LINK records from omit.pdb" in line for line in logs))

    def test_link_records_stay_out_of_later_steps_when_the_switch_is_off(self):
        kept = "LINK         OE2 GLU A 189                 MN1 OEY A 416     1555   1555  2.15"
        dropped = "LINK         O5  OEY A 416                 MN1 OEY A 416     1555   1555  1.80"
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "spike.ccp4"
            _spike_map(source)
            peak = locate_peak(source, 3, False, 3)
            _result, calls, _logs = self._run(
                root,
                peak["xyz"],
                [],
                restore_links=False,
                omit_lines=[kept, dropped],
                drop_links=True,
            )
            self.assertIn(dropped, calls[0])
            self.assertNotIn("LINK", calls[1])
            step2 = (root / "out" / "r-iteration-02" / "omit_omit_step02.pdb").read_text(encoding="utf-8")
            self.assertNotIn("LINK", step2)

    def test_an_external_link_file_supplies_every_step(self):
        kept = "LINK         OE2 GLU A 189                 MN1 OEY A 416     1555   1555  2.15"
        dropped = "LINK         O5  OEY A 416                 MN1 OEY A 416     1555   1555  1.80"
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "spike.ccp4"
            _spike_map(source)
            peak = locate_peak(source, 3, False, 3)
            external = root / "links.txt"
            external.write_text(dropped + "\n", encoding="utf-8")
            _result, calls, logs = self._run(
                root,
                peak["xyz"],
                [],
                restore_links=True,
                link_records=external,
                omit_lines=[kept],
                drop_links=True,
            )
            self.assertIn(dropped, calls[0])
            self.assertNotIn(kept, calls[0])
            self.assertIn(dropped, calls[1])
            self.assertNotIn(kept, calls[1])
            self.assertTrue(any("1 LINK record from links.txt" in line for line in logs))
            step1 = (root / "out" / "r-iteration-01" / "omit_omit_step01.pdb").read_text(encoding="utf-8")
            self.assertEqual(
                [line for line in step1.splitlines() if line.startswith("LINK")],
                [dropped],
            )
            self.assertIn(kept, (root / "omit.pdb").read_text(encoding="utf-8"))

    def test_kept_link_records_are_replaced_and_a_repeated_record_is_written_once(self):
        kept = "LINK         OE2 GLU A 189                 MN1 OEY A 416     1555   1555  2.15"
        dropped = "LINK         O5  OEY A 416                 MN1 OEY A 416     1555   1555  1.80"
        extra = "LINK         O   HOH A 814                 MN1 OEY A 416     1555   1555  2.10"

        def link_lines(text: str) -> list[str]:
            return [line for line in text.splitlines() if line.startswith("LINK")]

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "spike.ccp4"
            _spike_map(source)
            peak = locate_peak(source, 3, False, 3)
            _result, calls, _logs = self._run(
                root,
                peak["xyz"],
                [],
                restore_links=True,
                omit_lines=[kept, kept, dropped],
                extra_refined_lines=(kept, extra),
            )
            self.assertEqual(link_lines(calls[0]), [kept, dropped])
            self.assertEqual(link_lines(calls[1]), [kept, dropped])
            step1 = (root / "out" / "r-iteration-01" / "omit_omit_step01.pdb").read_text(encoding="utf-8")
            self.assertEqual(link_lines(step1), [kept, dropped])

    def test_an_external_file_replaces_links_in_the_initial_model_and_every_step(self):
        kept = "LINK         OE2 GLU A 189                 MN1 OEY A 416     1555   1555  2.15"
        chosen = "LINK         O5  OEY A 416                 MN1 OEY A 416     1555   1555  1.80"

        def link_lines(text: str) -> list[str]:
            return [line for line in text.splitlines() if line.startswith("LINK")]

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "spike.ccp4"
            _spike_map(source)
            peak = locate_peak(source, 3, False, 3)
            external = root / "links.txt"
            external.write_text(chosen + "\n" + chosen + "\n", encoding="utf-8")
            _result, calls, _logs = self._run(
                root,
                peak["xyz"],
                [],
                restore_links=True,
                link_records=external,
                omit_lines=[kept, kept],
                extra_refined_lines=(kept,),
            )
            self.assertEqual(link_lines(calls[0]), [chosen])
            self.assertEqual(link_lines(calls[1]), [chosen])
            step1 = (root / "out" / "r-iteration-01" / "omit_omit_step01.pdb").read_text(encoding="utf-8")
            step2 = (root / "out" / "r-iteration-02" / "omit_omit_step02.pdb").read_text(encoding="utf-8")
            self.assertEqual(link_lines(step1), [chosen])
            self.assertEqual(link_lines(step2), [chosen])
            self.assertEqual(link_lines((root / "omit.pdb").read_text(encoding="utf-8")), [kept, kept])

    def test_site_link_distances_follow_the_model_and_leave_other_links(self):
        site = _pdb_line(4, "CA1", 2, 0, 0, "CA")
        outside_a = _pdb_line(5, "CA", 5, 5, 5, "C", resname="ALA", resi=10)
        outside_b = _pdb_line(6, "CA", 8, 5, 5, "C", resname="ALA", resi=11)
        ligand_atom = _pdb_line(7, "OE2", 5, 5, 5, "O", resname="GLU", resi=189)
        pending = _link_line("O5", 416, "MN1", 416, 1.80)
        present = _link_line("CA1", 416, "MN1", 416, 9.99)
        ligand = _link_line("OE2", 189, "MN1", 416, 7.00, resname1="GLU")
        foreign = _link_line("CA", 10, "CA", 11, 4.00, resname1="ALA", resname2="ALA")
        copied = _link_line("O1", 416, "MN1", 416, 1.50, sym2="1556")

        def distances(text: str) -> dict[tuple, str]:
            found = {}
            for line in text.splitlines():
                if not line.startswith("LINK"):
                    continue
                found[(line[12:16].strip(), line[42:46].strip())] = line[73:78]
            return found

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            model = root / "model.pdb"
            model.write_text(
                "\n".join(
                    [_pdb_line(1, "MN1", 0, 0, 0, "MN"), site, outside_a, outside_b, ligand_atom, "END"]
                )
                + "\n"
            )
            updated, notes = update_site_link_distances(
                [pending, present, ligand, foreign, copied],
                model,
                [("A", 416)],
            )
            by_pair = distances("\n".join(updated))
            self.assertEqual(by_pair[("O5", "MN1")], " 1.80")
            self.assertEqual(by_pair[("CA1", "MN1")], "2.000")
            self.assertEqual(by_pair[("OE2", "MN1")], "8.660")
            self.assertEqual(by_pair[("CA", "CA")], " 4.00")
            self.assertEqual(by_pair[("O1", "MN1")], " 1.50")
            self.assertEqual(len(notes), 2)
            text, count, skipped = site_link_distance_keywords(
                [pending, present, ligand, foreign, copied],
                model,
                [("A", 416)],
            )
            self.assertEqual((count, skipped), (2, 0))
            self.assertIn("atom CA1", text)
            self.assertIn("value 9.990 sigma 0.020", text)
            self.assertIn("atom OE2", text)
            self.assertIn("value 7.000 sigma 0.020", text)
            self.assertNotIn("atom O5", text)
            self.assertNotIn("atom O1", text)
            self.assertNotIn("resi 10", text)
            reserved, kept, omitted = site_link_distance_keywords(
                [pending, present, ligand, foreign, copied],
                model,
                [("A", 416)],
                reserved=[{
                    "atom1": {"chain": "A", "resi": 416, "name": "CA1"},
                    "atom2": {"chain": "A", "resi": 416, "name": "MN1"},
                }],
            )
            self.assertEqual((kept, omitted), (1, 1))
            self.assertNotIn("atom CA1", reserved)
            self.assertIn("atom OE2", reserved)
            wider, wider_count, _ = site_link_distance_keywords(
                [present],
                model,
                [("A", 416)],
                sigma=0.05,
            )
            self.assertEqual(wider_count, 1)
            self.assertIn("sigma 0.050", wider)

            source = root / "spike.ccp4"
            _spike_map(source)
            peak = locate_peak(source, 3, False, 3)
            sent = []
            self._run(
                root,
                peak["xyz"],
                [],
                restore_links=True,
                update_link_distances=True,
                link_restraints=sent,
                omit_lines=[site, outside_a, outside_b, ligand_atom, pending, present, ligand, foreign, copied],
            )
            step1 = distances(
                (root / "out" / "r-iteration-01" / "omit_omit_step01.pdb").read_text(encoding="utf-8")
            )
            step2 = distances(
                (root / "out" / "r-iteration-02" / "omit_omit_step02.pdb").read_text(encoding="utf-8")
            )
        self.assertEqual(step1[("O5", "MN1")], " 1.80")
        self.assertEqual(step1[("CA1", "MN1")], " 9.99")
        self.assertEqual(step1[("OE2", "MN1")], " 7.00")
        self.assertEqual(step1[("CA", "CA")], " 4.00")
        placed = math.dist((0.0, 0.0, 0.0), peak["xyz"])
        self.assertAlmostEqual(float(step2[("O5", "MN1")]), placed, places=2)
        self.assertEqual(step2[("CA1", "MN1")], "2.000")
        self.assertEqual(step2[("OE2", "MN1")], "8.660")
        self.assertEqual(step2[("CA", "CA")], " 4.00")
        self.assertEqual(step2[("O1", "MN1")], " 1.50")
        self.assertGreaterEqual(len(sent), 2)
        self.assertIn("value 9.990 sigma 0.020", sent[0])
        self.assertIn("value 7.000 sigma 0.020", sent[0])
        self.assertNotIn("atom O5", sent[0])
        self.assertNotIn("atom O1", sent[0])
        self.assertNotIn("resi 10", sent[0])
        self.assertIn("atom O5", sent[1])
        self.assertIn("value 2.000 sigma 0.020", sent[1])
        self.assertIn("value 8.660 sigma 0.020", sent[1])
        self.assertNotIn("atom O1", sent[1])
        self.assertNotIn("resi 10", sent[1])
        self.assertAlmostEqual(
            float(sent[1].split("atom O5", 1)[1].split("value ", 1)[1].split()[0]),
            placed,
            places=2,
        )

    def _two_peaks(self, root: Path):
        source = root / "spike.ccp4"
        alt = root / "alt.ccp4"
        _spike_map(source)
        _spike_at(alt, 12, 8, 8)
        return locate_peak(source, 3, False, 3), locate_peak(alt, 3, False, 3), alt

    def test_both_sites_are_reconstructed_in_order(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            main_peak, alt_peak, alt = self._two_peaks(root)
            reported = []
            result, calls, logs = self._run(
                root,
                main_peak["xyz"],
                [_pdb_line(3, "O6", *alt_peak["xyz"], "O")],
                n_atoms=1,
                alt_source=alt,
                additional_reconstruction={
                    "n_atoms": 1,
                    "density_cutoff": 0.0,
                    "candidate_atoms": "missing",
                },
                report_step=lambda step, site=None: reported.append((site, step)),
            )
            out = root / "out"
            self.assertEqual(reported, [(0, 1), (0, 2), (1, 1), (1, 2)])
            self.assertTrue((out / "r-site0-iteration-01" / "omit_refined_added_O5_site0_step01.pdb").is_file())
            self.assertTrue((out / "r-site0-iteration-01" / "density_sections_site0_step01.txt").is_file())
            self.assertTrue((out / "r-site0-iteration-02" / "omit_refined_site0_step02.pdb").is_file())
            self.assertTrue((out / "r-site1-iteration-01" / "omit_refined_added_O6_site1_step01.pdb").is_file())
            self.assertTrue((out / "r-site1-iteration-01" / "density_sections_site1_step01.txt").is_file())
            self.assertTrue((out / "r-site1-iteration-02" / "omit_refined_site1_step02.pdb").is_file())
            self.assertFalse((out / "r-iteration-01").exists())
            final = (out / "omit_reconstructed_final.pdb").read_text()
            self.assertIn("O5", final)
            self.assertIn("O6", final)
            self.assertNotIn("O5", calls[0])
            self.assertIn("O5", calls[1])
            self.assertNotIn("O6", calls[1])
            self.assertIn("O5", calls[2])
            self.assertIn("O6", calls[3])
            self.assertEqual(result["view_id"], "final-1-2")
            self.assertEqual(result["site"], 1)
            self.assertEqual(result["iteration"], 2)
            self.assertEqual(
                [row["step_label"] for row in result["steps"]],
                ["0-01", "0-02", "1-01", "1-02"],
            )
            self.assertIn("O5", result["steps"][0]["atom"])
            self.assertIn("O6", result["steps"][2]["atom"])
            self.assertIn("Residual map", result["steps"][1]["note"])
            self.assertIn("Residual map", result["steps"][3]["note"])
            with (out / "omit_reconstruction.csv").open(encoding="utf-8", newline="") as handle:
                rows = list(csv.reader(handle))
            self.assertEqual([row[0] for row in rows[1:]], ["0-01", "0-02", "1-01", "1-02"])
            self.assertTrue(any("Site 1 starts from the refined model of site 0." in line for line in logs))

    def test_the_additional_site_runs_after_the_main_site_stops(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            main_peak, alt_peak, alt = self._two_peaks(root)
            _result, _calls, logs = self._run(
                root,
                main_peak["xyz"],
                [_pdb_line(3, "O6", *alt_peak["xyz"], "O")],
                n_atoms=2,
                density_cutoff=main_peak["density"] + 1.0,
                alt_source=alt,
                additional_reconstruction={
                    "n_atoms": 1,
                    "density_cutoff": 0.0,
                    "candidate_atoms": "missing",
                },
            )
            out = root / "out"
            self.assertFalse((out / "r-site0-iteration-01" / "omit_refined_added_O5_site0_step01.pdb").is_file())
            self.assertFalse((out / "r-site0-iteration-02").exists())
            self.assertTrue((out / "r-site1-iteration-01" / "omit_refined_added_O6_site1_step01.pdb").is_file())
            final = (out / "omit_reconstructed_final.pdb").read_text()
            self.assertIn("O6", final)
            self.assertNotIn("O5", final)
            self.assertTrue(any("ends reconstruction of this site" in line for line in logs))
            self.assertTrue(any("Site 1 starts from the refined model of site 0." in line for line in logs))

    def test_an_additional_map_without_reconstruction_keeps_the_main_site_names(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "spike.ccp4"
            _spike_map(source)
            peak = locate_peak(source, 3, False, 3)
            self._run(root, peak["xyz"], [], additional_site=True)
            out = root / "out"
            self.assertTrue((out / "r-iteration-01" / "omit_refined_added_O5_step01.pdb").is_file())
            self.assertFalse((out / "r-site0-iteration-01").exists())


class ReconstructFormTests(unittest.TestCase):
    def _form(self, root: Path, **overrides):
        pdb = root / "model.pdb"
        reference = root / "reference.pdb"
        sf = root / "obs.cif"
        pdb.write_text("END\n")
        reference.write_text("END\n")
        sf.write_text("data_test\n")
        form = {
            "output_dir": str(root / "job-out"),
            "ccp4_root": "/Applications/ccp4-9",
            "resolution_source": "explicit",
            "lowres": "30",
            "dmin": "1.89",
            "map_border": "5",
            "site_chain": "A",
            "site_resi": "416",
            "site_label": "OEC",
            "extra_residues": "",
            "extra_copies": "",
            "export_radius": "10",
            "carve": "3",
            "sigma_levels": "3.5",
            "contour_mode": "sigma",
            "surface": "mesh",
            "viewer_sigma_min": "-5",
            "viewer_sigma_max": "5",
            "png_width": "800",
            "png_height": "600",
            "dark_id": "omit",
            "light_id": "obs",
            "refmac_ncyc": "0",
            "distance_sigma": "0.5",
            "angle_sigma": "25",
            "distance_restraints": "",
            "angle_restraints": "",
            "n_atoms": "2",
            "restore_links": "on",
            "density_cutoff": "0",
            "n_check_map": "0",
            "neighborhood_size": "3",
            "spline_order": "3",
            "path_dark_pdb": str(pdb),
            "path_light_pdb": str(reference),
            "path_light_sf": str(sf),
        }
        form.update(overrides)
        return form

    def test_defaults_match_the_reconstruction_form(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cfg = parse_job("reconstruct", self._form(root), {}, root)
            self.assertEqual(cfg["n_atoms"], 2)
            self.assertEqual(cfg["density_cutoff"], 0.0)
            self.assertEqual(cfg["n_check_map"], 0)
            kept = parse_job("reconstruct", self._form(root, density_cutoff="-0.2"), {}, root)
            self.assertEqual(kept["density_cutoff"], -0.2)
            with self.assertRaises(FormError):
                parse_job("reconstruct", self._form(root, density_cutoff="noise"), {}, root)
            with self.assertRaises(FormError):
                parse_job("reconstruct", self._form(root, density_cutoff="nan"), {}, root)
        self.assertEqual(cfg["refmac_ncyc"], 0)
        self.assertEqual(cfg["initial_refmac_ncyc"], 0)
        self.assertEqual(cfg["final_refmac_ncyc"], 0)
        self.assertEqual(cfg["refmac_bref"], "ISOT")
        self.assertEqual(cfg["refmac_type"], "REST")
        self.assertEqual(cfg["refmac_hydrogen"], "NO")
        self.assertEqual(cfg["neighborhood_size"], 3)
        self.assertFalse(cfg["spline_seed"])
        self.assertEqual(cfg["spline_order"], 3)
        self.assertEqual(cfg["distance_restraints"], [])
        self.assertEqual(cfg["angle_restraints"], [])
        self.assertEqual(cfg["dihedral_restraints"], [])
        self.assertEqual(cfg["dihedral_sigma"], 10.0)
        self.assertIsNone(cfg["custom_dictionary"])
        self.assertTrue(cfg["geometry_bonds"])
        self.assertFalse(cfg["show_oec_bonds"])
        self.assertTrue(cfg["ray_trace"])
        self.assertEqual(cfg["viewer_light_label"], "Reference site")
        self.assertFalse(cfg["harmonic_added"])
        self.assertEqual(cfg["harmonic_sigma"], 0.1)
        self.assertFalse(cfg["harmonic_positions"])
        self.assertEqual(cfg["harmonic_position_atoms"], [])
        self.assertEqual(cfg["harmonic_position_sigma"], 0.03)
        self.assertFalse(cfg["harmonic_protein"])
        self.assertEqual(cfg["harmonic_protein_sigma"], 0.1)
        self.assertEqual(cfg["exclude_restraints"], [])
        self.assertEqual(cfg["vdw_exclude_pairs"], [])
        self.assertEqual(cfg["candidate_atoms"], "missing")
        self.assertIsNone(cfg["additional_reconstruction"])
        self.assertTrue(cfg["restore_links"])
        self.assertFalse(cfg["update_link_distances"])
        self.assertIsNone(cfg["link_records"])

    def test_refmac_hydrogen_mode_is_read_only_when_refinement_is_on(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            form = self._form(root, refmac_hydrogen="ALL")
            self.assertEqual(parse_job("reconstruct", form, {}, root)["refmac_hydrogen"], "NO")
            form["use_refmac"] = "on"
            self.assertEqual(parse_job("reconstruct", form, {}, root)["refmac_hydrogen"], "ALL")

    def test_spline_order_is_read_only_when_the_spline_maximum_is_on(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            off = parse_job("reconstruct", self._form(root, spline_order="7"), {}, root)
            self.assertFalse(off["spline_seed"])
            self.assertEqual(off["spline_order"], 3)
            with self.assertRaises(FormError):
                parse_job("reconstruct", self._form(root, spline_seed="on", spline_order="7"), {}, root)
            on = parse_job("reconstruct", self._form(root, spline_seed="on", spline_order="2"), {}, root)
        self.assertTrue(on["spline_seed"])
        self.assertEqual(on["spline_order"], 2)

    def test_a_non_positive_harmonic_sigma_is_rejected_when_the_option_is_on(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            with self.assertRaises(FormError):
                parse_job(
                    "reconstruct",
                    self._form(root, use_refmac="on", harmonic_added="on", harmonic_sigma="0"),
                    {},
                    root,
                )
            cfg = parse_job(
                "reconstruct",
                self._form(root, use_refmac="on", harmonic_added="on", harmonic_sigma="0.1"),
                {},
                root,
            )
        self.assertTrue(cfg["harmonic_added"])
        self.assertEqual(cfg["harmonic_sigma"], 0.1)

    def test_protein_harmonic_sigma_is_read_only_while_that_switch_is_on(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            off = parse_job(
                "reconstruct",
                self._form(root, use_refmac="on", harmonic_protein_sigma="0"),
                {},
                root,
            )
            self.assertFalse(off["harmonic_protein"])
            self.assertEqual(off["harmonic_protein_sigma"], 0.1)
            with self.assertRaises(FormError):
                parse_job(
                    "reconstruct",
                    self._form(root, use_refmac="on", harmonic_protein="on", harmonic_protein_sigma="0"),
                    {},
                    root,
                )
            hidden = parse_job(
                "reconstruct",
                self._form(root, harmonic_protein="on", harmonic_protein_sigma="0.3"),
                {},
                root,
            )
            on = parse_job(
                "reconstruct",
                self._form(root, use_refmac="on", harmonic_protein="on", harmonic_protein_sigma="0.3"),
                {},
                root,
            )
        self.assertFalse(hidden["harmonic_protein"])
        self.assertTrue(on["harmonic_protein"])
        self.assertEqual(on["harmonic_protein_sigma"], 0.3)

    def test_exclude_restraints_follow_the_switch(self):
        text = "B 601 *\nA 189 O5"
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            hidden = parse_job(
                "reconstruct",
                self._form(root, use_exclude_restraints="on", exclude_restraints=text),
                {},
                root,
            )
            on = parse_job(
                "reconstruct",
                self._form(
                    root,
                    use_refmac="on",
                    use_exclude_restraints="on",
                    exclude_restraints=text,
                ),
                {},
                root,
            )
            with self.assertRaises(FormError) as caught:
                parse_job(
                    "reconstruct",
                    self._form(
                        root,
                        use_refmac="on",
                        use_exclude_restraints="on",
                        exclude_restraints="A 189",
                    ),
                    {},
                    root,
                )
        self.assertEqual(hidden["exclude_restraints"], [])
        self.assertEqual(on["exclude_restraints"], [("B", 601, ("*",)), ("A", 189, ("O5",))])
        self.assertIn("chain residue atoms", str(caught.exception))

    def test_vdw_exclusions_follow_the_switch(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            hidden = parse_job(
                "reconstruct",
                self._form(
                    root,
                    use_vdw_exclude="on",
                    vdw_exclude_atom_1="A 416 MN1",
                    vdw_exclude_atom_2="A 189 OE2",
                ),
                {},
                root,
            )
            on = parse_job(
                "reconstruct",
                self._form(
                    root,
                    use_refmac="on",
                    use_vdw_exclude="on",
                    use_exclude_restraints="on",
                    vdw_exclude_atom_1="A 416 MN1",
                    vdw_exclude_atom_2="A 189 OE2",
                    exclude_restraints="B 601 *",
                ),
                {},
                root,
            )
            with self.assertRaises(FormError) as caught:
                parse_job(
                    "reconstruct",
                    self._form(
                        root,
                        use_refmac="on",
                        use_vdw_exclude="on",
                        vdw_exclude_atom_1="A 416 MN1",
                        vdw_exclude_atom_2="",
                    ),
                    {},
                    root,
                )
        self.assertEqual(hidden["vdw_exclude_pairs"], [])
        self.assertEqual(hidden["exclude_restraints"], [])
        self.assertEqual(
            on["vdw_exclude_pairs"],
            [{
                "atom1": {"chain": "A", "resi": 416, "name": "MN1"},
                "atom2": {"chain": "A", "resi": 189, "name": "OE2"},
            }],
        )
        self.assertEqual(on["exclude_restraints"], [("B", 601, ("*",))])
        self.assertIn("needs two atoms", str(caught.exception))

    def test_initial_omit_model_cycles_are_separate_from_later_steps(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            hidden = parse_job(
                "reconstruct",
                self._form(root, initial_refmac_ncyc="8", refmac_ncyc="2"),
                {},
                root,
            )
            blank = parse_job(
                "reconstruct",
                self._form(root, use_refmac="on", refmac_ncyc="2"),
                {},
                root,
            )
            on = parse_job(
                "reconstruct",
                self._form(
                    root,
                    use_refmac="on",
                    refmac_ncyc="2",
                    initial_refmac_ncyc="8",
                ),
                {},
                root,
            )
            with self.assertRaises(FormError) as caught:
                parse_job(
                    "reconstruct",
                    self._form(root, use_refmac="on", initial_refmac_ncyc="-1"),
                    {},
                    root,
                )
        self.assertEqual(hidden["refmac_ncyc"], 0)
        self.assertEqual(hidden["initial_refmac_ncyc"], 0)
        self.assertEqual(blank["refmac_ncyc"], 2)
        self.assertEqual(blank["initial_refmac_ncyc"], 2)
        self.assertEqual(on["refmac_ncyc"], 2)
        self.assertEqual(on["initial_refmac_ncyc"], 8)
        self.assertIn("initial omit model", str(caught.exception))

    def test_final_model_cycles_are_separate_from_the_reconstruction_steps(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            hidden = parse_job(
                "reconstruct",
                self._form(root, final_refmac_ncyc="5", refmac_ncyc="2"),
                {},
                root,
            )
            blank = parse_job(
                "reconstruct",
                self._form(root, use_refmac="on", refmac_ncyc="2"),
                {},
                root,
            )
            kept = parse_job(
                "reconstruct",
                self._form(root, use_refmac="on", refmac_ncyc="2", final_refmac_ncyc="0"),
                {},
                root,
            )
            on = parse_job(
                "reconstruct",
                self._form(root, use_refmac="on", refmac_ncyc="2", final_refmac_ncyc="5"),
                {},
                root,
            )
            with self.assertRaises(FormError) as caught:
                parse_job(
                    "reconstruct",
                    self._form(root, use_refmac="on", final_refmac_ncyc="-1"),
                    {},
                    root,
                )
        self.assertEqual(hidden["final_refmac_ncyc"], 0)
        self.assertEqual(blank["final_refmac_ncyc"], 2)
        self.assertEqual(kept["final_refmac_ncyc"], 0)
        self.assertEqual(on["final_refmac_ncyc"], 5)
        self.assertIn("final reconstructed model", str(caught.exception))

    def test_specified_position_restraints_follow_their_switch(self):
        lines = "A 416 MN1\nA 189 O5 B 0.05"
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            hidden = parse_job(
                "reconstruct",
                self._form(root, use_harmonic_positions="on", harmonic_position_lines=lines),
                {},
                root,
            )
            off = parse_job(
                "reconstruct",
                self._form(root, use_refmac="on", harmonic_position_lines=lines, harmonic_position_sigma="0"),
                {},
                root,
            )
            with self.assertRaises(FormError) as empty:
                parse_job(
                    "reconstruct",
                    self._form(root, use_refmac="on", use_harmonic_positions="on", harmonic_position_lines=""),
                    {},
                    root,
                )
            with self.assertRaises(FormError) as bad_sigma:
                parse_job(
                    "reconstruct",
                    self._form(
                        root,
                        use_refmac="on",
                        use_harmonic_positions="on",
                        harmonic_position_lines="A 416 MN1",
                        harmonic_position_sigma="0",
                    ),
                    {},
                    root,
                )
            cfg = parse_job(
                "reconstruct",
                self._form(
                    root,
                    use_refmac="on",
                    use_harmonic_positions="on",
                    harmonic_position_lines=lines,
                    harmonic_position_sigma="0.03",
                ),
                {},
                root,
            )
        self.assertFalse(hidden["harmonic_positions"])
        self.assertEqual(hidden["harmonic_position_atoms"], [])
        self.assertFalse(off["harmonic_positions"])
        self.assertEqual(off["harmonic_position_sigma"], 0.03)
        self.assertIn("at least one atom", str(empty.exception))
        self.assertIn("Harmonic sigma", str(bad_sigma.exception))
        self.assertTrue(cfg["harmonic_positions"])
        self.assertEqual(cfg["harmonic_position_sigma"], 0.03)
        self.assertNotIn("sigma", cfg["harmonic_position_atoms"][0])
        self.assertEqual(cfg["harmonic_position_atoms"][1]["alt"], "B")
        self.assertEqual(cfg["harmonic_position_atoms"][1]["sigma"], 0.05)

    def test_link_distance_updates_are_read_only_while_copying_is_on(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            hidden = parse_job(
                "reconstruct",
                self._form(root, restore_links="", update_link_distances="on"),
                {},
                root,
            )
            off = parse_job("reconstruct", self._form(root, update_link_distances=""), {}, root)
            on = parse_job(
                "reconstruct",
                self._form(root, update_link_distances="on"),
                {},
                root,
            )
            chosen = parse_job(
                "reconstruct",
                self._form(root, update_link_distances="on", link_distance_sigma="0.05"),
                {},
                root,
            )
            with self.assertRaises(FormError):
                parse_job(
                    "reconstruct",
                    self._form(root, update_link_distances="on", link_distance_sigma="0"),
                    {},
                    root,
                )
        self.assertFalse(hidden["update_link_distances"])
        self.assertEqual(hidden["link_distance_sigma"], 0.02)
        self.assertFalse(off["update_link_distances"])
        self.assertEqual(off["link_distance_sigma"], 0.02)
        self.assertTrue(on["update_link_distances"])
        self.assertEqual(on["link_distance_sigma"], 0.02)
        self.assertEqual(chosen["link_distance_sigma"], 0.05)

    def test_an_external_link_file_is_optional_and_must_contain_link_records(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            off = parse_job(
                "reconstruct",
                self._form(root, restore_links="", path_link_records=str(root / "missing.pdb")),
                {},
                root,
            )
            self.assertFalse(off["restore_links"])
            self.assertIsNone(off["link_records"])
            blank = root / "blank.pdb"
            blank.write_text("END\n", encoding="utf-8")
            with self.assertRaises(FormError):
                parse_job("reconstruct", self._form(root, path_link_records=str(blank)), {}, root)
            with self.assertRaises(FormError):
                parse_job(
                    "reconstruct",
                    self._form(root, path_link_records=str(root / "absent.pdb")),
                    {},
                    root,
                )
            chosen = root / "links.pdb"
            chosen.write_text(
                "LINK         O5  OEY A 416                 MN1 OEY A 416     1555   1555  1.80\nEND\n",
                encoding="utf-8",
            )
            cfg = parse_job(
                "reconstruct",
                self._form(root, path_link_records=str(chosen)),
                {},
                root,
            )
        self.assertTrue(cfg["restore_links"])
        self.assertEqual(cfg["link_records"], chosen.resolve())

    def _additional(self, **overrides):
        fields = {
            "use_additional_site": "on",
            "alt_site_chain": "A",
            "alt_site_resi": "189",
            "alt_site_label": "GLU189",
        }
        fields.update(overrides)
        return fields

    def test_additional_site_reconstruction_keeps_its_own_counts(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            idle = parse_job(
                "reconstruct",
                self._form(root, **self._additional(alt_n_atoms="0", alt_density_cutoff="nope")),
                {},
                root,
            )
            cfg = parse_job(
                "reconstruct",
                self._form(
                    root,
                    **self._additional(
                        reconstruct_additional_site="on",
                        alt_n_atoms="3",
                        alt_density_cutoff="1.5",
                        alt_candidate_atoms="all",
                    ),
                ),
                {},
                root,
            )
            with self.assertRaises(FormError):
                parse_job(
                    "reconstruct",
                    self._form(
                        root,
                        **self._additional(
                            reconstruct_additional_site="on",
                            alt_n_atoms="0",
                            alt_density_cutoff="1.5",
                        ),
                    ),
                    {},
                    root,
                )
            with self.assertRaises(FormError):
                parse_job(
                    "reconstruct",
                    self._form(
                        root,
                        **self._additional(
                            reconstruct_additional_site="on",
                            alt_n_atoms="1",
                            alt_density_cutoff="noise",
                        ),
                    ),
                    {},
                    root,
                )
        self.assertIsNone(idle["additional_reconstruction"])
        self.assertEqual(idle["n_atoms"], 2)
        self.assertEqual(cfg["n_atoms"], 2)
        self.assertEqual(cfg["density_cutoff"], 0.0)
        self.assertEqual(cfg["candidate_atoms"], "missing")
        self.assertEqual(
            cfg["additional_reconstruction"],
            {"n_atoms": 3, "density_cutoff": 1.5, "candidate_atoms": "all"},
        )
        self.assertEqual(cfg["additional_site"]["chain"], "A")
        self.assertEqual(cfg["additional_site"]["resi"], 189)

    def test_every_reference_atom_can_be_made_eligible(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            with self.assertRaises(FormError):
                parse_job("reconstruct", self._form(root, candidate_atoms="waters"), {}, root)
            cfg = parse_job("reconstruct", self._form(root, candidate_atoms="all"), {}, root)
        self.assertEqual(cfg["candidate_atoms"], "all")

    def test_even_neighborhood_and_a_non_pdb_model_are_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            with self.assertRaises(FormError):
                parse_job("reconstruct", self._form(root, neighborhood_size="4"), {}, root)
            cif = root / "model.cif"
            cif.write_text("data_x\n")
            with self.assertRaises(FormError):
                parse_job("reconstruct", self._form(root, path_dark_pdb=str(cif)), {}, root)

    def test_the_omit_map_form_does_not_gain_reconstruction_fields(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            form = self._form(root)
            form["path_light_pdb"] = form["path_dark_pdb"]
            cfg = parse_job("refinement", form, {}, root)
        self.assertNotIn("n_atoms", cfg)
        self.assertNotIn("restore_links", cfg)
        self.assertNotIn("link_records", cfg)
        self.assertNotIn("density_cutoff", cfg)
        self.assertNotIn("geometry_bonds", cfg)
        self.assertNotIn("n_check_map", cfg)
        self.assertNotIn("harmonic_added", cfg)
        self.assertEqual(cfg["harmonic_atoms"], [])
        self.assertEqual(cfg["harmonic_sigma"], 0.1)
        self.assertNotIn("candidate_atoms", cfg)
        self.assertFalse(cfg["harmonic_protein"])
        self.assertEqual(cfg["harmonic_protein_sigma"], 0.1)


class RefmacRfactorTests(unittest.TestCase):
    def test_the_final_column_is_preferred_over_the_initial_value(self):
        with tempfile.TemporaryDirectory() as tmp:
            log = Path(tmp) / "refmac.log"
            log.write_text(
                "$TABLE: Rfactor analysis, stats vs cycle :\n"
                "$$ Ncyc Rfact Rfree $$\n"
                "$$ 0 0.2102 0.2508 $$\n"
                " 1 0.1631 0.2185\n"
                "$$\n"
                "$TEXT:Result: $$ Final results $$\n"
                " Initial Final\n"
                " R factor 0.2102 0.1631\n"
                " R free 0.2508 0.2185\n"
                " $$\n",
                encoding="utf-8",
            )
            r_factor, r_free = read_refmac_rfactors(log)
            self.assertAlmostEqual(r_factor, 0.1631)
            self.assertAlmostEqual(r_free, 0.2185)

    def test_the_last_cycle_row_is_used_when_the_summary_is_absent(self):
        with tempfile.TemporaryDirectory() as tmp:
            log = Path(tmp) / "refmac.log"
            log.write_text(
                "Rfactor analysis, stats vs cycle :\n"
                "$$ Ncyc Rfact Rfree $$\n"
                " 0 0.4065 0.2789\n"
                " 10 0.3615 0.2401\n"
                "$$\n",
                encoding="utf-8",
            )
            r_factor, r_free = read_refmac_rfactors(log)
            self.assertAlmostEqual(r_factor, 0.3615)
            self.assertAlmostEqual(r_free, 0.2401)

    def test_a_missing_log_has_no_r_factors(self):
        self.assertEqual(read_refmac_rfactors(Path("/no/such/refmac.log")), (None, None))
        self.assertIsNone(read_refmac_refinement(Path("/no/such/refmac.log")))

    def test_each_cycle_is_kept_and_a_later_table_is_not(self):
        with tempfile.TemporaryDirectory() as tmp:
            log = Path(tmp) / "refmac.log"
            log.write_text(
                "$TABLE: Rfactor analysis, stats vs cycle :\n"
                "$GRAPHS: Rfactor analysis, stats vs cycle :A:1,2,3:\n"
                ":Rfactor:0|0.5:\n"
                "$$ Ncyc Rfact Rfree $$\n"
                "$$ 0 0.3000 0.3300 $$\n"
                " 2 0.2500 0.2800\n"
                "$$\n"
                "$TABLE: Rms deviations from ideal values vs cycle :\n"
                "$$ Ncyc rmsBOND zBOND $$\n"
                " 1 0.0200 1.1000\n"
                "$$\n"
                "$TEXT:Result: $$ Final results $$\n"
                " Initial Final\n"
                " R factor 0.3000 0.2500\n"
                " R free 0.3300 0.2800\n"
                " $$\n",
                encoding="utf-8",
            )
            parsed = read_refmac_refinement(log)
        self.assertEqual([row["cycle"] for row in parsed["series"]], [0, 2])
        self.assertAlmostEqual(parsed["r_initial"], 0.3000)
        self.assertAlmostEqual(parsed["r_final"], 0.2500)
        self.assertAlmostEqual(parsed["rfree_initial"], 0.3300)
        self.assertAlmostEqual(parsed["rfree_final"], 0.2800)
        self.assertEqual(parsed["cycles"], 2)
        self.assertAlmostEqual(parsed["series"][0]["r_factor"], 0.3000)
        self.assertAlmostEqual(parsed["series"][1]["r_free"], 0.2800)

    def test_a_log_without_a_free_set_leaves_free_r_empty(self):
        with tempfile.TemporaryDirectory() as tmp:
            log = Path(tmp) / "refmac.log"
            log.write_text(
                "Rfactor analysis, stats vs cycle :\n"
                "$$ Ncyc Rfact $$\n"
                " 0 0.4065\n"
                " 3 0.3615\n"
                "$$\n",
                encoding="utf-8",
            )
            parsed = read_refmac_refinement(log)
        self.assertEqual(parsed["cycles"], 3)
        self.assertAlmostEqual(parsed["r_initial"], 0.4065)
        self.assertAlmostEqual(parsed["r_final"], 0.3615)
        self.assertIsNone(parsed["rfree_initial"])
        self.assertIsNone(parsed["rfree_final"])
        self.assertIsNone(parsed["series"][1]["r_free"])


class CoordinateRmsdTests(unittest.TestCase):
    def test_matching_atoms_are_compared_without_superposition(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            initial = root / "initial.pdb"
            final = root / "final.pdb"
            initial.write_text(
                _pdb_line(1, "MN1", 0, 0, 0, "MN") + "\n"
                + _pdb_line(2, "O5", 1, 0, 0, "O") + "\n"
                + "END\n"
            )
            final.write_text(
                _pdb_line(1, "MN1", 3, 4, 0, "MN") + "\n"
                + _pdb_line(2, "O5", 1, 0, 0, "O") + "\n"
                + _pdb_line(3, "CA1", 9, 9, 9, "CA") + "\n"
                + "END\n"
            )
            rmsd, count = coordinate_rmsd(initial, final)
        self.assertEqual(count, 2)
        self.assertAlmostEqual(rmsd, math.sqrt(25 / 2))

    def test_a_different_altloc_is_not_the_same_atom(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            initial = root / "initial.pdb"
            final = root / "final.pdb"
            initial.write_text(_pdb_line(1, "MN1", 0, 0, 0, "MN", alt=" ") + "\nEND\n")
            final.write_text(_pdb_line(1, "MN1", 1, 0, 0, "MN", alt="A") + "\nEND\n")
            rmsd, count = coordinate_rmsd(initial, final)
        self.assertIsNone(rmsd)
        self.assertEqual(count, 0)

    def test_an_mmcif_omit_model_matches_the_refined_pdb(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            initial = root / "omit.cif"
            final = root / "refined.pdb"
            initial.write_text(
                "data_x\n"
                "loop_\n"
                "_atom_site.group_PDB\n"
                "_atom_site.id\n"
                "_atom_site.type_symbol\n"
                "_atom_site.label_atom_id\n"
                "_atom_site.label_alt_id\n"
                "_atom_site.label_comp_id\n"
                "_atom_site.label_asym_id\n"
                "_atom_site.label_seq_id\n"
                "_atom_site.auth_asym_id\n"
                "_atom_site.auth_seq_id\n"
                "_atom_site.Cartn_x\n"
                "_atom_site.Cartn_y\n"
                "_atom_site.Cartn_z\n"
                "_atom_site.occupancy\n"
                "HETATM 1 MN MN1 . OEX A . A 416 0.000 0.000 0.000 1.00\n"
            )
            final.write_text(_pdb_line(1, "MN1", 0, 3, 4, "MN") + "\nEND\n")
            rmsd, count = coordinate_rmsd(initial, final)
        self.assertEqual(count, 1)
        self.assertAlmostEqual(rmsd, 5.0)


class OmitRefinementSummaryTests(unittest.TestCase):
    def _pair(self, root: Path):
        initial = root / "initial.pdb"
        final = root / "final.pdb"
        initial.write_text(_pdb_line(1, "MN1", 0, 0, 0, "MN") + "\nEND\n")
        final.write_text(_pdb_line(1, "MN1", 0, 0, 0.3, "MN") + "\nEND\n")
        log = root / "model_vs_data_refmac4.log"
        log.write_text(
            "Rfactor analysis, stats vs cycle :\n"
            "$$ Ncyc Rfact Rfree $$\n"
            " 0 0.2102 0.2508\n"
            " 4 0.1631 0.2185\n"
            "$$\n",
            encoding="utf-8",
        )
        return initial, final, log

    def test_zero_cycles_have_no_summary(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            initial, final, log = self._pair(root)
            self.assertIsNone(omit_refinement_summary(0, log, initial, final))

    def test_the_summary_uses_the_log_and_the_coordinate_shift(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            initial, final, log = self._pair(root)
            summary = omit_refinement_summary(4, log, initial, final)
        self.assertEqual(summary["cycles"], 4)
        self.assertAlmostEqual(summary["r_initial"], 0.2102)
        self.assertAlmostEqual(summary["r_final"], 0.1631)
        self.assertAlmostEqual(summary["rfree_initial"], 0.2508)
        self.assertAlmostEqual(summary["rfree_final"], 0.2185)
        self.assertAlmostEqual(summary["rmsd"], 0.3)
        self.assertEqual(summary["rmsd_atoms"], 1)
        self.assertEqual([row["cycle"] for row in summary["series"]], [0, 4])
        self.assertEqual(summary["shifts"], [])

    def test_positional_shifts_follow_each_cycle_and_keep_the_accepted_step(self):
        with tempfile.TemporaryDirectory() as tmp:
            log = Path(tmp) / "refmac.log"
            log.write_text(
                "     CGMAT cycle number =        1\n"
                " average, maximum and rms of positional shifts"
                "    1.00000000E-03   0.900000000       9.00000000E-03\n"
                " average, maximum and rms of positional shifts"
                "    5.48225808E-06   1.55986476       6.55297516E-03\n"
                "     CGMAT cycle number =        2\n"
                " average, maximum and rms of positional shifts"
                "   -1.22520009E-06  0.151945159       2.09373562E-03\n",
                encoding="utf-8",
            )
            parsed = read_refmac_refinement(log)
        self.assertEqual([row["cycle"] for row in parsed["shifts"]], [1, 2])
        self.assertAlmostEqual(parsed["shifts"][0]["average"], 5.48225808e-06)
        self.assertAlmostEqual(parsed["shifts"][0]["maximum"], 1.55986476)
        self.assertAlmostEqual(parsed["shifts"][0]["rms"], 6.55297516e-03)
        self.assertAlmostEqual(parsed["shifts"][1]["average"], -1.22520009e-06)
        self.assertAlmostEqual(parsed["shifts"][1]["maximum"], 0.151945159)
        self.assertAlmostEqual(parsed["shifts"][1]["rms"], 2.09373562e-03)

    def test_shift_lines_without_cycle_numbers_are_numbered_from_one(self):
        with tempfile.TemporaryDirectory() as tmp:
            log = Path(tmp) / "refmac.log"
            log.write_text(
                "average, maximum and rms of positional shifts 0.1 0.4 0.2\n"
                "average, maximum and rms of positional shifts 0.05 0.2 0.1\n",
                encoding="utf-8",
            )
            parsed = read_refmac_refinement(log)
        self.assertEqual(
            [(row["cycle"], row["average"], row["maximum"], row["rms"]) for row in parsed["shifts"]],
            [(1, 0.1, 0.4, 0.2), (2, 0.05, 0.2, 0.1)],
        )

    def test_a_reconstruction_iteration_does_not_build_the_omit_summary(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            initial, final, log = self._pair(root)
            notes = []
            summary = _omit_model_refinement(
                {
                    "refmac_ncyc": 4,
                    "n_atoms": 2,
                    "dark_id": "model",
                    "light_id": "data",
                },
                root,
                initial,
                final,
                notes.append,
            )
        self.assertIsNone(summary)
        self.assertEqual(notes, [])

    def test_the_omit_page_reports_the_summary(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            initial, final, log = self._pair(root)
            notes = []
            summary = _omit_model_refinement(
                {"refmac_ncyc": 4, "dark_id": "model", "light_id": "data"},
                root,
                initial,
                final,
                notes.append,
            )
        self.assertEqual(summary["cycles"], 4)
        self.assertTrue(any(line.startswith("Refinement cycles:") for line in notes))
        self.assertTrue(any("0.2102" in line and "0.1631" in line for line in notes))
        self.assertTrue(any(line.startswith("Coordinate RMSD") for line in notes))

    def test_the_omit_page_keeps_a_place_for_the_summary_under_the_viewer(self):
        import importlib.util

        module_path = Path(__file__).resolve().parents[1] / "xfel-app.py"
        spec = importlib.util.spec_from_file_location("xfel_app_refinement_summary", module_path)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        client = module.app.test_client()
        page = client.get("/workflow/refinement")
        html = page.get_data(as_text=True)
        self.assertIn('id="refinement-summary"', html)
        self.assertIn("root-mean-square distance", html)
        viewer = html.find('id="viewer"')
        summary = html.find('id="refinement-summary"')
        self.assertGreater(viewer, 0)
        self.assertGreater(summary, viewer)
        self.assertNotIn('id="refinement-summary"', client.get("/workflow/reconstruct").get_data(as_text=True))
        job_id = "e" * 32
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            module._JOBS[job_id] = {
                "id": job_id,
                "status": "succeeded",
                "workflow": "refinement",
                "created": 0,
                "log_path": str(root / "log.txt"),
                "result": {
                    "caption": "done",
                    "output_dir": str(root),
                    "final_map": str(root / "map.ccp4"),
                    "fragment": str(root / "fragment.ccp4"),
                    "pymol_script": str(root / "scene.pml"),
                    "figure": str(root / "figure.png"),
                    "files": [],
                    "refinement": {
                        "cycles": 4,
                        "r_initial": 0.21,
                        "r_final": 0.16,
                        "rfree_initial": 0.25,
                        "rfree_final": 0.22,
                        "rmsd": 0.3,
                        "rmsd_atoms": 1,
                        "series": [{"cycle": 0, "r_factor": 0.21, "r_free": 0.25}],
                    },
                },
            }
            try:
                payload = client.get(f"/api/jobs/{job_id}").get_json()
            finally:
                module._JOBS.pop(job_id, None)
                module._job_path(job_id).unlink(missing_ok=True)
        self.assertEqual(payload["result"]["refinement"]["cycles"], 4)
        self.assertAlmostEqual(payload["result"]["refinement"]["rmsd"], 0.3)


class PymolScriptTests(unittest.TestCase):
    def test_the_script_is_saved_and_pymol_runs_only_when_a_png_is_requested(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fragment = root / "fragment.ccp4"
            _spike_map(fragment)
            model = root / "model.pdb"
            model.write_text(_pdb_line(1, "MN1", 16, 16, 16, "MN") + "\nEND\n")
            session = Ccp4Session.__new__(Ccp4Session)
            session.output_dir = root
            session.pymol = Path("pymol")
            messages = []
            session._sink = messages.append
            called = []

            def run_command(*args, **kwargs):
                called.append(args)

            session.run_command = run_command
            pml = root / "scene.pml"
            png = root / "scene.png"
            common = dict(
                fragment=fragment,
                model_pdb=model,
                map_name="DIFF",
                png_path=png,
                pml_path=pml,
                site_chain="A",
                site_resi=416,
                extra_residues=[],
                positive_levels=[3.5],
                negative_levels=[3.5],
                positive_colors=["green"],
                negative_colors=["red"],
                contour_mode="sigma",
                surface="mesh",
                carve=3.0,
                show_oec_bonds=False,
                draw_distances=False,
                oec_pairs=[],
                png_width=800,
                png_height=600,
                ray_trace=True,
                geometry_bonds=False,
            )
            session.render_figure(**common, render_png=False)
            self.assertTrue(pml.is_file())
            self.assertIn('load "', pml.read_text())
            render = pml.with_name("scene_render.pml")
            self.assertTrue(render.is_file())
            self.assertIn("png ", render.read_text())
            self.assertFalse(png.is_file())
            self.assertEqual(called, [])
            self.assertTrue(any("PyMOL was not run" in line for line in messages))

            png.write_bytes(b"\x89PNG\r\n\x1a\n")
            session.render_figure(**common, render_png=True)
            self.assertEqual(len(called), 1)
            self.assertEqual(called[0][0][0], "pymol")

    def test_the_saved_png_is_offered_only_when_the_file_exists(self):
        import importlib.util

        module_path = Path(__file__).resolve().parents[1] / "xfel-app.py"
        spec = importlib.util.spec_from_file_location("xfel_app_figure", module_path)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        job_id = "d" * 32
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            figure = root / "figure.png"
            module._JOBS[job_id] = {
                "id": job_id,
                "status": "paused",
                "workflow": "reconstruct",
                "created": 0,
                "log_path": str(root / "log.txt"),
                "result": {
                    "caption": "paused",
                    "output_dir": str(root),
                    "final_map": str(root / "map.ccp4"),
                    "fragment": str(root / "fragment.ccp4"),
                    "pymol_script": str(root / "scene.pml"),
                    "figure": str(figure),
                    "files": [],
                    "view_id": "checkpoint-1",
                    "checkpoint": True,
                    "iteration": 1,
                },
            }
            client = module.app.test_client()
            try:
                missing = client.get(f"/api/jobs/{job_id}")
                self.assertEqual(missing.status_code, 200)
                self.assertIsNone(missing.get_json()["result"]["figure_url"])
                figure.write_bytes(b"\x89PNG\r\n\x1a\n")
                present = client.get(f"/api/jobs/{job_id}")
                self.assertEqual(
                    present.get_json()["result"]["figure_url"],
                    f"/api/jobs/{job_id}/figure",
                )
            finally:
                module._JOBS.pop(job_id, None)
                module._job_path(job_id).unlink(missing_ok=True)


class ReconstructionInputTests(unittest.TestCase):
    def test_both_sites_and_the_form_are_saved(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp)
            reference = run / "reference.pdb"
            write_reconstruction_inputs(
                run,
                {
                    "output_dir": run,
                    "site_chain": "A",
                    "site_resi": 602,
                    "site_label": "OEX",
                    "map_center": "residue",
                    "map_center_xyz": None,
                    "extra_residues": [
                        {"chain": "A", "resi": 170, "label": "ASP"},
                    ],
                    "n_atoms": 27,
                    "density_cutoff": 4.0,
                    "candidate_atoms": "missing",
                    "files": {"light_pdb": reference},
                    "additional_site": {
                        "chain": "a",
                        "resi": 602,
                        "label": "OEO",
                        "map_center": "xyz",
                        "map_center_xyz": (1.0, 2.0, 3.5),
                        "extra_residues": [
                            {"chain": "a", "resi": 170, "label": "ASP"},
                            {"chain": "A", "resi": 189, "label": "GLU"},
                        ],
                    },
                    "additional_reconstruction": {
                        "n_atoms": 12,
                        "density_cutoff": 3.5,
                        "candidate_atoms": "all",
                    },
                },
            )
            sites = json.loads((run / "inputs" / "sites.json").read_text())
            form = json.loads((run / "inputs" / "form_inputs.json").read_text())
            write_reconstruction_inputs(
                run,
                {
                    "site_chain": "A",
                    "site_resi": 602,
                    "additional_site": {
                        "chain": "a",
                        "resi": 189,
                        "extra_residues": [{"chain": "a", "resi": 1}],
                    },
                },
            )
            kept = json.loads((run / "inputs" / "sites.json").read_text())
        self.assertEqual([site["index"] for site in sites["sites"]], [0, 1])
        self.assertEqual(sites["sites"][0]["chain"], "A")
        self.assertEqual(sites["sites"][0]["extra_residues"], [{"chain": "A", "resi": 170, "label": "ASP"}])
        self.assertEqual(sites["sites"][1]["chain"], "a")
        self.assertEqual(sites["sites"][1]["map_center_xyz"], [1.0, 2.0, 3.5])
        self.assertTrue(sites["sites"][1]["reconstructed"])
        self.assertEqual(sites["sites"][1]["n_atoms"], 12)
        self.assertEqual(
            sites["sites"][1]["extra_residues"],
            [
                {"chain": "a", "resi": 170, "label": "ASP"},
                {"chain": "A", "resi": 189, "label": "GLU"},
            ],
        )
        self.assertEqual(form["files"]["light_pdb"], str(reference))
        self.assertEqual(form["site_chain"], "A")
        self.assertFalse(kept["sites"][1]["reconstructed"])
        self.assertNotIn("n_atoms", kept["sites"][1])
