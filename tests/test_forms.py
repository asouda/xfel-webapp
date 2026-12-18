import gzip
import struct
import tempfile
import unittest
from io import BytesIO
from pathlib import Path
from unittest.mock import patch

from werkzeug.datastructures import FileStorage

from xfel_web.ccp4 import (
    ccp4_map_center,
    choose_resolution,
    copy_ccp4_header_statistics,
    delta_b_tag,
    fft_grid_resolution,
    format_pymol_view,
    grid_res_tag,
    ngl_to_pymol_view,
    pad_map_around_model,
    pymol_scene_links,
    residue_conformers,
    selection_coordinates,
    view_frame_half_widths,
    viewer_pymol_text,
)
from xfel_web.forms import (
    FormError,
    decompress_gzip,
    parse_angle_restraints,
    parse_dihedral_restraints,
    parse_distance_restraints,
    parse_exclude_restraints,
    parse_vdw_exclude_pairs,
    parse_harmonic_atoms,
    parse_extra_residues,
    parse_job,
    parse_viewer_sigma,
    resolve_input_file,
)
from xfel_web.pipelines import (
    _viewer_scene,
    amplitude_cad_keywords,
    amplitude_pair,
    free_column,
    has_observed_intensities,
    initial_viewer_sigma,
    install_reflection_mtz,
    intensity_truncate_args,
    is_reflection_mtz,
    refmac_amplitude_cad_keywords,
    refmac_keywords,
    run_refinement,
)
from xfel_web.restraints import external_angle_keywords, external_dihedral_keywords, external_distance_keywords


def _pdb_line(serial, name, x, y, z, element):
    line = [" "] * 80
    line[0:6] = list("HETATM")
    line[6:11] = list(f"{serial:5d}")
    line[12:16] = list(f"{name:>4}")
    line[17:20] = list("OEY")
    line[21] = "A"
    line[22:26] = list(f"{416:4d}")
    line[30:38] = list(f"{x:8.3f}")
    line[38:46] = list(f"{y:8.3f}")
    line[46:54] = list(f"{z:8.3f}")
    line[54:60] = list(f"{1.0:6.2f}")
    line[60:66] = list(f"{20.0:6.2f}")
    line[76:78] = list(f"{element:>2}")
    return "".join(line) + "\n"


class ParseTests(unittest.TestCase):
    def test_resolution_intersection(self):
        low, high = choose_resolution("sf", 99, 1, [(30.0, 2.0), (20.0, 2.1)])
        self.assertEqual((low, high), (20.0, 2.1))

    def test_explicit_resolution_rejects_inverted_shell(self):
        with self.assertRaises(ValueError):
            choose_resolution("explicit", 1.5, 2.0, [])

    def test_fft_grid_extends_only_to_a_finer_limit(self):
        self.assertEqual(fft_grid_resolution(30, 1.89, None), 1.89)
        self.assertEqual(fft_grid_resolution(30, 1.89, 1.2), 1.2)
        self.assertEqual(fft_grid_resolution(30, 1.89, 1.89), 1.89)
        self.assertEqual(grid_res_tag(30, 1.89, 1.89), "30p00-1p89")
        self.assertEqual(grid_res_tag(30, 1.89, 1.2), "30p00-1p89_grid1p20")
        with self.assertRaises(ValueError):
            fft_grid_resolution(30, 1.89, 2.5)
        with self.assertRaises(ValueError):
            fft_grid_resolution(30, 1.89, 40)

    def test_mapmask_keeps_asymmetric_unit_sigma(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "asu.ccp4"
            dest = root / "padded.ccp4"
            header = bytearray(1024)
            header[19 * 4 : 22 * 4] = b"aminamaxmean"
            header[54 * 4 : 55 * 4] = b"rms!"
            source.write_bytes(header)
            dest.write_bytes(b"\x11" * 1024)
            copy_ccp4_header_statistics(source, dest)
            written = dest.read_bytes()
        self.assertEqual(written[19 * 4 : 22 * 4], b"aminamaxmean")
        self.assertEqual(written[54 * 4 : 55 * 4], b"rms!")
        self.assertEqual(written[0:4], b"\x11" * 4)

    def test_map_center_matches_the_viewer_grid_box(self):
        def write_map(path, *, ncstart, nrstart, nsstart, mapc, mapr, maps, origin):
            raw = bytearray(1024)
            ints = {
                0: 10, 1: 10, 2: 10, 3: 2,
                4: ncstart, 5: nrstart, 6: nsstart,
                7: 100, 8: 100, 9: 100,
                16: mapc, 17: mapr, 18: maps,
            }
            for index, value in ints.items():
                struct.pack_into("<i", raw, index * 4, value)
            for index, value in enumerate((100.0, 200.0, 300.0, 90.0, 90.0, 90.0), start=10):
                struct.pack_into("<f", raw, index * 4, value)
            for index, value in enumerate(origin, start=49):
                struct.pack_into("<f", raw, index * 4, value)
            path.write_bytes(raw)

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            straight = root / "straight.ccp4"
            write_map(straight, ncstart=0, nrstart=20, nsstart=0, mapc=1, mapr=2, maps=3, origin=(0.0, 0.0, 0.0))
            straight_center = ccp4_map_center(straight)
            self.assertAlmostEqual(straight_center[0], 4.5)
            self.assertAlmostEqual(straight_center[1], 49.0)
            self.assertAlmostEqual(straight_center[2], 13.5)
            swapped = root / "swapped.ccp4"
            write_map(
                swapped,
                ncstart=0, nrstart=20, nsstart=0,
                mapc=2, mapr=3, maps=1,
                origin=(1.5, -2.0, 0.25),
            )
            center = ccp4_map_center(swapped)
        self.assertAlmostEqual(center[0], 4.5 + 1.5)
        self.assertAlmostEqual(center[1], 4.5 * 2 - 2.0)
        self.assertAlmostEqual(center[2], 24.5 * 3 + 0.25)

    def test_figure_frame_stays_centered_on_the_map(self):
        self.assertEqual(view_frame_half_widths([], (1.0, 2.0, 3.0), 3.0), (3.0, 3.0, 3.0))
        self.assertEqual(
            view_frame_half_widths([(0.0, 5.0, 1.0), (4.0, 0.0, 1.0)], (1.0, 2.0, 3.0), 3.0),
            (3.0, 3.0, 2.0),
        )
        with tempfile.TemporaryDirectory() as tmp:
            pdb = Path(tmp) / "site.pdb"
            pdb.write_text(
                "\n".join([
                    "HETATM    1  C   OEC A 416       0.000   0.000   0.000  1.00 20.00           C",
                    "HETATM    2  N   OEC A 416       2.000   0.000   0.000  1.00 20.00           N",
                    "HETATM    3  O   GLU A 189       9.000   1.000   0.000  1.00 20.00           O",
                    "HETATM    4  C   OEC B 416       8.000   8.000   8.000  1.00 20.00           C",
                    "END",
                    "",
                ])
            )
            coords = selection_coordinates(pdb, "A", 416, [{"chain": "A", "resi": 189, "label": "GLU"}])
        self.assertEqual(coords, [(0.0, 0.0, 0.0), (2.0, 0.0, 0.0), (9.0, 1.0, 0.0)])

    def test_delta_b_tag(self):
        self.assertEqual(delta_b_tag(-40), "dB-40")
        self.assertEqual(delta_b_tag(-12.5), "dB-12p5")

    def test_pymol_script_links(self):
        path = Path(__file__).with_name("_scene.pml")
        path.write_text(
            "\n".join([
                'load "/tmp/out/extended_OEC_A416_10A.map", DIFF',
                'load "/tmp/out/model.pdb", xyz',
                "select site, xyz and chain A and resi 416",
                "select GLU189, xyz and chain A and resi 189",
                "bond site and name MN1, site and name O1",
                "distance d_mn1_o5, site and name MN1, site and name O5",
                "distance d_mn1_GLU189_B, site and name MN1, GLU189 and alt B and name OE2",
                "isosurface map_2, TWOFOFC, 2.000000, carve_sel, carve=3.00",
            ]) + "\n"
        )
        try:
            links = pymol_scene_links(path)
        finally:
            path.unlink(missing_ok=True)
        self.assertEqual(links["map"], "/tmp/out/extended_OEC_A416_10A.map")
        self.assertEqual(links["bonds"], [{
            "a": {"chain": "A", "resi": 416, "atom": "MN1"},
            "b": {"chain": "A", "resi": 416, "atom": "O1"},
        }])
        self.assertEqual(links["distances"][1]["b"]["alt"], "B")
        self.assertEqual(links["distances"][1]["b"]["atom"], "OE2")
        self.assertEqual(links["carve"], 3.0)

    def test_residue_lines(self):
        extras = parse_extra_residues("A 189 GLU189\n# comment\n")
        self.assertEqual(extras, [{"chain": "A", "resi": 189, "label": "GLU189"}])
        self.assertEqual(
            parse_distance_restraints([
                ("A 416 MN1", "A 416 O5", "", ""),
                ("A 602 MN4", "A 602 O5", "2.4", "0.5"),
                ("", "", "", ""),
            ]),
            [
                {
                    "atom1": {"chain": "A", "resi": 416, "name": "MN1"},
                    "atom2": {"chain": "A", "resi": 416, "name": "O5"},
                    "distance": None,
                    "sigma": None,
                },
                {
                    "atom1": {"chain": "A", "resi": 602, "name": "MN4"},
                    "atom2": {"chain": "A", "resi": 602, "name": "O5"},
                    "distance": 2.4,
                    "sigma": 0.5,
                },
            ],
        )
        self.assertEqual(
            parse_angle_restraints([("A 416 MN3", "A 416 O5", "A 189 MN4", "109.5", "")]),
            [{
                "atom1": {"chain": "A", "resi": 416, "name": "MN3"},
                "vertex": {"chain": "A", "resi": 416, "name": "O5"},
                "atom3": {"chain": "A", "resi": 189, "name": "MN4"},
                "angle_deg": 109.5,
                "sigma_deg": None,
            }],
        )
        self.assertEqual(
            parse_dihedral_restraints([("A 416 MN1", "A 416 O5", "A 416 MN4", "A 189 CA", "180", "10")]),
            [{
                "atoms": [
                    {"chain": "A", "resi": 416, "name": "MN1"},
                    {"chain": "A", "resi": 416, "name": "O5"},
                    {"chain": "A", "resi": 416, "name": "MN4"},
                    {"chain": "A", "resi": 189, "name": "CA"},
                ],
                "angle_deg": 180.0,
                "sigma_deg": 10.0,
            }],
        )
        with self.assertRaises(FormError):
            parse_distance_restraints([("MN1", "A 416 O5", "", "")])
        self.assertEqual(
            parse_exclude_restraints("A 416 *\n# comment\na 189 ca, cb CG\n"),
            [("A", 416, ("*",)), ("a", 189, ("CA", "CB", "CG"))],
        )
        with self.assertRaises(FormError):
            parse_extra_residues("AB 189")
        with self.assertRaises(FormError):
            parse_exclude_restraints("A 416 * CA")
        with self.assertRaises(FormError):
            parse_exclude_restraints("AA 416 *")
        self.assertEqual(
            parse_vdw_exclude_pairs([
                ("A 416 MN1", "A 416 O5"),
                ("a 189 OE2", "B 601 CA"),
                ("", ""),
            ]),
            [
                {
                    "atom1": {"chain": "A", "resi": 416, "name": "MN1"},
                    "atom2": {"chain": "A", "resi": 416, "name": "O5"},
                },
                {
                    "atom1": {"chain": "a", "resi": 189, "name": "OE2"},
                    "atom2": {"chain": "B", "resi": 601, "name": "CA"},
                },
            ],
        )
        with self.assertRaises(FormError):
            parse_vdw_exclude_pairs([("A 416 MN1", "A 416 mn1")])
        with self.assertRaises(FormError):
            parse_vdw_exclude_pairs([
                ("A 416 MN1", "A 416 O5"),
                ("A 416 O5", "A 416 MN1"),
            ])

    def test_viewer_sigma_range(self):
        self.assertEqual(parse_viewer_sigma({"viewer_sigma_min": "-5", "viewer_sigma_max": "5"}), (-5.0, 5.0))
        self.assertEqual(initial_viewer_sigma(-5, 5, [3, 4, 5], [3, 4, 5]), 3)
        self.assertEqual(initial_viewer_sigma(1, 5, [2, 3.5]), 2)
        self.assertEqual(initial_viewer_sigma(4.5, 8, [3, 4, 5]), 5)
        self.assertEqual(initial_viewer_sigma(-4, -1, [3, 4, 5]), -2.5)
        with self.assertRaises(FormError):
            parse_viewer_sigma({"viewer_sigma_min": "5", "viewer_sigma_max": "-5"})
        with self.assertRaises(FormError):
            parse_viewer_sigma({"viewer_sigma_min": "2", "viewer_sigma_max": "2"})

    def test_viewer_scene_uses_sigma_range(self):
        scene = _viewer_scene(
            model_pdb=Path("model.pdb"),
            fragment=Path("fragment.map"),
            cfg={
                "site_chain": "A",
                "site_resi": 416,
                "extra_residues": [],
                "positive_levels": [3, 4, 5],
                "negative_levels": [3, 4, 5],
                "contour_mode": "sigma",
                "surface": "mesh",
                "viewer_sigma_min": -5,
                "viewer_sigma_max": 5,
            },
            positive_colors=["blue"],
            negative_colors=["red"],
        )
        self.assertEqual(scene["sigma_min"], -5)
        self.assertEqual(scene["sigma_max"], 5)
        self.assertEqual(scene["sigma"], 3)
        self.assertEqual(scene["positive_levels"], [3, 4, 5])
        self.assertNotIn("light_model", scene)
        light = _viewer_scene(
            model_pdb=Path("model.pdb"),
            fragment=Path("fragment.map"),
            cfg={
                "site_chain": "A",
                "site_resi": 416,
                "extra_residues": [],
                "positive_levels": [3.5],
                "negative_levels": [3.5],
                "contour_mode": "sigma",
                "surface": "mesh",
                "viewer_sigma_min": -5,
                "viewer_sigma_max": 5,
            },
            positive_colors=["blue"],
            negative_colors=["red"],
            light_pdb=Path("/data/6w1v.cif"),
        )
        self.assertEqual(light["light_model"], "/data/6w1v.cif")
        self.assertEqual(light["light_model_ext"], "cif")

    def test_gzip_inputs_are_decompressed_with_gunzip(self):
        plain = b"data_test\n_entry.id 9z35\n"
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "9z35-sf.cif.gz"
            with gzip.open(source, "wb") as handle:
                handle.write(plain)
            plain_pdb = root / "model.pdb"
            plain_pdb.write_bytes(b"END\n")
            dest = decompress_gzip(source, root / "out", "structure factors", dest_name=source.name)
            self.assertEqual(dest.name, "9z35-sf.cif")
            self.assertEqual(dest.read_bytes(), plain)
            self.assertTrue(source.is_file())
            owned = root / "out" / "owned.cif.gz"
            owned.parent.mkdir(exist_ok=True)
            with gzip.open(owned, "wb") as handle:
                handle.write(plain)
            expanded = decompress_gzip(owned, owned.parent, "structure factors")
            self.assertEqual(expanded.read_bytes(), plain)
            self.assertFalse(owned.exists())
            kept = decompress_gzip(plain_pdb, root / "out", "coordinates")
            self.assertEqual(kept, plain_pdb)
            output = root / "job"
            output.mkdir()
            plain_cif = root / "9z35-sf.cif"
            plain_cif.write_bytes(plain)
            self.assertEqual(
                resolve_input_file({"path_sf": str(plain_cif)}, {}, "sf", "structure factors", output, root),
                plain_cif.resolve(),
            )
            self.assertEqual(
                resolve_input_file({"path_pdb": str(plain_pdb)}, {}, "pdb", "coordinates", output, root),
                plain_pdb.resolve(),
            )
            gzip_named_pdb = root / "still.pdb"
            with gzip.open(gzip_named_pdb, "wb") as handle:
                handle.write(b"END\n")
            compressed_bytes = gzip_named_pdb.read_bytes()
            self.assertEqual(
                resolve_input_file({"path_pdb": str(gzip_named_pdb)}, {}, "pdb", "coordinates", output, root),
                gzip_named_pdb.resolve(),
            )
            self.assertEqual(gzip_named_pdb.read_bytes(), compressed_bytes)
            upload = FileStorage(stream=BytesIO(b"END\n"), filename="model.pdb")
            saved = resolve_input_file({}, {"file_pdb": upload}, "pdb", "coordinates", output, root)
            self.assertEqual(saved.read_bytes(), b"END\n")
            self.assertTrue(saved.name.endswith(".pdb"))
            self.assertFalse(saved.name.lower().endswith(".gz"))
            resolved = resolve_input_file(
                {"path_sf": str(source)},
                {},
                "sf",
                "structure factors",
                output,
                root,
            )
            self.assertEqual(resolved.read_bytes(), plain)
            self.assertEqual(resolved.parent, output / "inputs")
            broken = root / "broken.pdb.gz"
            broken.write_bytes(b"not gzip")
            with self.assertRaises(FormError):
                decompress_gzip(broken, root / "out", "coordinates")

    def test_external_restraints_from_coordinates(self):
        path = Path(__file__).with_name("_tiny.pdb")
        path.write_text(
            _pdb_line(1, "MN1", 0, 0, 0, "MN")
            + _pdb_line(2, "O5", 1, 0, 0, "O")
            + _pdb_line(3, "MN4", 1, 1, 0, "MN")
            + _pdb_line(4, "CA1", 1, 1, 1, "CA")
            + "END\n"
        )
        try:
            def located(chain, resi, name):
                return {"chain": chain, "resi": resi, "name": name}

            text = external_distance_keywords(
                path,
                [{
                    "atom1": located("A", 416, "MN1"),
                    "atom2": located("A", 416, "O5"),
                    "distance": None,
                    "sigma": None,
                }],
                0.5,
            )
            self.assertIn("exte dist first chain A resi 416 atom MN1", text)
            self.assertIn("value 1.000 sigma 0.500", text)
            explicit = external_distance_keywords(
                path,
                [
                    {
                        "atom1": located("A", 416, "MN1"),
                        "atom2": located("A", 416, "O5"),
                        "distance": 2.4,
                        "sigma": 0.05,
                    },
                    {
                        "atom1": located("A", 416, "O5"),
                        "atom2": located("A", 416, "MN4"),
                        "distance": None,
                        "sigma": None,
                    },
                ],
                0.5,
            )
            self.assertIn("atom MN1 second chain A resi 416 atom O5 value 2.400 sigma 0.050", explicit)
            self.assertIn("atom O5 second chain A resi 416 atom MN4 value 1.000 sigma 0.500", explicit)
            angle = external_angle_keywords(
                path,
                [{
                    "atom1": located("A", 416, "MN1"),
                    "vertex": located("A", 416, "O5"),
                    "atom3": located("A", 416, "MN4"),
                    "angle_deg": None,
                    "sigma_deg": None,
                }],
                25,
            )
            self.assertIn("exte angle first chain A resi 416 atom MN1", angle)
            self.assertIn("value 90.000 sigma 25.000", angle)
            explicit_angle = external_angle_keywords(
                path,
                [{
                    "atom1": located("A", 416, "MN1"),
                    "vertex": located("A", 416, "O5"),
                    "atom3": located("A", 416, "MN4"),
                    "angle_deg": 100.0,
                    "sigma_deg": 5.0,
                }],
                25,
            )
            self.assertIn("value 100.000 sigma 5.000", explicit_angle)
            self.assertNotIn("sigma 25.000", explicit_angle)
            torsion = external_dihedral_keywords(
                path,
                [{
                    "atoms": [
                        located("A", 416, "MN1"),
                        located("A", 416, "O5"),
                        located("A", 416, "MN4"),
                        located("A", 416, "CA1"),
                    ],
                    "angle_deg": None,
                    "sigma_deg": None,
                }],
                10,
            )
            self.assertIn("exte torsion first chain A resi 416 atom MN1", torsion)
            self.assertIn("next chain A resi 416 atom CA1", torsion)
            self.assertIn("value 90.000 sigma 10.000 period 1", torsion)
            with self.assertRaises(ValueError):
                external_dihedral_keywords(
                    path,
                    [
                        {
                            "atoms": [
                                located("A", 416, "MN1"),
                                located("A", 416, "O5"),
                                located("A", 416, "MN4"),
                                located("A", 416, "CA1"),
                            ],
                            "angle_deg": None,
                            "sigma_deg": None,
                        },
                        {
                            "atoms": [
                                located("A", 416, "CA1"),
                                located("A", 416, "MN4"),
                                located("A", 416, "O5"),
                                located("A", 416, "MN1"),
                            ],
                            "angle_deg": None,
                            "sigma_deg": None,
                        },
                    ],
                    10,
                )
            conformers = residue_conformers(path, "A", 416)
            self.assertIn("MN1", conformers[""])
            original = path.read_text()
            copied = []
            for line in original.splitlines(keepends=True):
                if line.startswith("HETATM") and len(line) > 26:
                    copied.append(line[:21] + "D" + " 500" + line[26:])
                else:
                    copied.append(line)
            path.write_text(original + "".join(copied))
            spanned = external_distance_keywords(
                path,
                [{
                    "atom1": {"chain": "A", "resi": 416, "name": "MN1"},
                    "atom2": {"chain": "D", "resi": 500, "name": "O5"},
                    "distance": 2.8,
                    "sigma": 0.1,
                }],
                0.5,
            )
            self.assertIn("first chain A resi 416 atom MN1", spanned)
            self.assertIn("second chain D resi 500 atom O5 value 2.800 sigma 0.100", spanned)
            self.assertEqual(spanned.count("exte dist"), 1)
        finally:
            path.unlink(missing_ok=True)


class RefinementFormTests(unittest.TestCase):
    def _form(self, root: Path, **overrides):
        pdb = root / "model.pdb"
        sf = root / "obs.cif"
        pdb.write_text("END\n")
        sf.write_text("data_test\n")
        output = root / "job-out"
        form = {
            "output_dir": str(output),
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
            "path_dark_pdb": str(pdb),
            "path_light_pdb": str(pdb),
            "path_light_sf": str(sf),
        }
        form.update(overrides)
        return form

    def test_blank_grid_resolution_leaves_the_data_cutoff(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cfg = parse_job("refinement", self._form(root), {}, root)
        self.assertIsNone(cfg["fft_dmin"])
        self.assertEqual(cfg["refmac_ncyc"], 0)
        self.assertEqual(cfg["refmac_bref"], "ISOT")
        self.assertEqual(cfg["refmac_type"], "REST")
        self.assertFalse(cfg["harmonic_protein"])
        self.assertEqual(cfg["harmonic_protein_sigma"], 0.1)
        self.assertEqual(cfg["exclude_restraints"], [])
        self.assertEqual(cfg["vdw_exclude_pairs"], [])
        self.assertEqual(cfg["map_center"], "residue")
        self.assertIsNone(cfg["map_center_xyz"])
        self.assertIsNone(cfg["additional_site"])
        self.assertEqual(cfg["site_copies"], [("A", 416)])

    def test_additional_site_keeps_its_own_center_and_neighbours(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cfg = parse_job(
                "refinement",
                self._form(
                    root,
                    use_additional_site="on",
                    alt_site_chain="D",
                    alt_site_resi="189",
                    alt_site_label="GLU",
                    alt_map_center="cartesian",
                    alt_center_x="1.5",
                    alt_center_y="-2",
                    alt_center_z="3.25",
                    alt_extra_residues="D 190 ASP190\n",
                ),
                {},
                root,
            )
        site = cfg["additional_site"]
        self.assertEqual(site["chain"], "D")
        self.assertEqual(site["resi"], 189)
        self.assertEqual(site["label"], "GLU")
        self.assertEqual(site["map_center"], "cartesian")
        self.assertEqual(site["map_center_xyz"], (1.5, -2.0, 3.25))
        self.assertEqual(site["extra_residues"], [{"chain": "D", "resi": 190, "label": "ASP190"}])
        self.assertEqual(cfg["site_copies"], [("A", 416)])

    def test_additional_site_switch_off_ignores_its_fields(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cfg = parse_job(
                "refinement",
                self._form(root, alt_site_chain="D", alt_site_resi="189", alt_site_label="GLU"),
                {},
                root,
            )
        self.assertIsNone(cfg["additional_site"])

    def test_additional_site_requires_a_chain(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            with self.assertRaises(FormError):
                parse_job("refinement", self._form(root, use_additional_site="on"), {}, root)

    def test_cartesian_map_center_is_kept(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cfg = parse_job(
                "refinement",
                self._form(root, map_center="cartesian", center_x="1.5", center_y="-2", center_z="3.25"),
                {},
                root,
            )
        self.assertEqual(cfg["map_center"], "cartesian")
        self.assertEqual(cfg["map_center_xyz"], (1.5, -2.0, 3.25))

    def test_cartesian_map_center_requires_coordinates(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            with self.assertRaises(FormError):
                parse_job("refinement", self._form(root, map_center="cartesian"), {}, root)

    def test_finer_grid_resolution_is_kept(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            ignored = parse_job("refinement", self._form(root, fft_dmin="1.20"), {}, root)
            cfg = parse_job(
                "refinement",
                self._form(root, use_fft_grid="on", fft_dmin="1.20"),
                {},
                root,
            )
        self.assertIsNone(ignored["fft_dmin"])
        self.assertEqual(cfg["fft_dmin"], 1.2)

    def test_custom_dictionary_is_optional(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cfg = parse_job("refinement", self._form(root), {}, root)
        self.assertIsNone(cfg["custom_dictionary"])

    def test_custom_dictionary_path_is_kept_for_any_cycle_count(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            library = root / "ligand.cif"
            library.write_text("data_comp_list\n")
            cfg = parse_job(
                "refinement",
                self._form(
                    root,
                    use_refmac="on",
                    refmac_ncyc="0",
                    use_custom_dictionary="on",
                    path_custom_dictionary=str(library),
                ),
                {},
                root,
            )
        self.assertEqual(cfg["custom_dictionary"], library.resolve())
        self.assertEqual(cfg["refmac_ncyc"], 0)

    def test_refmac_receives_the_custom_dictionary_at_zero_cycles(self):
        class RefmacReached(Exception):
            pass

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            library = root / "ligand.cif"
            library.write_text("data_comp_list\n")
            mtz = root / "obs.mtz"
            mtz.write_bytes(b"MTZ ")
            form = self._form(
                root,
                use_refmac="on",
                refmac_ncyc="0",
                path_custom_dictionary=str(library),
                path_light_sf=str(mtz),
                map_center="cartesian",
                center_x="0",
                center_y="0",
                center_z="0",
            )
            for enabled in (True, False):
                with self.subTest(custom_dictionary=enabled):
                    if enabled:
                        form["use_custom_dictionary"] = "on"
                    else:
                        form.pop("use_custom_dictionary")
                    cfg = parse_job("refinement", form, {}, root)
                    with patch("xfel_web.pipelines.Ccp4Session") as session_type:
                        session = session_type.return_value
                        session.output_dir = cfg["output_dir"]
                        session.mtz_labels.return_value = ["F", "SIGF"]
                        session.mtz_resolution_angstrom.return_value = (30.0, 1.89)
                        session.run_ccp4.side_effect = RefmacReached
                        with self.assertRaises(RefmacReached):
                            run_refinement(cfg, print)
                    program, files, keywords, _ = session.run_ccp4.call_args.args
                    self.assertEqual(program, "refmac5")
                    self.assertIn("NCYC 0", keywords.splitlines())
                    self.assertEqual(dict(files).get("libin"), library.resolve() if enabled else None)

    def test_reflection_mtz_path_is_kept(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            mtz = root / "obs.mtz"
            mtz.write_bytes(b"MTZ ")
            cfg = parse_job("refinement", self._form(root, path_light_sf=str(mtz)), {}, root)
        self.assertTrue(is_reflection_mtz(cfg["files"]["light_sf"]))
        self.assertEqual(cfg["files"]["light_sf"], mtz.resolve())

    def test_gzipped_reflection_mtz_is_decompressed(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "obs.mtz.gz"
            with gzip.open(source, "wb") as handle:
                handle.write(b"MTZ ")
            cfg = parse_job("refinement", self._form(root, path_light_sf=str(source)), {}, root)
            stored = cfg["files"]["light_sf"]
            self.assertTrue(is_reflection_mtz(stored))
            self.assertEqual(stored.read_bytes(), b"MTZ ")
            self.assertEqual(stored.parent.name, "inputs")

    def test_a_custom_dictionary_path_is_ignored_while_the_switch_is_off(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            library = root / "ligand.cif"
            library.write_text("data_comp_list\n")
            cfg = parse_job(
                "refinement",
                self._form(root, use_refmac="on", path_custom_dictionary=str(library)),
                {},
                root,
            )
        self.assertIsNone(cfg["custom_dictionary"])

    def test_restraint_text_is_used_only_while_its_switch_is_on(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            posted = self._form(
                root,
                distance_atom_1=["A 416 MN1"],
                distance_atom_2=["A 416 O5"],
                angle_atom_1=["A 416 MN1"],
                angle_atom_2=["A 416 O5"],
                angle_atom_3=["A 416 MN4"],
                dihedral_atom_1=["A 416 MN1"],
                dihedral_atom_2=["A 416 O5"],
                dihedral_atom_3=["A 416 MN4"],
                dihedral_atom_4=["A 189 CA"],
            )
            off = parse_job("refinement", posted, {}, root)
            self.assertEqual(off["distance_restraints"], [])
            self.assertEqual(off["angle_restraints"], [])
            self.assertEqual(off["dihedral_restraints"], [])
            self.assertEqual(off["dihedral_sigma"], 10.0)
            on = parse_job(
                "refinement",
                self._form(
                    root,
                    use_refmac="on",
                    use_distance_restraints="on",
                    use_angle_restraints="on",
                    use_dihedral_restraints="on",
                    distance_atom_1=["A 416 MN1"],
                    distance_atom_2=["A 416 O5"],
                    distance_value=["2.8"],
                    distance_row_sigma=["0.1"],
                    angle_atom_1=["A 416 MN1"],
                    angle_atom_2=["A 416 O5"],
                    angle_atom_3=["A 416 MN4"],
                    dihedral_atom_1=["A 416 MN1"],
                    dihedral_atom_2=["A 416 O5"],
                    dihedral_atom_3=["A 416 MN4"],
                    dihedral_atom_4=["A 189 CA"],
                    dihedral_value=["180"],
                    dihedral_sigma="10",
                ),
                {},
                root,
            )
            self.assertEqual(on["distance_restraints"][0]["atom1"]["name"], "MN1")
            self.assertEqual(on["distance_restraints"][0]["distance"], 2.8)
            self.assertEqual(on["distance_restraints"][0]["sigma"], 0.1)
            self.assertEqual(on["angle_restraints"][0]["vertex"]["name"], "O5")
            self.assertEqual(on["dihedral_restraints"][0]["atoms"][3]["resi"], 189)
            self.assertEqual(on["dihedral_restraints"][0]["angle_deg"], 180.0)
            with self.assertRaises(FormError):
                parse_job(
                    "refinement",
                    self._form(root, use_refmac="on", use_dihedral_restraints="on", dihedral_sigma="0"),
                    {},
                    root,
                )

    def test_missing_custom_dictionary_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            with self.assertRaises(FormError) as caught:
                parse_job(
                    "refinement",
                    self._form(
                        root,
                        use_refmac="on",
                        use_custom_dictionary="on",
                        path_custom_dictionary=str(root / "missing.cif"),
                    ),
                    {},
                    root,
                )
        self.assertIn("custom dictionary", str(caught.exception))

    def test_coarser_grid_resolution_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            with self.assertRaises(FormError) as caught:
                parse_job("refinement", self._form(root, use_fft_grid="on", fft_dmin="2.50"), {}, root)
        self.assertIn("coarser", str(caught.exception))

    def test_structure_factor_resolution_does_not_require_cutoffs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            form = self._form(root, resolution_source="sf", use_fft_grid="on", fft_dmin="1.20")
            form.pop("lowres")
            form.pop("dmin")
            cfg = parse_job("refinement", form, {}, root)
        self.assertEqual(cfg["resolution_source"], "sf")
        self.assertIsNone(cfg["lowres"])
        self.assertIsNone(cfg["dmin"])
        self.assertEqual(cfg["fft_dmin"], 1.2)

    def test_refmac_section_off_forces_zero_cycles(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cfg = parse_job(
                "refinement",
                self._form(
                    root,
                    refmac_ncyc="5",
                    refmac_bref="ANIS",
                    refmac_type="UNRE",
                    refmac_hydrogen="ALL",
                    use_distance_restraints="on",
                    distance_restraints="MN1 O5",
                ),
                {},
                root,
            )
        self.assertEqual(cfg["refmac_ncyc"], 0)
        self.assertEqual(cfg["refmac_bref"], "ISOT")
        self.assertEqual(cfg["refmac_type"], "REST")
        self.assertEqual(cfg["refmac_hydrogen"], "NO")
        self.assertFalse(cfg["harmonic_protein"])
        self.assertEqual(cfg["distance_restraints"], [])
        self.assertEqual(cfg["exclude_restraints"], [])
        self.assertEqual(cfg["vdw_exclude_pairs"], [])

    def test_refmac_hydrogen_modes_pass_from_form_to_keyword(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for value, expected in (("", "NO"), ("NO", "NO"), ("yes", "YES"), ("ALL", "ALL")):
                with self.subTest(value=value):
                    form = self._form(root, use_refmac="on", refmac_hydrogen=value)
                    cfg = parse_job("refinement", form, {}, root)
                    self.assertEqual(cfg["refmac_hydrogen"], expected)
                    text = refmac_keywords(cfg["refmac_ncyc"], hydrogen=cfg["refmac_hydrogen"])
                    self.assertIn(f"MAKE -\n    HYDROGEN {expected} -\n    HOUT NO -", text)
                    self.assertTrue(text.endswith("NCYC 0\nEND"))

    def test_invalid_refmac_hydrogen_mode_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            form = self._form(root, use_refmac="on", refmac_hydrogen="MAYBE")
            with self.assertRaisesRegex(FormError, "Hydrogen handling must be NO, YES, or ALL"):
                parse_job("refinement", form, {}, root)
        with self.assertRaisesRegex(ValueError, "MAKE HYDROGEN must be NO, YES, or ALL"):
            refmac_keywords(0, hydrogen="MAYBE")

    def test_exclude_restraints_follow_the_switch(self):
        text = "A 416 *\nA 189 CA CB CG"
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            hidden = parse_job(
                "refinement",
                self._form(root, use_exclude_restraints="on", exclude_restraints=text),
                {},
                root,
            )
            off = parse_job(
                "refinement",
                self._form(root, use_refmac="on", exclude_restraints=text),
                {},
                root,
            )
            on = parse_job(
                "refinement",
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
                    "refinement",
                    self._form(
                        root,
                        use_refmac="on",
                        use_exclude_restraints="on",
                        exclude_restraints="A xyz *",
                    ),
                    {},
                    root,
                )
        self.assertEqual(hidden["exclude_restraints"], [])
        self.assertEqual(off["exclude_restraints"], [])
        self.assertEqual(on["exclude_restraints"], [("A", 416, ("*",)), ("A", 189, ("CA", "CB", "CG"))])
        self.assertIn("residue number", str(caught.exception))

    def test_vdw_exclusions_follow_the_switch(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            hidden = parse_job(
                "refinement",
                self._form(
                    root,
                    use_vdw_exclude="on",
                    vdw_exclude_atom_1=["A 416 MN1"],
                    vdw_exclude_atom_2=["A 416 O5"],
                ),
                {},
                root,
            )
            off = parse_job(
                "refinement",
                self._form(
                    root,
                    use_refmac="on",
                    vdw_exclude_atom_1=["A 416 MN1"],
                    vdw_exclude_atom_2=["A 416 O5"],
                ),
                {},
                root,
            )
            on = parse_job(
                "refinement",
                self._form(
                    root,
                    use_refmac="on",
                    use_vdw_exclude="on",
                    vdw_exclude_atom_1=["A 416 MN1", ""],
                    vdw_exclude_atom_2=["A 189 OE2", ""],
                ),
                {},
                root,
            )
            with self.assertRaises(FormError) as empty_pairs:
                parse_job(
                    "refinement",
                    self._form(root, use_refmac="on", use_vdw_exclude="on"),
                    {},
                    root,
                )
            with self.assertRaises(FormError) as repeated:
                parse_job(
                    "refinement",
                    self._form(
                        root,
                        use_refmac="on",
                        use_vdw_exclude="on",
                        vdw_exclude_atom_1=["A 416 MN1", "A 416 O5"],
                        vdw_exclude_atom_2=["A 416 O5", "A 416 MN1"],
                    ),
                    {},
                    root,
                )
        self.assertEqual(hidden["vdw_exclude_pairs"], [])
        self.assertEqual(off["vdw_exclude_pairs"], [])
        self.assertEqual(
            on["vdw_exclude_pairs"],
            [{
                "atom1": {"chain": "A", "resi": 416, "name": "MN1"},
                "atom2": {"chain": "A", "resi": 189, "name": "OE2"},
            }],
        )
        self.assertIn("at least one atom pair", str(empty_pairs.exception))
        self.assertIn("repeats an atom pair", str(repeated.exception))

    def test_protein_harmonic_sigma_follows_the_switch(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            off = parse_job(
                "refinement",
                self._form(root, use_refmac="on", harmonic_protein_sigma="-1"),
                {},
                root,
            )
            self.assertFalse(off["harmonic_protein"])
            self.assertEqual(off["harmonic_protein_sigma"], 0.1)
            with self.assertRaises(FormError) as caught:
                parse_job(
                    "refinement",
                    self._form(root, use_refmac="on", harmonic_protein="on", harmonic_protein_sigma="0"),
                    {},
                    root,
                )
            self.assertIn("Protein harmonic sigma", str(caught.exception))
            cfg = parse_job(
                "refinement",
                self._form(root, use_refmac="on", harmonic_protein="on", harmonic_protein_sigma="0.25"),
                {},
                root,
            )
        self.assertTrue(cfg["harmonic_protein"])
        self.assertEqual(cfg["harmonic_protein_sigma"], 0.25)

    def test_specified_harmonic_atoms_follow_the_switch(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.assertEqual(
                parse_harmonic_atoms("A 416 MN1\n# note\na 189 o5 b\nA 416 MN1\nA 416 CA 0.03\nA 189 O5 B 0.05\n"),
                [
                    {"chain": "A", "resi": 416, "name": "MN1", "alt": "", "icode": ""},
                    {"chain": "a", "resi": 189, "name": "O5", "alt": "B", "icode": ""},
                    {"chain": "A", "resi": 416, "name": "CA", "alt": "", "icode": "", "sigma": 0.03},
                    {"chain": "A", "resi": 189, "name": "O5", "alt": "B", "icode": "", "sigma": 0.05},
                ],
            )
            self.assertEqual(
                parse_harmonic_atoms("A 416 *\nA 416 * 0.04\nA 189 * B 0.05\n"),
                [
                    {"chain": "A", "resi": 416, "name": "*", "alt": "", "icode": ""},
                    {"chain": "A", "resi": 189, "name": "*", "alt": "B", "icode": "", "sigma": 0.05},
                ],
            )
            with self.assertRaises(FormError):
                parse_harmonic_atoms("A 416 MN1 0.0")
            with self.assertRaises(FormError):
                parse_harmonic_atoms("A 416 MN1 -0.1")
            hidden = parse_job(
                "refinement",
                self._form(root, harmonic_atom_lines="A 416 MN1", harmonic_sigma="0.2"),
                {},
                root,
            )
            off = parse_job(
                "refinement",
                self._form(root, use_refmac="on", harmonic_atom_lines="A 416 MN1"),
                {},
                root,
            )
            with self.assertRaises(FormError) as empty:
                parse_job(
                    "refinement",
                    self._form(root, use_refmac="on", use_harmonic_atoms="on", harmonic_atom_lines=""),
                    {},
                    root,
                )
            with self.assertRaises(FormError) as bad_sigma:
                parse_job(
                    "refinement",
                    self._form(
                        root,
                        use_refmac="on",
                        use_harmonic_atoms="on",
                        harmonic_atom_lines="A 416 MN1",
                        harmonic_sigma="0",
                    ),
                    {},
                    root,
                )
            cfg = parse_job(
                "refinement",
                self._form(
                    root,
                    use_refmac="on",
                    use_harmonic_atoms="on",
                    harmonic_atom_lines="A 416 MN1\nA 189 O5 B\nA 416 CA 0.04\nA 10 *",
                    harmonic_sigma="0.2",
                ),
                {},
                root,
            )
        self.assertEqual(hidden["harmonic_atoms"], [])
        self.assertEqual(off["harmonic_atoms"], [])
        self.assertIn("at least one atom", str(empty.exception))
        self.assertIn("Harmonic sigma", str(bad_sigma.exception))
        self.assertEqual(cfg["harmonic_sigma"], 0.2)
        self.assertEqual(cfg["harmonic_atoms"][0]["name"], "MN1")
        self.assertNotIn("sigma", cfg["harmonic_atoms"][0])
        self.assertEqual(cfg["harmonic_atoms"][1]["alt"], "B")
        self.assertEqual(cfg["harmonic_atoms"][2]["sigma"], 0.04)
        self.assertEqual(cfg["harmonic_atoms"][3]["name"], "*")
        self.assertEqual(cfg["harmonic_atoms"][3]["resi"], 10)

    def test_refmac_keywords_follow_the_form(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cfg = parse_job(
                "refinement",
                self._form(
                    root,
                    use_refmac="on",
                    refmac_ncyc="3",
                    refmac_bref="OVER",
                    refmac_type="UNRE",
                ),
                {},
                root,
            )
        self.assertEqual(cfg["refmac_ncyc"], 3)
        text = refmac_keywords(cfg["refmac_ncyc"], bref=cfg["refmac_bref"], refi_type=cfg["refmac_type"])
        self.assertIn("TYPE UNRE", text)
        self.assertIn("BREF OVER", text)
        self.assertIn("RESI MLKF", text)
        self.assertIn("NCYC 3", text)
        default = refmac_keywords(0)
        self.assertIn("TYPE REST", default)
        self.assertIn("BREF ANIS", default)
        isotropic = refmac_keywords(0, bref="ISOT", refi_type="REST")
        self.assertIn("BREF ISOT", isotropic)
        self.assertNotIn("BREF ANIS", isotropic)


class TruncateColumnTests(unittest.TestCase):
    def test_mean_intensities_use_colin(self):
        args = intensity_truncate_args(["H", "K", "L", "FREE", "I", "SIGI"])
        self.assertEqual(args, "-colin '/*/*/[I,SIGI]'")

    def test_friedel_intensities_use_colano(self):
        args = intensity_truncate_args(
            ["H", "K", "L", "FREE", "I(+)", "SIGI(+)", "I(-)", "SIGI(-)"]
        )
        self.assertEqual(args, "-colano '/*/*/[I(+),SIGI(+),I(-),SIGI(-)]'")

    def test_mean_intensities_win_when_both_layouts_are_present(self):
        args = intensity_truncate_args(
            ["I", "SIGI", "I(+)", "SIGI(+)", "I(-)", "SIGI(-)"]
        )
        self.assertEqual(args, "-colin '/*/*/[I,SIGI]'")

    def test_incomplete_columns_are_rejected(self):
        with self.assertRaises(ValueError) as caught:
            intensity_truncate_args(["H", "K", "L", "F(+)", "SIGF(+)"])
        self.assertIn("F(+)", str(caught.exception))

    def test_mean_amplitudes_keep_every_truncate_column(self):
        amplitude, sigma, keywords = amplitude_cad_keywords(["F", "SIGF", "I", "SIGI"])
        self.assertEqual((amplitude, sigma), ("F", "SIGF"))
        self.assertEqual(keywords, "LABIN FILE 1 ALL\nLABIN FILE 2 E1=FREE\nEND")

    def test_free_column_accepts_the_ccp4_names(self):
        self.assertEqual(free_column(["H", "K", "L", "FREE", "I"]), "FREE")
        self.assertEqual(free_column(["FreeR_flag", "F", "SIGF"]), "FreeR_flag")
        self.assertIsNone(free_column(["H", "K", "L", "I", "SIGI"]))

    def test_intensities_are_preferred_when_both_layouts_exist(self):
        labels = ["I", "SIGI", "F", "SIGF", "FREE"]
        self.assertTrue(has_observed_intensities(labels))
        self.assertEqual(amplitude_pair(labels), ("F", "SIGF"))

    def test_amplitude_pair_prefers_f_over_fp(self):
        self.assertEqual(amplitude_pair(["FP", "SIGFP", "F", "SIGF"]), ("F", "SIGF"))
        self.assertEqual(amplitude_pair(["FOBS", "SIGFOBS"]), ("FOBS", "SIGFOBS"))
        self.assertIsNone(amplitude_pair(["I", "SIGI"]))

    def test_refmac_cad_leaves_f_sigf_unchanged(self):
        self.assertIsNone(refmac_amplitude_cad_keywords("F", "SIGF", "FREE"))

    def test_refmac_cad_renames_fp_and_keeps_the_free_column(self):
        self.assertEqual(
            refmac_amplitude_cad_keywords("FP", "SIGFP", "FREER_FLAG"),
            "LABIN FILE 1 E1=FP E2=SIGFP E3=FREER_FLAG\n"
            "LABOUT FILE 1 E1=F E2=SIGF E3=FREE\n"
            "END",
        )

    def test_supplied_mtz_is_copied_into_the_job_directory(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "reflections.mtz"
            source.write_bytes(b"MTZ ")
            dest = root / "job" / "obs-sf.mtz"
            install_reflection_mtz(source, dest)
            self.assertEqual(dest.read_bytes(), b"MTZ ")
            install_reflection_mtz(dest, dest)
            self.assertEqual(dest.read_bytes(), b"MTZ ")

    def test_friedel_amplitudes_are_renamed_to_mean_columns(self):
        amplitude, sigma, keywords = amplitude_cad_keywords(
            ["FMEAN", "SIGFMEAN", "F(+)", "SIGF(+)", "F(-)", "SIGF(-)"]
        )
        self.assertEqual((amplitude, sigma), ("FMEAN", "SIGFMEAN"))
        self.assertEqual(
            keywords,
            "LABIN FILE 1 E1=FMEAN E2=SIGFMEAN\n"
            "LABOUT FILE 1 E1=F E2=SIGF\n"
            "LABIN FILE 2 E1=FREE\n"
            "END",
        )


class RefmacKeywordTests(unittest.TestCase):
    def test_fixed_protocol_follows_restraints_and_sets_the_cycle_count(self):
        text = refmac_keywords(0, "exte dist first chain A resi 416 atom MN1 atom O5 sigma 0.50")
        self.assertTrue(text.startswith("exte dist first chain A resi 416 atom MN1 atom O5 sigma 0.50\nMAKE -"))
        self.assertIn("HYDROGEN NO -", text)
        self.assertIn("HOUT NO -", text)
        self.assertIn("BREF ANIS", text)
        self.assertIn("SOLVENT YES", text)
        self.assertTrue(text.endswith("WEIGHT -\n    AUTO\nNCYC 0\nEND"))

    def test_cycle_count_is_the_only_change_when_there_are_no_restraints(self):
        self.assertTrue(refmac_keywords(5).endswith("NCYC 5\nEND"))
        self.assertNotIn("exte ", refmac_keywords(5))
        self.assertNotIn("LIBIN", refmac_keywords(5))

    def test_keyword_script_leaves_the_custom_dictionary_to_the_command_line(self):
        text = refmac_keywords(2, "exte dist first chain A")
        self.assertTrue(text.startswith("exte dist first chain A\nMAKE -"))
        self.assertNotIn("LIBIN", text)
        self.assertNotIn("libin", text)

    def test_excluded_residues_are_written_before_the_cycle_count(self):
        text = refmac_keywords(
            4,
            "exte dist first chain A",
            bref="ISOT",
            exclude=[("A", 416, ("*",)), ("A", 189, ("CA", "CB", "CG"))],
        )
        self.assertTrue(text.startswith("exte dist first chain A\nMAKE -"))
        self.assertIn(
            "WEIGHT -\n    AUTO\n"
            "restraint exclude residue 416 A atoms *\n"
            "restraint exclude residue 189 A atoms CA CB CG\n"
            "NCYC 4\nEND",
            text,
        )
        self.assertNotIn("restraint exclude", refmac_keywords(4, exclude=[]))
        self.assertNotIn("RESTRAINT EXCLUDE", refmac_keywords(4, exclude=[]))

    def test_vdw_pairs_and_atom_selections_are_written_before_the_cycle_count(self):
        text = refmac_keywords(
            3,
            "exte dist first chain A",
            bref="ISOT",
            exclude=[("A", 189, ("CA", "CB")), ("D", 601, ("*",))],
            vdw_exclude=[{
                "atom1": {"chain": "A", "resi": 416, "name": "MN1"},
                "atom2": {"chain": "B", "resi": 189, "name": "OE2"},
            }],
        )
        self.assertIn(
            "WEIGHT -\n    AUTO\n"
            "restraint exclude residue 189 A atoms CA CB\n"
            "restraint exclude residue 601 D atoms *\n"
            "vdwrestraints exclude between atoms first atom MN1 residue 416 chain A "
            "second atom OE2 residue 189 chain B\n"
            "NCYC 3\nEND",
            text,
        )
        bare = refmac_keywords(1, vdw_exclude=[])
        self.assertNotIn("vdwrestraints", bare)
        self.assertNotIn("restraint exclude", bare)


def _write_map(path, values, *, nxyz, starts, axes, cell, symops, arms):
    """values is indexed [section, row, column] and matches axes (mapc, mapr, maps)."""
    import numpy as np

    ns, nr, nc = values.shape
    header = bytearray(1024)
    struct.pack_into("<10i", header, 0, nc, nr, ns, 2, starts[0], starts[1], starts[2], *nxyz)
    struct.pack_into("<6f", header, 10 * 4, *cell)
    struct.pack_into("<3i", header, 16 * 4, *axes)
    sym = b"".join(op.encode("ascii").ljust(80) for op in symops)
    struct.pack_into("<i", header, 23 * 4, len(sym))
    header[52 * 4 : 52 * 4 + 4] = b"MAP "
    header[53 * 4 : 53 * 4 + 4] = b"DA\x00\x00"
    struct.pack_into("<f", header, 54 * 4, arms)
    path.write_bytes(bytes(header) + sym + np.asarray(values, dtype="<f4").tobytes())


class PadMapTests(unittest.TestCase):
    def test_full_cell_wraps_and_keeps_fft_sigma(self):
        import numpy as np

        # Fast Y, medium X, slow Z, the axis order fft uses for these maps.
        values = np.zeros((4, 4, 4), dtype=np.float32)
        for z in range(4):
            for x in range(4):
                for y in range(4):
                    values[z, x, y] = x + 10 * y + 100 * z
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "cell.ccp4"
            dest = root / "padded.ccp4"
            pdb = root / "model.pdb"
            _write_map(
                source,
                values,
                nxyz=(4, 4, 4),
                starts=(0, 0, 0),
                axes=(2, 1, 3),
                cell=(10, 10, 10, 90, 90, 90),
                symops=("X, Y, Z",),
                arms=0.07091,
            )
            pdb.write_text(_pdb_line(1, "CA", -2.5, 2.5, 22.5, "C"))
            pad_map_around_model(source, dest, pdb, 0.0)
            raw = dest.read_bytes()
            nc, nr, ns = struct.unpack_from("<3i", raw, 0)
            ncstart, nrstart, nsstart = struct.unpack_from("<3i", raw, 4 * 4)
            arms = struct.unpack_from("<f", raw, 54 * 4)[0]
            self.assertEqual((nc, nr, ns), (1, 1, 1))
            self.assertEqual((ncstart, nrstart, nsstart), (1, -1, 9))
            self.assertAlmostEqual(arms, 0.07091, places=5)
            nsymbt = struct.unpack_from("<i", raw, 23 * 4)[0]
            value = struct.unpack_from("<f", raw, 1024 + nsymbt)[0]
            self.assertEqual(value, 113.0)

    def test_partial_cell_uses_symmetry(self):
        import numpy as np

        values = np.zeros((4, 4, 2), dtype=np.float32)
        for z in range(4):
            for y in range(4):
                for x in range(2):
                    values[z, y, x] = x + 10 * y + 100 * z
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "asu.ccp4"
            dest = root / "padded.ccp4"
            pdb = root / "model.pdb"
            _write_map(
                source,
                values,
                nxyz=(4, 4, 4),
                starts=(0, 0, 0),
                axes=(1, 2, 3),
                cell=(8, 8, 8, 90, 90, 90),
                symops=("X, Y, Z", "-X, Y, Z"),
                arms=1.25,
            )
            pdb.write_text(_pdb_line(1, "CA", 6.0, 2.0, 2.0, "C"))
            pad_map_around_model(source, dest, pdb, 0.0)
            raw = dest.read_bytes()
            nsymbt = struct.unpack_from("<i", raw, 23 * 4)[0]
            value = struct.unpack_from("<f", raw, 1024 + nsymbt)[0]
            self.assertEqual(value, 111.0)
            self.assertAlmostEqual(struct.unpack_from("<f", raw, 54 * 4)[0], 1.25, places=5)


_SCENE_SCRIPT = """\
viewport 800, 600
set orthoscopic, on
set auto_zoom, 0
orient carve_sel
zoom (view_frame_lo or view_frame_hi), 2
hide view_center
isosurface map_3, MAP, 3.000000, carve_sel, carve=3.00
"""


class ViewerPyMOLScriptTests(unittest.TestCase):
    def test_identity_view_flips_ngl_z(self):
        view = ngl_to_pymol_view(
            [1, 0, 0, 0, 1, 0, 0, 0, 1],
            [0, 0, 0],
            40,
            40,
            10,
            80,
        )
        self.assertEqual(view[:9], [1, 0, 0, 0, 1, 0, 0, 0, -1])
        self.assertEqual(view[9:12], [0, 0, -40])
        self.assertEqual(view[12:15], [0, 0, 0])
        self.assertEqual(view[15:18], [10, 80, -40])

    def test_pan_becomes_the_rotation_origin(self):
        view = ngl_to_pymol_view(
            [1, 0, 0, 0, 1, 0, 0, 0, 1],
            [3, -2, 0.5],
            50,
            40,
            5,
            120,
        )
        self.assertEqual(view[12:15], [-3, 2, -0.5])

    def test_y_rotation_matches_screen_axes(self):
        # 90 degrees about Y: model +Z moves to NGL world +X (screen right).
        view = ngl_to_pymol_view(
            [0, 0, 1, 0, 1, 0, -1, 0, 0],
            [0, 0, 0],
            40,
            40,
            8,
            90,
        )
        self.assertEqual(view[:9], [0, 0, 1, 0, 1, 0, 1, 0, 0])

    def test_script_uses_viewer_camera_when_requested(self):
        text = viewer_pymol_text(
            _SCENE_SCRIPT,
            use_orientation=True,
            rotation=[1, 0, 0, 0, 1, 0, 0, 0, 1],
            translation=[1, 0, 0],
            distance=40,
            fov=40,
            near=10,
            far=80,
            width=640,
            height=480,
        )
        self.assertIn("viewport 640, 480", text)
        self.assertIn("set orthoscopic, off", text)
        self.assertIn("set field_of_view, 40", text)
        self.assertIn("set_view (", text)
        self.assertNotIn("orient carve_sel", text)
        self.assertNotIn("zoom (view_frame_lo or view_frame_hi), 2", text)
        self.assertIn("isosurface map_3, MAP, 3.000000, carve_sel, carve=3.00", text)
        self.assertIn("-1.000000000", text)
        command = format_pymol_view(ngl_to_pymol_view(
            [1, 0, 0, 0, 1, 0, 0, 0, 1], [1, 0, 0], 40, 40, 10, 80
        ))
        self.assertTrue(command.endswith(" )"))
        self.assertNotIn(", )", command)

    def test_script_keeps_calculated_framing_when_orientation_is_off(self):
        text = viewer_pymol_text(_SCENE_SCRIPT, use_orientation=False)
        self.assertEqual(text, _SCENE_SCRIPT)

    def test_rejects_a_view_that_is_not_a_rotation(self):
        with self.assertRaises(ValueError):
            ngl_to_pymol_view([2, 0, 0, 0, 2, 0, 0, 0, 2], [0, 0, 0], 40, 40, 10, 80)

    def test_endpoint_writes_the_script_beside_the_calculation(self):
        import importlib.util

        module_path = Path(__file__).resolve().parents[1] / "xfel-app.py"
        spec = importlib.util.spec_from_file_location("xfel_app_under_test", module_path)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        job_id = "c" * 32
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            script = root / "scene.pml"
            script.write_text(_SCENE_SCRIPT)
            module._JOBS[job_id] = {
                "id": job_id,
                "status": "succeeded",
                "workflow": "fofo",
                "created": 0,
                "log_path": str(root / "log.txt"),
                "result": {
                    "pymol_script": str(script),
                    "output_dir": str(root),
                    "files": [],
                },
            }
            client = module.app.test_client()
            try:
                turned_on = client.post(
                    f"/api/jobs/{job_id}/pymol-script",
                    json={
                        "use_orientation": True,
                        "rotation": [1, 0, 0, 0, 1, 0, 0, 0, 1],
                        "translation": [0, 0, 0],
                        "distance": 40,
                        "fov": 40,
                        "near": 10,
                        "far": 80,
                        "width": 320,
                        "height": 240,
                    },
                )
                self.assertEqual(turned_on.status_code, 200)
                body = turned_on.get_json()
                self.assertIn("viewport 320, 240", body["script"])
                self.assertIn("set_view (", body["script"])
                self.assertTrue(Path(body["path"]).is_file())
                self.assertEqual(Path(body["path"]).parent, root)
                turned_off = client.post(
                    f"/api/jobs/{job_id}/pymol-script",
                    json={"use_orientation": False},
                )
                self.assertEqual(turned_off.status_code, 200)
                self.assertEqual(turned_off.get_json()["script"], _SCENE_SCRIPT)
            finally:
                module._JOBS.pop(job_id, None)
                module._job_path(job_id).unlink(missing_ok=True)


if __name__ == "__main__":
    unittest.main()
