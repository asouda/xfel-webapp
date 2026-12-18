"""How the reconstruction summary reads one site, an extra map, and two sites."""

import json
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import scripts.prepare_summary as summary


def _touch(folder: Path, name: str) -> Path:
    path = folder / name
    path.write_text("", encoding="utf-8")
    return path


def _pml(folder: Path, map_name: str, chain: str = "A", resi: int = 416) -> None:
    target = folder / map_name
    (folder / "figure.pml").write_text(
        f'load "{target}", DIFF\n'
        f"select site, xyz and chain {chain} and resi {resi}\n",
        encoding="utf-8",
    )


def _pdb(name: str) -> summary.FilteredPdb:
    return summary.FilteredPdb(
        path=Path(name),
        natoms=1,
        highlight=None,
        highlight_index=None,
        newest_source=None,
        newest_source_kept=False,
    )


class SummaryNameTests(unittest.TestCase):
    def test_a_single_site_name_keeps_the_step_prefix(self):
        self.assertEqual(
            summary.summary_filename("model_refined_added_MN2_step01.pdb"),
            "step01_model_refined_added_MN2.pdb",
        )
        self.assertEqual(
            summary.summary_filename("light_reference.pdb"),
            "light_reference.pdb",
        )

    def test_a_two_site_name_sorts_by_site_then_step(self):
        self.assertEqual(
            summary.summary_filename(
                "model_refined_added_MN2_site0_step01.pdb", site=0
            ),
            "site0_step01_model_refined_added_MN2.pdb",
        )
        self.assertEqual(
            summary.summary_filename(
                "obs_DELFWT_omit_extended_GLU_A189_10A_site1_step02.map",
                site=1,
            ),
            "site1_step02_obs_DELFWT_omit_extended_GLU_A189_10A.map",
        )

    def test_an_iteration_folder_resolves_to_the_run(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp)
            iteration = run / "r-site1-iteration-28"
            iteration.mkdir()
            self.assertEqual(summary.run_directory(iteration), run.resolve())
            self.assertEqual(summary.run_directory(run), run.resolve())


class CollectIterationTests(unittest.TestCase):
    def test_one_site_and_one_map_is_unchanged(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp)
            folder = run / "r-iteration-01"
            folder.mkdir()
            added = _touch(folder, "omit_refined_added_O5_step01.pdb")
            refined = _touch(folder, "omit_refined_step01.pdb")
            clip = _touch(folder, "obs_DELFWT_omit_extended_OEC_A416_10A_step01.map")
            slots = summary.collect_iterations(run)
        self.assertEqual(len(slots), 1)
        self.assertIsNone(slots[0].site)
        self.assertEqual(slots[0].step, 1)
        self.assertEqual(slots[0].added, added)
        self.assertEqual(slots[0].refined, refined)
        self.assertEqual(slots[0].map_file, clip)

    def test_an_additional_map_is_left_out_of_a_single_site(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp)
            folder = run / "r-iteration-01"
            folder.mkdir()
            _touch(folder, "omit_refined_added_O5_step01.pdb")
            # The extra clip sorts first. The PyMOL script names the other one.
            _touch(folder, "aaa_extended_GLU_A189_10A_step01.map")
            kept = _touch(folder, "zzz_extended_OEC_A416_10A_step01.map")
            _pml(folder, kept.name)
            slots = summary.collect_iterations(run)
        self.assertEqual(len(slots), 1)
        self.assertIsNone(slots[0].site)
        self.assertEqual(slots[0].map_file, kept)

    def test_two_maps_without_a_pymol_choice_are_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp)
            folder = run / "r-iteration-01"
            folder.mkdir()
            _touch(folder, "aaa_extended_GLU_A189_10A_step01.map")
            _touch(folder, "zzz_extended_OEC_A416_10A_step01.map")
            with self.assertRaises(SystemExit):
                summary.collect_iterations(run)

    def test_two_reconstructed_sites_keep_their_own_maps(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp)
            main = "obs_DELFWT_omit_extended_OEC_A416_10A"
            alt = "obs_DELFWT_omit_extended_GLU_A189_10A"
            site0_step1 = run / "r-site0-iteration-01"
            site0_step2 = run / "r-site0-iteration-02"
            site1_step1 = run / "r-site1-iteration-01"
            site1_step2 = run / "r-site1-iteration-02"
            for folder in (site0_step1, site0_step2, site1_step1, site1_step2):
                folder.mkdir()
            added0 = _touch(site0_step1, "omit_refined_added_O5_site0_step01.pdb")
            _touch(site0_step1, "omit_refined_site0_step01.pdb")
            map0 = _touch(site0_step1, f"{main}_site0_step01.map")
            _touch(site0_step1, f"{alt}_site0_step01.map")
            _pml(site0_step1, map0.name)
            refined0 = _touch(site0_step2, "omit_refined_site0_step02.pdb")
            map0b = _touch(site0_step2, f"{main}_site0_step02.map")
            _touch(site0_step2, f"{alt}_site0_step02.map")
            _pml(site0_step2, map0b.name, resi=416)
            added1 = _touch(site1_step1, "omit_refined_added_O6_site1_step01.pdb")
            _touch(site1_step1, f"{main}_site1_step01.map")
            map1 = _touch(site1_step1, f"{alt}_site1_step01.map")
            _pml(site1_step1, f"{main}_site1_step01.map")
            refined1 = _touch(site1_step2, "omit_refined_site1_step02.pdb")
            _touch(site1_step2, f"{main}_site1_step02.map")
            map1b = _touch(site1_step2, f"{alt}_site1_step02.map")
            _pml(site1_step2, f"{main}_site1_step02.map")
            slots = summary.collect_iterations(run)
        self.assertEqual(
            [(slot.site, slot.step) for slot in slots],
            [(0, 1), (0, 2), (1, 1), (1, 2)],
        )
        self.assertEqual(slots[0].added, added0)
        self.assertEqual(slots[0].map_file, map0)
        self.assertIsNone(slots[1].added)
        self.assertEqual(slots[1].refined, refined0)
        self.assertEqual(slots[1].map_file, map0b)
        self.assertEqual(slots[2].added, added1)
        self.assertEqual(slots[2].map_file, map1)
        self.assertEqual(slots[3].refined, refined1)
        self.assertEqual(slots[3].map_file, map1b)

    def test_the_same_step_number_on_two_sites_is_not_a_collision(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp)
            for site in (0, 1):
                folder = run / f"r-site{site}-iteration-01"
                folder.mkdir()
                _touch(folder, f"omit_refined_added_O{site}_site{site}_step01.pdb")
                kept = _touch(
                    folder, f"ext_extended_OEC_A416_10A_site{site}_step01.map"
                )
                _touch(
                    folder, f"ext_extended_GLU_A189_10A_site{site}_step01.map"
                )
                loaded = kept.name if site == 0 else (
                    f"ext_extended_OEC_A416_10A_site{site}_step01.map"
                )
                _pml(folder, loaded)
            slots = summary.collect_iterations(run)
        self.assertEqual([(slot.site, slot.step) for slot in slots], [(0, 1), (1, 1)])
        self.assertIn("A416", slots[0].map_file.name)
        self.assertIn("A189", slots[1].map_file.name)


class ResidueTests(unittest.TestCase):
    def test_chain_case_is_kept(self):
        residues = summary.parse_residues("A416,a189,A416")
        self.assertEqual(
            [(residue.chain, residue.resseq) for residue in residues],
            [("A", 416), ("a", 189)],
        )

    def test_pymol_residues_for_site_0_ignore_site_1_scripts(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp)
            first = run / "r-site0-iteration-01"
            second = run / "r-site1-iteration-01"
            first.mkdir()
            second.mkdir()
            (first / "figure.pml").write_text(
                "select site, xyz and chain A and resi 416\n"
                "select GLU, xyz and chain A and resi 189\n",
                encoding="utf-8",
            )
            (second / "figure.pml").write_text(
                "select site, xyz and chain A and resi 416\n"
                "select other, xyz and chain a and resi 20\n",
                encoding="utf-8",
            )
            site0 = summary.residues_from_pymol(run, site=0)
        self.assertEqual([str(residue) for residue in site0], ["A416", "A189"])

    def test_site_1_uses_its_map_chain_and_resid1_replaces_it(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp)
            site0 = run / "r-site0-iteration-01"
            site1 = run / "r-site1-iteration-01"
            site0.mkdir()
            site1.mkdir()
            (site0 / "figure.pml").write_text(
                "select site, xyz and chain A and resi 416\n",
                encoding="utf-8",
            )
            (site1 / "figure.pml").write_text(
                "select site, xyz and chain A and resi 416\n",
                encoding="utf-8",
            )
            _touch(site0, "ext_extended_OEC_A416_10A_site0_step01.map")
            _touch(site1, "ext_extended_OEC_A416_10A_site1_step01.map")
            alt = _touch(site1, "ext_extended_GLU_a189_10A_site1_step01.map")
            _pml(site0, "ext_extended_OEC_A416_10A_site0_step01.map")
            _pml(site1, "ext_extended_OEC_A416_10A_site1_step01.map")
            slots = summary.collect_iterations(run)
            auto = summary._residues_by_site(run, slots, None, None)
            explicit = summary._residues_by_site(
                run,
                slots,
                summary.parse_residues("A416,A170"),
                summary.parse_residues("a189,a170", option="--resid1"),
            )
        self.assertEqual([str(residue) for residue in auto[0]], ["A416"])
        self.assertEqual([str(residue) for residue in auto[1]], ["a189"])
        self.assertEqual(slots[1].map_file, alt)
        self.assertEqual([str(residue) for residue in explicit[0]], ["A416", "A170"])
        self.assertEqual([str(residue) for residue in explicit[1]], ["a189", "a170"])

    def test_site_1_default_includes_form_neighbours(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp)
            site0 = run / "r-site0-iteration-01"
            site1 = run / "r-site1-iteration-01"
            site0.mkdir()
            site1.mkdir()
            _touch(site0, "ext_extended_OEC_A416_10A_site0_step01.map")
            _touch(site1, "ext_extended_OEC_A416_10A_site1_step01.map")
            _touch(site1, "ext_extended_GLU_a189_10A_site1_step01.map")
            _pml(site0, "ext_extended_OEC_A416_10A_site0_step01.map")
            _pml(site1, "ext_extended_OEC_A416_10A_site1_step01.map")
            record = {
                "sites": [
                    {
                        "index": 1,
                        "chain": "a",
                        "resi": 189,
                        "extra_residues": [
                            {"chain": "a", "resi": 170, "label": "HIS170"},
                            {"chain": "A", "resi": 189, "label": "GLU189"},
                        ],
                    }
                ]
            }
            inputs = run / "inputs"
            inputs.mkdir()
            (inputs / "sites.json").write_text(
                json.dumps(record) + "\n",
                encoding="utf-8",
            )
            slots = summary.collect_iterations(run)
            auto = summary._residues_by_site(run, slots, None, None)
            explicit = summary._residues_by_site(
                run,
                slots,
                None,
                summary.parse_residues("a332", option="--resid1"),
            )
        self.assertEqual(
            [str(residue) for residue in auto[1]],
            ["a189", "a170", "A189"],
        )
        self.assertEqual([str(residue) for residue in explicit[1]], ["a332"])

    def test_a_clipped_model_keeps_chain_a_apart_from_chain_A(self):
        def record(serial, chain, resseq):
            line = [" "] * 54
            line[0:6] = list("ATOM  ")
            line[6:11] = list(f"{serial:5d}")
            line[12:16] = list(" CA ")
            line[17:20] = list("ALA")
            line[21] = chain
            line[22:26] = list(f"{resseq:4d}")
            return "".join(line)

        with tempfile.TemporaryDirectory() as tmp:
            source = Path(tmp) / "model.pdb"
            source.write_text(
                record(1, "A", 416) + "\n" + record(2, "a", 189) + "\nEND\n",
                encoding="utf-8",
            )
            dest = Path(tmp) / "clipped.pdb"
            filtered = summary.filter_pdb(
                source, dest, [summary.Residue("a", 189)]
            )
            atoms = [
                line
                for line in dest.read_text(encoding="utf-8").splitlines()
                if line.startswith("ATOM")
            ]
        self.assertEqual(filtered.natoms, 1)
        self.assertEqual(len(atoms), 1)
        self.assertEqual(atoms[0][21], "a")
        self.assertEqual(int(atoms[0][22:26]), 189)

    def test_resid1_is_rejected_for_one_site(self):
        slots = [summary.IterationSlot(site=None, step=1)]
        with self.assertRaises(SystemExit):
            summary._residues_by_site(
                Path("."),
                slots,
                summary.parse_residues("A416"),
                summary.parse_residues("a189", option="--resid1"),
            )


class ViewerScriptTests(unittest.TestCase):
    def _write(self, steps, include_final, writer):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "script"
            reference = _pdb("light_ref.pdb")
            final = _pdb("omit_reconstructed_final.pdb")
            writer(path, [reference], steps, [final], [summary.Residue("A", 416)], include_final)
            return path.read_text(encoding="utf-8")

    def test_a_single_site_script_does_not_mention_sites(self):
        step = summary.IterationSummary(step=1, added=_pdb("step01_added.pdb"))
        text = self._write([step], True, summary.write_vmd)
        chimera = self._write([step], True, summary.write_chimerax)
        self.assertIn("# step 01 placed atom", text)
        self.assertIn("reconstructed final, colored by atom name, no highlight", text)
        self.assertNotIn("site 0", text)
        self.assertNotIn("More than one site", text)
        self.assertIn("# step 01 placed atom", chimera)
        self.assertIn("reconstructed final, colored by element, no highlight", chimera)
        self.assertNotIn("site 0", chimera)

    def test_two_sites_load_in_order_without_maestro_groups(self):
        steps = [
            summary.IterationSummary(
                step=1, site=0, added=_pdb("site0_step01_added.pdb")
            ),
            summary.IterationSummary(
                step=2,
                site=0,
                added=_pdb("site0_step02_refined.pdb"),
                placed=False,
            ),
            summary.IterationSummary(
                step=1, site=1, added=_pdb("site1_step01_added.pdb")
            ),
        ]
        text = self._write(steps, False, summary.write_vmd)
        chimera = self._write(steps, False, summary.write_chimerax)
        self.assertLess(text.index("site 0 step 01"), text.index("site 0 step 02"))
        self.assertLess(text.index("site 0 step 02"), text.index("site 1 step 01"))
        self.assertIn("residual model, no highlight", text)
        self.assertNotIn("omit_reconstructed_final.pdb", text)
        self.assertIn("VMD has one molecule", text)
        self.assertLess(
            chimera.index("site 0 step 01"), chimera.index("site 1 step 01")
        )
        self.assertIn("ChimeraX has one model", chimera)
        self.assertNotIn("omit_reconstructed_final.pdb", chimera)
        site1 = summary.IterationSummary(
            step=1,
            site=1,
            added=_pdb("site1_step01_added.pdb"),
            residues=[summary.Residue("a", 189), summary.Residue("a", 170)],
        )
        site0 = summary.IterationSummary(
            step=1,
            site=0,
            added=_pdb("site0_step01_added.pdb"),
            residues=[summary.Residue("A", 416)],
        )
        split = self._write(
            [site0, site1],
            False,
            summary.write_vmd,
        )
        self.assertIn("(chain A and resid 416)", split)
        self.assertIn("(chain a and resid 189) or (chain a and resid 170)", split)
        self.assertLess(
            split.index("chain A and resid 416"),
            split.index("chain a and resid 189"),
        )
        with_final = self._write(steps, True, summary.write_vmd)
        self.assertGreater(
            with_final.index("load_colored {omit_reconstructed_final.pdb}"),
            with_final.index("site 1 step 01"),
        )


class MaestroCommandTests(unittest.TestCase):
    def _write(self, steps, include_final, residues=None):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "loadMaestro.cmd"
            reference = _pdb("light_ref.pdb")
            final = _pdb("omit_reconstructed_final.pdb")
            summary.write_maestro_commands(
                path,
                [reference],
                steps,
                [final],
                residues or [summary.Residue("A", 416)],
                include_final,
            )
            return path.read_text(encoding="utf-8")

    def test_a_single_site_script_colors_the_placed_atom_and_the_mesh(self):
        placed = summary.FilteredPdb(
            path=Path("step01_added.pdb"),
            natoms=2,
            highlight=summary.AtomRecord("A", 416, "GLU", "OE1", 12),
            highlight_index=1,
            newest_source=None,
            newest_source_kept=False,
        )
        step = summary.IterationSummary(
            step=1,
            added=placed,
            map_file=summary.MapCopy(
                path=Path("step01_omit.map"),
                stdev=0.2,
                level=0.25,
                sigma=1.5,
            ),
        )
        text = self._write([step], True)
        self.assertIn("# step 01 placed atom: A416 GLU OE1 serial 12", text)
        self.assertIn("coloratomrgb red=192 green=192 blue=192", text)
        self.assertIn("atom.i_pdb_PDB_serial 12", text)
        self.assertIn("coloratomrgb red=0 green=255 blue=0", text)
        self.assertIn('visimport entry=2 map_type="Fo-Fc" "step01_omit.map"', text)
        self.assertIn("isovalue=0.25000000", text)
        self.assertIn("invert_for_paired_surface=true", text)
        self.assertIn('surfacestyle "step01_omit-" entry=2 style=mesh', text)
        self.assertIn('color="blue"', text)
        self.assertIn('color="red"', text)
        self.assertIn("bounding_box=false", text)
        self.assertIn('entry_title="final"', text)
        self.assertIn('entrywsincludeonly entry "1"', text)
        self.assertNotIn("entrygroupcreate", text)
        self.assertNotIn("site 0", text)

    def test_two_sites_are_grouped_and_the_final_can_be_omitted(self):
        steps = [
            summary.IterationSummary(
                step=1,
                site=0,
                added=_pdb("site0_step01_added.pdb"),
                residues=[summary.Residue("A", 416)],
            ),
            summary.IterationSummary(
                step=2,
                site=0,
                added=_pdb("site0_step02_refined.pdb"),
                placed=False,
            ),
            summary.IterationSummary(
                step=1,
                site=1,
                added=_pdb("site1_step01_added.pdb"),
                residues=[summary.Residue("a", 189)],
            ),
        ]
        text = self._write(steps, False)
        self.assertLess(text.index("site 0 step 01"), text.index("site 0 step 02"))
        self.assertLess(text.index("site 0 step 02"), text.index("site 1 step 01"))
        self.assertIn("residual model, no highlight", text)
        self.assertIn('entrygroupcreate "Site 0"', text)
        self.assertIn('entrymovetogroup "Site 0"', text)
        self.assertIn('entrygroupcreate "Site 1"', text)
        self.assertIn("chain.name a AND res.num 189", text)
        self.assertNotIn("omit_reconstructed_final.pdb", text)
        self.assertNotIn('entry_title="final"', text)

    def test_a_missing_installation_writes_the_command_script(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            archive = folder / "loadMaestro.prjzip"
            archive.write_text("old project\n", encoding="utf-8")
            step = summary.IterationSummary(step=1, added=_pdb("step01_added.pdb"))
            with mock.patch.object(summary, "_schrodinger_run", return_value=None):
                with mock.patch.object(
                    summary,
                    "_write_maestro_project_via_schrodinger",
                    side_effect=AssertionError("schrodinger was launched"),
                ):
                    written = summary.write_maestro_project(
                        archive,
                        [_pdb("light_ref.pdb")],
                        [step],
                        [_pdb("omit_reconstructed_final.pdb")],
                        [summary.Residue("A", 416)],
                    )
            self.assertEqual(written, folder / "loadMaestro.cmd")
            self.assertIn("entryimport", written.read_text(encoding="utf-8"))
            self.assertFalse(archive.exists())

    def test_an_installed_launcher_keeps_the_project_archive(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            archive = folder / "loadMaestro.prjzip"
            command = folder / "loadMaestro.cmd"
            command.write_text("stale\n", encoding="utf-8")

            def fake_child(path, *_args, **_kwargs):
                path.write_text("project\n", encoding="utf-8")

            with mock.patch.object(
                summary, "_schrodinger_run", return_value=Path("run")
            ), mock.patch.object(
                summary,
                "_write_maestro_project_via_schrodinger",
                side_effect=fake_child,
            ):
                written = summary.write_maestro_project(
                    archive,
                    [_pdb("light_ref.pdb")],
                    [],
                    [_pdb("omit_reconstructed_final.pdb")],
                    [summary.Residue("A", 416)],
                )
            self.assertEqual(written, archive)
            self.assertEqual(archive.read_text(encoding="utf-8"), "project\n")
            self.assertFalse(command.exists())


def _atom_line(serial: int, name: str, resname: str, chain: str, resi: int) -> str:
    return (
        f"ATOM  {serial:5d} {name:>4s} {resname:>3s} {chain}{resi:4d}"
        "      1.000   2.000   3.000  1.00 20.00           C\n"
    )


def _write_model(path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        _atom_line(1, "CA", "GLU", "A", 189)
        + _atom_line(2, "MN", "OEX", "A", 416)
        + _atom_line(3, "CA", "GLU", "a", 170)
        + _atom_line(4, "CA", "GLU", "a", 189)
        + "END\n",
        encoding="utf-8",
    )


class OmitSummaryTests(unittest.TestCase):
    def _run(self, folder: Path, *, additional: bool) -> None:
        _write_model(folder / "inputs" / "reference.pdb")
        _write_model(folder / "inputs" / "omit.pdb")
        _write_model(folder / "omit_refined.pdb")
        (folder / "6w1v_DELFWT_omit_extended_OEC_A416_10A.map").write_text(
            "map\n", encoding="utf-8"
        )
        sites = [
            {
                "index": 0,
                "chain": "A",
                "resi": 416,
                "label": "OEC",
                "extra_residues": [{"chain": "A", "resi": 189}],
            }
        ]
        if additional:
            (folder / "6w1v_DELFWT_omit_extended_OEY_a170_10A.map").write_text(
                "map\n", encoding="utf-8"
            )
            sites.append(
                {
                    "index": 1,
                    "chain": "a",
                    "resi": 170,
                    "label": "OEY",
                    "extra_residues": [{"chain": "a", "resi": 189}],
                }
            )
        inputs = folder / "inputs"
        inputs.mkdir(parents=True, exist_ok=True)
        (inputs / "sites.json").write_text(
            json.dumps({"sites": sites}), encoding="utf-8"
        )

    def _prepare(self, folder: Path):
        def fake_copy(source, dest):
            dest.write_bytes(b"\0" * 1024)
            return summary.MapCopy(path=dest, stdev=0.2, level=0.35, sigma=1.5)

        with mock.patch.object(summary, "_schrodinger_run", return_value=None), mock.patch.object(
            summary, "copy_map", side_effect=fake_copy
        ):
            return summary.prepare(folder)

    def test_one_site_loads_the_three_models_and_the_clip(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            self._run(folder, additional=False)
            self._prepare(folder)
            script = (folder / "summary" / "loadMaestro.cmd").read_text(encoding="utf-8")
            self.assertIn('entry_title="reference"', script)
            self.assertIn('entry_title="omit"', script)
            self.assertIn('entry_title="final"', script)
            self.assertIn('visimport entry=3 map_type="Fo-Fc" "fofc.map"', script)
            self.assertIn('surfacestyle "fofc-" entry=3 style=mesh', script)
            self.assertIn("chain.name A AND res.num 416", script)
            self.assertIn("chain.name A AND res.num 189", script)
            self.assertNotIn("entrygroupcreate", script)
            self.assertNotIn("chain.name a", script)
            self.assertTrue((folder / "summary" / "reference.pdb").is_file())
            self.assertTrue((folder / "summary" / "omit.pdb").is_file())
            self.assertTrue((folder / "summary" / "final.pdb").is_file())
            vmd = (folder / "summary" / "loadVMD.cmd").read_text(encoding="utf-8")
            self.assertIn("load_reference {reference.pdb}", vmd)
            self.assertIn("# initial omit model", vmd)
            self.assertIn("# final refined model", vmd)

    def test_an_additional_site_is_a_second_group(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            self._run(folder, additional=True)
            self._prepare(folder)
            script = (folder / "summary" / "loadMaestro.cmd").read_text(encoding="utf-8")
            self.assertLess(script.index('entrygroupcreate "Site 0"'), script.index('entrygroupcreate "Site 1"'))
            self.assertIn('visimport entry=3 map_type="Fo-Fc" "site0_fofc.map"', script)
            self.assertIn('visimport entry=6 map_type="Fo-Fc" "site1_fofc.map"', script)
            self.assertIn('surfacestyle "site1_fofc-" entry=6 style=mesh', script)
            self.assertIn("chain.name a AND res.num 170", script)
            self.assertIn("chain.name a AND res.num 189", script)
            self.assertIn("# site 0 reference", script)
            self.assertIn("# site 1 final refined model", script)
            self.assertTrue((folder / "summary" / "site0_reference.pdb").is_file())
            self.assertTrue((folder / "summary" / "site1_final.pdb").is_file())

    def test_resid1_is_rejected_when_the_omit_run_has_one_site(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            self._run(folder, additional=False)
            with self.assertRaises(SystemExit):
                summary.prepare(
                    folder,
                    None,
                    summary.parse_residues("a170", option="--resid1"),
                )


class MaestroPayloadTests(unittest.TestCase):
    def test_site_and_the_final_flag_survive_the_schrodinger_payload(self):
        added = _pdb("site1_step01_refined.pdb")
        added.structure_path = Path("clip.pdb")
        step = summary.IterationSummary(
            step=1,
            site=1,
            placed=False,
            added=added,
        )
        payload = summary._maestro_payload(
            Path("loadMaestro.prjzip"),
            [_pdb("light_ref.pdb")],
            [step],
            [_pdb("omit_reconstructed_final.pdb")],
            include_final=False,
        )
        _archive, _references, steps, _finals, include_final = (
            summary._maestro_from_payload(payload)
        )
        self.assertFalse(include_final)
        self.assertEqual(steps[0].site, 1)
        self.assertFalse(steps[0].placed)
        self.assertEqual(steps[0].step, 1)
        self.assertEqual(steps[0].added.path, Path("site1_step01_refined.pdb"))
        self.assertEqual(steps[0].added.structure_path, Path("clip.pdb"))


if __name__ == "__main__":
    unittest.main()
