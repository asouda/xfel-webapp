"""How the reconstruction summary reads one site, an extra map, and two sites."""

import json
import tempfile
import unittest
from pathlib import Path

import prepare_reconstruction_summary as summary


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


class MaestroPayloadTests(unittest.TestCase):
    def test_site_and_the_final_flag_survive_the_schrodinger_payload(self):
        step = summary.IterationSummary(
            step=1,
            site=1,
            placed=False,
            added=_pdb("site1_step01_refined.pdb"),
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


if __name__ == "__main__":
    unittest.main()
