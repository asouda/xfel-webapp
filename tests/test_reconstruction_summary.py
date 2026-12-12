"""How the reconstruction summary reads one site, an extra map, and two sites."""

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
    def test_pymol_residues_are_read_from_both_sites(self):
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp)
            first = run / "r-site0-iteration-01"
            second = run / "r-site1-iteration-01"
            first.mkdir()
            second.mkdir()
            (first / "figure.pml").write_text(
                "select site, xyz and chain A and resi 416\n",
                encoding="utf-8",
            )
            (second / "figure.pml").write_text(
                "select site, xyz and chain A and resi 416\n"
                "select GLU, xyz and chain A and resi 189\n",
                encoding="utf-8",
            )
            residues = summary.residues_from_pymol(run)
        self.assertEqual([str(residue) for residue in residues], ["A416", "A189"])

    def test_a_two_site_map_adds_its_residue_after_the_pymol_list(self):
        residues = [summary.Residue("A", 416)]
        slots = [
            summary.IterationSlot(
                site=0,
                step=1,
                map_file=Path("ext_extended_OEC_A416_10A_site0_step01.map"),
            ),
            summary.IterationSlot(
                site=1,
                step=1,
                map_file=Path("ext_extended_GLU_A189_10A_site1_step01.map"),
            ),
        ]
        merged = summary._add_map_residues(residues, slots)
        self.assertEqual([str(residue) for residue in merged], ["A416", "A189"])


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
