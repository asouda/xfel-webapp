"""Local site for the XFEL electron-density workflows."""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import threading
import time
import traceback
import uuid
from pathlib import Path

from flask import Flask, abort, jsonify, render_template, request, send_file
from werkzeug.utils import secure_filename

from xfel_web.ccp4 import (
    LIPID_PIGMENT,
    probe_software,
    pymol_scene_links,
    scan_hetatm,
    viewer_pymol_text,
)
from scripts.prepare_summary import parse_residues, prepare, run_directory
from xfel_web.forms import FormError, decompress_gzip, parse_job
from xfel_web.interrupt import CalculationStopped, Interrupt, activate, deactivate
from xfel_web.pipelines import RUNNERS
from xfel_web.reconstruction import format_duration, write_reconstruction_inputs, write_sites_file

WEB_ROOT = Path(__file__).resolve().parent
RUNTIME = WEB_ROOT / "runtime" / "jobs"
RUNTIME.mkdir(parents=True, exist_ok=True)

app = Flask(__name__)
app.config["MAX_CONTENT_LENGTH"] = 800 * 1024 * 1024

_JOBS: dict[str, dict] = {}
_JOBS_LOCK = threading.Lock()
_PROBE_CACHE: dict[str, tuple[float, dict]] = {}


def _existing(relative: str) -> str:
    path = (WEB_ROOT / relative).resolve()
    return str(path) if path.is_file() else ""


def _output_default(name: str) -> str:
    return str((WEB_ROOT / "runs" / name).resolve())


WORKFLOWS = {
    "fofo": {
        "slug": "fofo",
        "nav": "Fo−Fo map",
        "title": "Isomorphous Fo−Fo difference map",
        "kicker": "Signed difference map",
        "card": "Signed difference density between a dark reference dataset and a light, activated dataset.",
        "how": "cif2mtz and a zero-cycle REFMAC prepare both amplitude sets. cad and scaleit put them on one phase set, fft builds |F_light| − |F_dark|, and Coot plus PyMOL draw the ±nσ surfaces.",
        "scan_key": "light_pdb",
        "scan_label": "light coordinates",
        "files": [
            ("dark_pdb", "Dark coordinates", "Reference model, PDB or mmCIF."),
            ("light_pdb", "Light coordinates", "Activated model. The figure is drawn on this structure."),
            ("dark_sf", "Dark structure factors", "mmCIF reflection file, usually {id}-sf.cif."),
            ("light_sf", "Light structure factors", "mmCIF reflection file for the activated dataset."),
            ("dark_validation", "Dark 2Fo−Fc coefficients", "Validation map coefficients. Used only if phases come from the dark model."),
            ("light_validation", "Light 2Fo−Fc coefficients", "Validation FWT/PHWT file. The default phase source."),
        ],
        "paths": {
            "dark_pdb": _existing("data/6w1o.pdb"),
            "light_pdb": _existing("data/6w1v.pdb"),
            "dark_sf": _existing("data/6w1o-sf.cif"),
            "light_sf": _existing("data/6w1v-sf.cif"),
            "dark_validation": _existing("data/6w1o_validation_2fo-fc_map_coef.cif"),
            "light_validation": _existing("data/6w1v_validation_2fo-fc_map_coef.cif"),
        },
        "defaults": {
            "dark_id": "6w1o",
            "light_id": "6w1v",
            "phase_source": "light_validation",
            "sigma_levels": "3, 4, 5",
            "surface": "mesh",
            "lowres": "20",
            "dmin": "2.10",
            "png_width": "1600",
            "png_height": "800",
        },
    },
    "refinement": {
        "slug": "refinement",
        "nav": "Omit mFo−DFc",
        "title": "Omit-model mFo−DFc map",
        "kicker": "Weighted difference map with refinement",
        "card": "Weighted difference map of an omit model against one set of observed amplitudes, with optional REFMAC.",
        "how": "An mmCIF of intensities is converted with cif2mtz. An MTZ of reflections can be supplied instead. ctruncate converts intensities to amplitudes when the file does not already contain them. REFMAC writes the weighted DELFWT coefficient for the number of cycles you set. fft transforms it, optionally on the finer grid of a higher resolution with the extra terms set to zero, then Coot and PyMOL produce the figure. When that cycle count is greater than zero, the page under the 3D viewer reports the cycles, the initial and final R factor and free R factor, the coordinate RMSD, a plot of R factor against cycle, and a plot of the positional shifts against cycle.",
        "scan_key": "dark_pdb",
        "scan_label": "omit-model coordinates",
        "files": [
            ("dark_pdb", "Omit-model coordinates", "Single-conformation model the map is calculated from."),
            ("light_pdb", "Light coordinates", "Coordinates of the observed dataset. The map uses the omit model. The 3D viewer can draw this site in ball and stick."),
            ("light_sf", "Observed structure factors", "mmCIF or MTZ. An mmCIF of intensities is converted with cif2mtz. An MTZ is used as the reflection file. Intensities still go through ctruncate. Amplitudes named F/SIGF, FP/SIGFP, FOBS/SIGFOBS, or FMEAN/SIGFMEAN are passed to REFMAC. A FREE column, when present, is the free set."),
        ],
        "paths": {
            "dark_pdb": _existing("data/6w1v_omitO6_single_confB.pdb"),
            "light_pdb": _existing("data/6w1v.pdb"),
            "light_sf": _existing("data/6w1v-sf.cif"),
        },
        "defaults": {
            "dark_id": "6w1v_omitO6_single_confB",
            "light_id": "6w1v",
            "sigma_levels": "3.5",
            "surface": "mesh",
            "refmac_ncyc": "0",
            "distance_sigma": "0.5",
            "angle_sigma": "25",
            "dihedral_sigma": "10",
            "distance_restraints": "A 416 MN1 | A 416 O5 | |\nA 416 MN3 | A 416 O5 | |\nA 416 MN4 | A 416 O5 | |\nA 416 CA1 | A 416 O5 | |",
            "angle_restraints": "A 416 MN3 | A 416 O5 | A 416 MN4 | |\nA 416 MN3 | A 416 O5 | A 416 CA1 | |\nA 416 MN4 | A 416 O5 | A 416 CA1 | |\nA 416 O5 | A 416 CA1 | A 416 O1 | |\nA 416 O2 | A 416 MN3 | A 416 O5 | |\nA 416 O3 | A 416 MN3 | A 416 O5 | |\nA 416 O4 | A 416 MN3 | A 416 O5 | |\nA 416 O4 | A 416 MN4 | A 416 O5 | |",
            "dihedral_restraints": "",
            "exclude_restraints": "",
            "vdw_exclude_pairs": "",
            "harmonic_sigma": "0.1",
            "harmonic_protein_sigma": "0.1",
            "lowres": "30",
            "dmin": "1.89",
            "png_width": "1600",
            "png_height": "800",
        },
    },
    "reconstruct": {
        "slug": "reconstruct",
        "nav": "Reconstruct",
        "title": "Reconstruct the model from the omit mFo−DFc maps",
        "kicker": "Omit-map reconstruction",
        "card": "Add missing atoms one at a time by placing each one on the highest peak of the omit-model difference map.",
        "how": "Each iteration refines the omit model and calculates the omit mFo−DFc map. The highest peak is matched to the nearest eligible heavy atom in the reference model, and that atom is inserted into the refined coordinates. A peak whose voxel density is below the density cutoff is treated as noise and stops that site. The next iteration starts from the model that received an atom. By default the atom must be absent from the omit model. The form can instead make every heavy atom eligible. An atom that is already present is then moved to the peak: its old record is removed and the reference record is written at the peak. The viewer can pause every few iterations. When an additional site is reconstructed too, the main site runs first and the additional site then runs from that model. Each site has its own atom count, eligible atoms, and density cutoff. A final cycle count can refine the finished model after every selected site.",
        "scan_key": "dark_pdb",
        "scan_label": "starting omit-model coordinates",
        "files": [
            ("dark_pdb", "Starting omit-model coordinates", "PDB model the reconstruction starts from. Atoms or residues that should be rebuilt are absent from this file."),
            ("light_pdb", "Reference model", "PDB model that supplies the atoms to add. The 3D viewer can draw this site in ball and stick so the rebuilt model can be compared with it."),
            ("light_sf", "Observed structure factors", "mmCIF or MTZ. An mmCIF of intensities is converted with cif2mtz. An MTZ is used as the reflection file. Intensities still go through ctruncate. Amplitudes named F/SIGF, FP/SIGFP, FOBS/SIGFOBS, or FMEAN/SIGFMEAN are passed to REFMAC. A FREE column, when present, is the free set."),
        ],
        "paths": {
            "dark_pdb": _existing("data/6w1v_omitO6_single_confB.pdb"),
            "light_pdb": _existing("data/6w1v.pdb"),
            "light_sf": _existing("data/6w1v-sf.cif"),
        },
        "defaults": {
            "dark_id": "6w1v_omitO6_single_confB",
            "light_id": "6w1v",
            "sigma_levels": "3.5",
            "surface": "mesh",
            "refmac_ncyc": "0",
            "initial_refmac_ncyc": "0",
            "final_refmac_ncyc": "0",
            "distance_sigma": "0.5",
            "angle_sigma": "25",
            "dihedral_sigma": "10",
            "distance_restraints": "",
            "angle_restraints": "",
            "dihedral_restraints": "",
            "exclude_restraints": "",
            "vdw_exclude_pairs": "",
            "n_atoms": "1",
            "density_cutoff": "0",
            "n_check_map": "0",
            "harmonic_sigma": "0.1",
            "link_distance_sigma": "0.02",
            "harmonic_position_sigma": "0.03",
            "harmonic_protein_sigma": "0.1",
            "neighborhood_size": "3",
            "spline_order": "3",
            "lowres": "30",
            "dmin": "1.89",
            "png_width": "1600",
            "png_height": "800",
        },
    },
    "twofofc": {
        "slug": "twofofc",
        "nav": "2Fo−Fc map",
        "title": "Sharpened 2mFo−DFc map",
        "kicker": "Sharpened density map",
        "card": "Weighted electron density from deposited validation coefficients, sharpened and drawn on the model.",
        "how": "fft sharpens the deposited FWT amplitudes by a B-factor shift and transforms them with PHWT. Coot clips the site, and PyMOL draws one isosurface at each σ level.",
        "scan_key": "pdb",
        "scan_label": "coordinates",
        "files": [
            ("pdb", "Coordinates", "Model drawn on the map and used to extend it."),
            ("sf", "Structure factors", "mmCIF reflections. Their resolution range is the default FFT shell."),
            ("validation", "Validation 2Fo−Fc coefficients", "FWT and PHWT. This file is the map, not a difference map."),
        ],
        "paths": {
            "pdb": _existing("data/9z35/9z35.pdb"),
            "sf": _existing("data/9z35/9z35-sf.cif"),
            "validation": _existing("data/9z35/9z35_validation_2fo-fc_map_coef.cif"),
        },
        "defaults": {
            "pdb_id": "9z35",
            "delta_b": "-40",
            "sigma_levels": "2, 3.5",
            "viewer_sigma_min": "1",
            "viewer_sigma_max": "5",
            "surface": "solid",
            "lowres": "30",
            "dmin": "2.09",
            "png_width": "1600",
            "png_height": "800",
        },
    },
}

# Monomer A and Monomer B from data/9z35/9z35_ConfA_OEX_site.txt.
# The first line of each list is the site. The rest are neighbouring residues.
_MONOMER_A_NEIGHBOURS = "\n".join(
    [
        "A 170 ASP",
        "A 189 GLU",
        "A 332 HIS",
        "A 333 GLU",
        "A 342 ASP",
        "A 344 ALA",
        "C 354 GLU",
        "A 712 HOH",
        "A 738 HOH",
        "A 814 HOH",
        "A 856 HOH",
    ]
)
_MONOMER_B_NEIGHBOURS = "\n".join(
    [
        "a 170 ASP",
        "a 189 GLU",
        "a 332 HIS",
        "a 333 GLU",
        "a 342 ASP",
        "a 344 ALA",
        "c 354 GLU",
        "a 702 HOH",
        "a 729 HOH",
        "a 765 HOH",
        "a 816 HOH",
    ]
)

SHARED_DEFAULTS = {
    "ccp4_root": "/Applications/ccp4-9",
    "resolution_source": "sf",
    "map_border": "5",
    "export_radius": "10",
    "carve": "3",
    "contour_mode": "sigma",
    "viewer_sigma_min": "-5",
    "viewer_sigma_max": "5",
    "site_chain": "A",
    "site_resi": "602",
    "site_label": "OEX",
    "extra_residues": _MONOMER_A_NEIGHBOURS,
    "alt_site_chain": "a",
    "alt_site_resi": "602",
    "alt_site_label": "OEX",
    "alt_extra_residues": _MONOMER_B_NEIGHBOURS,
}


def _job_path(job_id: str) -> Path:
    return RUNTIME / f"{job_id}.json"


def _save_job(job: dict) -> None:
    payload = {
        "id": job["id"],
        "workflow": job["workflow"],
        "status": job["status"],
        "error": job.get("error"),
        "created": job["created"],
        "log_path": job["log_path"],
        "result": job.get("result"),
        "elapsed": job.get("elapsed"),
    }
    _job_path(job["id"]).write_text(json.dumps(payload, indent=2) + "\n")


def _load_jobs() -> None:
    for path in RUNTIME.glob("*.json"):
        try:
            data = json.loads(path.read_text())
        except (OSError, json.JSONDecodeError):
            continue
        if data.get("status") in {"running", "paused", "stopping"}:
            data["status"] = "failed"
            data["error"] = "The server stopped while this calculation was running. Files already written were left in the output directory."
            path.write_text(json.dumps(data, indent=2) + "\n")
        _JOBS[data["id"]] = data


_load_jobs()


class _Log:
    def __init__(self, path: Path):
        self.path = path
        self.lock = threading.Lock()

    def __call__(self, message: str = "") -> None:
        text = str(message).rstrip("\n")
        with self.lock:
            with self.path.open("a", encoding="utf-8") as handle:
                handle.write(text + "\n")
        print(text, flush=True)


def _note_step(job_id: str, step, site: int | None = None) -> None:
    """Remember the reconstruction iteration shown in the calculation status."""
    with _JOBS_LOCK:
        if step == "final":
            _JOBS[job_id]["step"] = "final"
            _JOBS[job_id].pop("site", None)
            return
        _JOBS[job_id]["step"] = int(step)
        if site is None:
            _JOBS[job_id].pop("site", None)
        else:
            _JOBS[job_id]["site"] = int(site)


def _note_steps(job_id: str, steps: list) -> None:
    """Remember reconstruction rows that have finished, while the job keeps running."""
    with _JOBS_LOCK:
        _JOBS[job_id]["steps"] = [dict(row) for row in steps]


class _ReportingLog:
    """Job log that notices a stop request on the calculation thread.

    ``unchecked`` writes a line without that check. The reader thread for a
    CCP4 program uses it, so a stop is raised on the calculation thread.
    """

    def __init__(self, log: _Log, interrupt: Interrupt):
        self.unchecked = log
        self._interrupt = interrupt

    def __call__(self, message: str = "") -> None:
        self._interrupt.check()
        self.unchecked(message)


def _mark_stopped(job: dict, log: _Log) -> None:
    log("")
    log("Stopped. The inputs were left as they are. Files already written were left in the output directory.")
    with _JOBS_LOCK:
        job["status"] = "stopped"
        job["error"] = None
        _save_job(job)


def _pause_job(job_id: str, partial: dict) -> None:
    """Hold a reconstruction at a map check until the viewer asks to continue."""
    event = threading.Event()
    with _JOBS_LOCK:
        job = _JOBS[job_id]
        interrupt = job.get("interrupt")
        if interrupt is not None and interrupt.event.is_set():
            waiting = False
        else:
            job["status"] = "paused"
            job["result"] = partial
            job["resume"] = event
            _save_job(job)
            waiting = True
    if not waiting:
        if interrupt is not None:
            interrupt.check()
        return
    waited_from = time.perf_counter()
    event.wait()
    waited = time.perf_counter() - waited_from
    with _JOBS_LOCK:
        job = _JOBS[job_id]
        job["paused"] = float(job.get("paused") or 0.0) + waited
    if interrupt is not None and interrupt.event.is_set():
        with _JOBS_LOCK:
            job = _JOBS[job_id]
            job["resume"] = None
        interrupt.check()
    with _JOBS_LOCK:
        job = _JOBS[job_id]
        if interrupt is not None and interrupt.event.is_set():
            job["resume"] = None
            _save_job(job)
        else:
            job["status"] = "running"
            job["resume"] = None
            _save_job(job)
    if interrupt is not None:
        interrupt.check()


def _execute(job_id: str) -> None:
    with _JOBS_LOCK:
        job = _JOBS[job_id]
        interrupt = job.get("interrupt")
        if interrupt is None:
            interrupt = Interrupt()
            job["interrupt"] = interrupt
        if not interrupt.event.is_set() and job.get("status") != "stopping":
            job["status"] = "running"
            _save_job(job)
        config = job["config"]
        workflow = job["workflow"]
    log = _Log(Path(job["log_path"]))
    emit = _ReportingLog(log, interrupt)
    started_at = time.perf_counter()

    def elapsed_text() -> tuple[str, str]:
        wall = time.perf_counter() - started_at
        with _JOBS_LOCK:
            paused = min(float(_JOBS[job_id].get("paused") or 0.0), wall)
            _JOBS[job_id]["elapsed"] = format_duration(wall)
            _save_job(_JOBS[job_id])
        note = ""
        if paused >= 1:
            note = f" Of that, {format_duration(paused)} was spent paused for a map check."
        return format_duration(wall), note

    token = activate(interrupt)
    try:
        try:
            interrupt.check()
            if workflow == "reconstruct":
                result = RUNNERS[workflow](
                    config,
                    emit,
                    pause=lambda partial: _pause_job(job_id, partial),
                    report_step=lambda step, site=None: _note_step(job_id, step, site),
                    report_row=lambda rows: _note_steps(job_id, rows),
                )
            else:
                result = RUNNERS[workflow](config, emit)
            with _JOBS_LOCK:
                job["result"] = result
                if interrupt.event.is_set() or job.get("status") in {"stopping", "stopped"}:
                    job["status"] = "stopped"
                    job["error"] = None
                    outcome = "stopped"
                else:
                    job["status"] = "succeeded"
                    job["error"] = None
                    outcome = "succeeded"
                _save_job(job)
            duration, pause_note = elapsed_text()
            if outcome == "stopped":
                log("")
                log(
                    "Stopped. The inputs were left as they are. "
                    "Files already written were left in the output directory."
                )
            else:
                log("")
                log("Finished.")
                log(result["caption"])
            log(f"Total time: {duration}.{pause_note}")
        except CalculationStopped:
            duration, pause_note = elapsed_text()
            _mark_stopped(job, log)
            log(f"Total time: {duration}.{pause_note}")
        except Exception as exc:
            if interrupt.event.is_set():
                duration, pause_note = elapsed_text()
                _mark_stopped(job, log)
                log(f"Total time: {duration}.{pause_note}")
            else:
                duration, pause_note = elapsed_text()
                log("")
                log(f"Failed: {exc}")
                log(traceback.format_exc())
                log(f"Total time: {duration}.{pause_note}")
                with _JOBS_LOCK:
                    job["status"] = "failed"
                    job["error"] = str(exc)
                    _save_job(job)
    finally:
        deactivate(token)


def _software(ccp4_root: str) -> dict:
    now = time.time()
    cached = _PROBE_CACHE.get(ccp4_root)
    if cached and now - cached[0] < 60:
        return cached[1]
    report = probe_software(ccp4_root)
    _PROBE_CACHE[ccp4_root] = (now, report)
    return report


@app.get("/")
def index():
    root = request.args.get("ccp4_root", "/Applications/ccp4-9")
    return render_template(
        "index.html",
        workflows=WORKFLOWS,
        software=_software(root),
        ccp4_root=root,
    )


@app.get("/workflow/<slug>")
def workflow(slug: str):
    spec = WORKFLOWS.get(slug)
    if spec is None:
        abort(404)
    defaults = {**SHARED_DEFAULTS, **spec["defaults"], "output_dir": _output_default(slug)}
    return render_template(
        "workflow.html",
        spec=spec,
        defaults=defaults,
        paths=spec["paths"],
        workflows=WORKFLOWS,
    )


@app.get("/api/software")
def software():
    root = request.args.get("ccp4_root", "/Applications/ccp4-9")
    return jsonify(_software(root))


@app.post("/api/scan")
def scan():
    upload = request.files.get("file")
    raw_path = (request.form.get("path") or "").strip()
    folder = WEB_ROOT / "runtime" / "scans"
    if upload and upload.filename:
        folder.mkdir(parents=True, exist_ok=True)
        filename = secure_filename(upload.filename) or "coordinates.pdb"
        dest = folder / f"{uuid.uuid4().hex}_{filename}"
        upload.save(dest)
        pdb_path = dest
    elif raw_path:
        pdb_path = Path(raw_path).expanduser()
        if not pdb_path.is_absolute():
            pdb_path = (WEB_ROOT / pdb_path).resolve()
    else:
        return jsonify({"error": "Choose a coordinate file or enter its path."}), 400
    if not pdb_path.is_file():
        return jsonify({"error": f"Coordinate file not found: {pdb_path}"}), 400
    try:
        if pdb_path.name.lower().endswith(".gz"):
            folder.mkdir(parents=True, exist_ok=True)
            pdb_path = decompress_gzip(pdb_path, folder, "Coordinate file", dest_name=pdb_path.name)
        rows = scan_hetatm(pdb_path)
    except FormError as exc:
        return jsonify({"error": str(exc)}), 400
    except OSError as exc:
        return jsonify({"error": str(exc)}), 400
    visible = []
    for rec in rows:
        if rec["resname"] in LIPID_PIGMENT:
            continue
        visible.append(
            {
                "chain": rec["chain"],
                "resi": rec["resi"],
                "resname": rec["resname"],
                "natoms": len(rec["atoms"]),
                "occ": f"{rec['occ'][0]:.2f}–{rec['occ'][1]:.2f}",
                "atoms": " ".join(sorted(rec["atoms"])[:12]),
            }
        )
    return jsonify(
        {
            "file": pdb_path.name,
            "shown": len(visible),
            "total": len(rows),
            "rows": visible[:250],
        }
    )


@app.post("/api/jobs/<slug>")
def start_job(slug: str):
    if slug not in RUNNERS:
        abort(404)
    try:
        config = parse_job(slug, request.form, request.files, WEB_ROOT)
    except FormError as exc:
        return jsonify({"error": str(exc)}), 400
    job_id = uuid.uuid4().hex
    log_path = RUNTIME / f"{job_id}.log"
    log_path.write_text("")
    job = {
        "id": job_id,
        "workflow": slug,
        "status": "queued",
        "error": None,
        "created": time.time(),
        "log_path": str(log_path),
        "config": config,
        "result": None,
        "interrupt": Interrupt(),
    }
    with _JOBS_LOCK:
        _JOBS[job_id] = job
        _save_job(job)
    threading.Thread(target=_execute, args=(job_id,), daemon=True).start()
    return jsonify({"id": job_id, "output_dir": str(config["output_dir"])})


def _get_job(job_id: str) -> dict:
    if not job_id or len(job_id) != 32:
        abort(404)
    with _JOBS_LOCK:
        job = _JOBS.get(job_id)
    if job is None:
        abort(404)
    return job


def _script_links(result: dict) -> dict:
    """Bonds, distances, and map path taken from the PyMOL script for this job."""
    empty = {"map": None, "bonds": [], "distances": []}
    script = result.get("pymol_script")
    if not script:
        return empty
    path = Path(script)
    if not path.is_file():
        return empty
    return pymol_scene_links(path)


def _viewer_map_file(result: dict, links: dict) -> Path:
    """Serve the map the PyMOL script loads, which is the Coot site fragment."""
    fallback = Path((result.get("viewer") or {}).get("map", ""))
    loaded = links.get("map")
    if not loaded or not result.get("output_dir"):
        return fallback
    candidate = Path(loaded)
    try:
        candidate.resolve().relative_to(Path(result["output_dir"]).resolve())
    except ValueError:
        return fallback
    if candidate.is_file():
        return candidate
    return fallback


@app.get("/api/jobs/<job_id>")
def job_status(job_id: str):
    job = _get_job(job_id)
    try:
        offset = max(0, int(request.args.get("offset", "0")))
    except ValueError:
        offset = 0
    log_path = Path(job["log_path"])
    chunk = ""
    next_offset = offset
    if log_path.is_file():
        with log_path.open("r", encoding="utf-8", errors="replace") as handle:
            handle.seek(offset)
            chunk = handle.read(120_000)
            next_offset = handle.tell()
    result = job.get("result")
    public_result = None
    if result:
        links = _script_links(result)
        viewer = None
        if result.get("viewer"):
            viewer = {
                **result["viewer"],
                "model_url": f"/api/jobs/{job_id}/viewer/model",
                "map_url": f"/api/jobs/{job_id}/viewer/map",
                "map_file": _viewer_map_file(result, links).name,
                "bonds": links["bonds"],
                "distances": links["distances"],
            }
            # The sharpened 2mFo−DFc figure keeps density within this radius of
            # the model. The viewer uses the same radius on the Coot fragment.
            if job.get("workflow") == "twofofc" and links.get("carve"):
                viewer["carve"] = links["carve"]
            if viewer.get("light_model"):
                viewer["light_model_url"] = f"/api/jobs/{job_id}/viewer/light"
            additional = viewer.get("additional")
            if additional and additional.get("map"):
                viewer["additional"] = {
                    **additional,
                    "map_url": f"/api/jobs/{job_id}/viewer/altmap",
                    "map_file": Path(additional["map"]).name,
                }
        figure = Path(result.get("figure") or "")
        public_result = {
            "caption": result["caption"],
            "output_dir": result["output_dir"],
            "final_map": result["final_map"],
            "fragment": result["fragment"],
            "pymol_script": result["pymol_script"],
            "additional_fragment": result.get("additional_fragment"),
            "figure_url": f"/api/jobs/{job_id}/figure" if figure.is_file() else None,
            "viewer": viewer,
            "files": result["files"],
            "steps": result.get("steps"),
        }
        if result.get("refinement"):
            public_result["refinement"] = result["refinement"]
        if result.get("view_id"):
            public_result["view_id"] = result["view_id"]
            public_result["checkpoint"] = bool(result.get("checkpoint"))
            public_result["iteration"] = result.get("iteration")
            if result.get("site") is not None:
                public_result["site"] = result.get("site")
            if result.get("final_refinement"):
                public_result["final_refinement"] = True
    live_steps = job.get("steps") or []
    result_steps = (public_result or {}).get("steps") or []
    steps = result_steps if len(result_steps) >= len(live_steps) else live_steps
    return jsonify(
        {
            "id": job_id,
            "status": job["status"],
            "step": job.get("step"),
            "site": job.get("site"),
            "error": job.get("error"),
            "log": chunk,
            "offset": next_offset,
            "result": public_result,
            "steps": steps or None,
            "elapsed": job.get("elapsed"),
        }
    )


@app.post("/api/jobs/<job_id>/continue")
def job_continue(job_id: str):
    """Resume a reconstruction that is paused on a residual-map check."""
    job = _get_job(job_id)
    with _JOBS_LOCK:
        if job.get("status") != "paused":
            return jsonify({"error": "This calculation is not waiting to continue."}), 400
        event = job.get("resume")
        if event is None:
            return jsonify({"error": "This calculation cannot be continued."}), 400
        job["status"] = "running"
        job["resume"] = None
        _save_job(job)
    event.set()
    return jsonify({"ok": True})


@app.post("/api/jobs/<job_id>/stop")
def job_stop(job_id: str):
    """Interrupt a running calculation and leave its form values untouched."""
    job = _get_job(job_id)
    with _JOBS_LOCK:
        status = job.get("status")
        if status not in {"queued", "running", "paused", "stopping"}:
            return jsonify({"ok": True, "status": status})
        if status != "stopping":
            job["status"] = "stopping"
            _save_job(job)
        interrupt = job.get("interrupt")
        resume = job.get("resume")
    if interrupt is not None:
        interrupt.request()
    if resume is not None:
        resume.set()
    return jsonify({"ok": True})


@app.post("/api/jobs/<job_id>/snapshot")
def job_snapshot(job_id: str):
    """Store a PNG of the interactive view, after the user has moved the camera."""
    job = _get_job(job_id)
    if job.get("status") not in {"succeeded", "paused"}:
        return jsonify({"error": "The scene is not ready to save."}), 400
    result = job.get("result") or {}
    output_dir = Path(result.get("output_dir") or "")
    if not output_dir.is_dir():
        return jsonify({"error": "The output directory for this calculation is not available."}), 400
    upload = request.files.get("image")
    if upload is None:
        return jsonify({"error": "No image was sent."}), 400
    data = upload.read(40 * 1024 * 1024 + 1)
    if len(data) < 8 or data[:8] != b"\x89PNG\r\n\x1a\n":
        return jsonify({"error": "The image is not a PNG."}), 400
    if len(data) > 40 * 1024 * 1024:
        return jsonify({"error": "The image is too large to save."}), 400
    stamp = time.strftime("%Y%m%d-%H%M%S")
    millis = int((time.time() % 1) * 1000)
    dest = output_dir / f"viewer_{stamp}-{millis:03d}.png"
    while dest.exists():
        millis = (millis + 1) % 1000
        dest = output_dir / f"viewer_{stamp}-{millis:03d}.png"
    dest.write_bytes(data)
    with _JOBS_LOCK:
        files = result.setdefault("files", [])
        files.append({"role": "Viewer snapshot", "path": str(dest)})
        _save_job(job)
    return jsonify({"path": str(dest), "name": dest.name})


def _remember_sites(output_dir: Path, job: dict) -> None:
    """Write ``inputs/sites.json`` when this run did not save it.

    A reconstruction started after this record existed already has the file.
    An earlier run still has the sites on the job: the parsed form while the
    server is up, or the viewer scene saved with the result. The parsed form
    also supplies ``inputs/form_inputs.json``.
    """
    output_dir = run_directory(output_dir)
    if (output_dir / "inputs" / "sites.json").is_file():
        return
    config = job.get("config") or {}
    if config.get("site_chain") or isinstance(config.get("additional_site"), dict):
        write_reconstruction_inputs(output_dir, config)
        return
    viewer = (job.get("result") or {}).get("viewer") or {}
    sites = []
    main = viewer.get("site")
    if isinstance(main, dict) and main.get("chain") is not None and main.get("resi") is not None:
        sites.append(
            {
                "index": 0,
                "chain": str(main["chain"]),
                "resi": int(main["resi"]),
                "label": str(viewer.get("site_label") or ""),
                "extra_residues": viewer.get("extra_residues") or [],
            }
        )
    additional = viewer.get("additional") or {}
    recorded = additional.get("site")
    if isinstance(recorded, dict) and recorded.get("chain") is not None and recorded.get("resi") is not None:
        sites.append(
            {
                "index": 1,
                "chain": str(recorded["chain"]),
                "resi": int(recorded["resi"]),
                "label": str(additional.get("label") or ""),
                "extra_residues": additional.get("extra_residues") or [],
                "reconstructed": True,
            }
        )
    if sites:
        write_sites_file(output_dir, sites)


def _remember_omit_models(output_dir: Path, job: dict) -> None:
    """Save the reference and omit models when this run did not.

    A calculation started with this record already has ``inputs/reference``
    and ``inputs/omit``. An earlier run still has the paths on the job while
    the server is up.
    """
    output_dir = run_directory(output_dir)
    inputs = output_dir / "inputs"
    if any(inputs.glob("reference.*")) and any(inputs.glob("omit.*")):
        return
    config = job.get("config") or {}
    files = config.get("files") or {}
    if not files.get("light_pdb") or not files.get("dark_pdb"):
        return
    from xfel_web.pipelines import save_omit_inputs

    save_omit_inputs(output_dir, config)


@app.post("/api/jobs/<job_id>/summary")
def job_summary(job_id: str):
    """Write summary/ for a finished reconstruction or omit map, including Maestro."""
    job = _get_job(job_id)
    workflow = job.get("workflow")
    if workflow not in {"reconstruct", "refinement"}:
        return jsonify({"error": "This calculation has no summary."}), 400
    if job.get("status") != "succeeded":
        return jsonify({"error": "The calculation has not finished."}), 400
    result = job.get("result") or {}
    output_dir = Path(result.get("output_dir") or "")
    if not output_dir.is_dir():
        return jsonify({"error": "The output directory for this calculation is not available."}), 400
    payload = request.get_json(silent=True) or {}
    resid_text = payload.get("resid") if isinstance(payload, dict) else None
    residues = None
    residues1 = None
    if isinstance(resid_text, str) and resid_text.strip():
        try:
            residues = parse_residues(resid_text)
        except SystemExit as exc:
            message = exc.code if isinstance(exc.code, str) else "The residue list could not be read."
            return jsonify({"error": message}), 400
    resid1_text = payload.get("resid1") if isinstance(payload, dict) else None
    if isinstance(resid1_text, str) and resid1_text.strip():
        try:
            residues1 = parse_residues(resid1_text, option="--resid1")
        except SystemExit as exc:
            message = exc.code if isinstance(exc.code, str) else "The site 1 residue list could not be read."
            return jsonify({"error": message}), 400
    elif residues1 is None:
        _remember_sites(output_dir, job)
    if workflow == "refinement":
        _remember_omit_models(output_dir, job)
    with _JOBS_LOCK:
        if job.get("summary_running"):
            return jsonify({"error": "A summary is already being written."}), 400
        job["summary_running"] = True
    try:
        summary = prepare(output_dir, residues, residues1)
    except SystemExit as exc:
        message = exc.code if isinstance(exc.code, str) else "The summary could not be written."
        return jsonify({"error": message}), 400
    except subprocess.CalledProcessError:
        return jsonify({
            "error": "Schrödinger could not write the Maestro project. The server log has the details.",
        }), 400
    finally:
        with _JOBS_LOCK:
            job["summary_running"] = False
    with _JOBS_LOCK:
        files = result.setdefault("files", [])
        role = "Omit summary" if workflow == "refinement" else "Reconstruction summary"
        if not any(item.get("role") == role for item in files):
            files.append({"role": role, "path": str(summary)})
        _save_job(job)
    maestro = summary / "loadMaestro.prjzip"
    if not maestro.is_file():
        maestro = summary / "loadMaestro.cmd"
    return jsonify({
        "summary": str(summary),
        "maestro": str(maestro),
        "role": "Omit summary" if workflow == "refinement" else "Reconstruction summary",
    })


@app.post("/api/jobs/<job_id>/pymol-script")
def job_pymol_script(job_id: str):
    """Write a PyMOL script for this scene.

    When the request asks for the viewer orientation, the script uses the
    camera sent from the 3D viewer. Otherwise it keeps the framing from the
    calculation.
    """
    job = _get_job(job_id)
    if job.get("status") not in {"succeeded", "paused"}:
        return jsonify({"error": "The scene is not ready to save."}), 400
    result = job.get("result") or {}
    script_path = Path(result.get("pymol_script") or "")
    output_dir = Path(result.get("output_dir") or "")
    if not script_path.is_file() or not output_dir.is_dir():
        return jsonify({"error": "The PyMOL script for this calculation is not available."}), 400
    try:
        script_path.resolve().relative_to(output_dir.resolve())
    except ValueError:
        return jsonify({"error": "The PyMOL script for this calculation is not available."}), 400
    payload = request.get_json(silent=True) or {}
    use_orientation = bool(payload.get("use_orientation"))
    try:
        text = viewer_pymol_text(
            script_path.read_text(encoding="utf-8", errors="replace"),
            use_orientation=use_orientation,
            rotation=payload.get("rotation"),
            translation=payload.get("translation"),
            distance=payload.get("distance"),
            fov=payload.get("fov"),
            near=payload.get("near"),
            far=payload.get("far"),
            width=payload.get("width"),
            height=payload.get("height"),
        )
    except ValueError as exc:
        return jsonify({"error": str(exc)}), 400
    stamp = time.strftime("%Y%m%d-%H%M%S")
    millis = int((time.time() % 1) * 1000)
    tag = "orientation" if use_orientation else "framed"
    dest = script_path.with_name(f"{script_path.stem}_{tag}_{stamp}-{millis:03d}.pml")
    while dest.exists():
        millis = (millis + 1) % 1000
        dest = script_path.with_name(f"{script_path.stem}_{tag}_{stamp}-{millis:03d}.pml")
    dest.write_text(text, encoding="utf-8")
    role = "PyMOL script, viewer orientation" if use_orientation else "PyMOL script, calculated framing"
    with _JOBS_LOCK:
        files = result.setdefault("files", [])
        files.append({"role": role, "path": str(dest)})
        _save_job(job)
    return jsonify({"path": str(dest), "name": dest.name, "script": text, "role": role})


@app.get("/api/jobs/<job_id>/figure")
def job_figure(job_id: str):
    job = _get_job(job_id)
    result = job.get("result") or {}
    figure = result.get("figure")
    if not figure or not Path(figure).is_file():
        abort(404)
    return send_file(figure, mimetype="image/png")


@app.get("/api/jobs/<job_id>/viewer/<asset>")
def job_viewer_asset(job_id: str, asset: str):
    """Serve only the model and clipped map that belong to this finished job."""
    job = _get_job(job_id)
    scene = (job.get("result") or {}).get("viewer")
    if not scene or asset not in {"model", "map", "light", "altmap"}:
        abort(404)
    if asset == "map":
        path = _viewer_map_file(job.get("result") or {}, _script_links(job.get("result") or {}))
    elif asset == "altmap":
        additional = scene.get("additional") or {}
        raw = additional.get("map")
        if not raw:
            abort(404)
        path = Path(raw)
    elif asset == "light":
        raw = scene.get("light_model")
        if not raw:
            abort(404)
        path = Path(raw)
    else:
        path = Path(scene[asset])
    if not path.is_file():
        abort(404)
    mimetype = "chemical/x-pdb" if asset in {"model", "light"} else "application/octet-stream"
    return send_file(path, mimetype=mimetype, conditional=True)


@app.errorhandler(404)
def not_found(_exc):
    if request.path.startswith("/api/"):
        return jsonify({"error": "Not found."}), 404
    return render_template("index.html", workflows=WORKFLOWS, software=_software("/Applications/ccp4-9"), ccp4_root="/Applications/ccp4-9"), 404


def _listen_port(argv: list[str] | None = None) -> int:
    """Port from ``--port``, otherwise the ``XFEL_PORT`` environment variable, otherwise 5050."""
    parser = argparse.ArgumentParser(description="Local site for the XFEL electron-density workflows.")
    parser.add_argument(
        "--port",
        type=int,
        default=None,
        help="Port to listen on (default: 5050)",
    )
    args = parser.parse_args(argv)
    if args.port is None:
        raw = os.environ.get("XFEL_PORT", "5050")
        try:
            port = int(raw)
        except ValueError:
            parser.error(f"XFEL_PORT must be an integer, got {raw!r}")
    else:
        port = args.port
    if not 1 <= port <= 65535:
        parser.error(f"port must be from 1 to 65535, got {port}")
    return port


if __name__ == "__main__":
    app.run(host="127.0.0.1", port=_listen_port(), threaded=True, debug=False)
