#!/usr/bin/env python3
"""Build a residue-clipped summary of a reconstruction or omit-map run.

The summary directory receives the light reference PDB, each iteration's
refined model with the newly placed atom, the extended omit-map fragment, and
the reconstructed final PDB. The coordinates and maps in that folder are
symbolic links to the run, not copies. Chain ids keep the case stored in the
PDB file, so chain ``a`` is not chain ``A``. VMD and ChimeraX show the
residues named with ``--resid``, or, when that option is omitted, the
residues selected in the PyMOL scripts. A two-site run draws each site with
its own list: ``--resid`` for site 0 and ``--resid1`` for site 1. When
``--resid1`` is omitted, site 1 is the additional site plus the neighbouring
residues saved from the reconstruction form in ``inputs/sites.json``.
When Schrödinger is installed, the Maestro project stores its own copy of
those residues and of each map, so the archive can be moved on its own. Each
entry is titled reference, omit, final, or the step name. A residue that is
not an amino acid or water is a ligand, and neighbouring amino acids stay
protein. When Schrödinger is not installed, the summary writes
``loadMaestro.cmd`` instead, and that script opens the linked files in this
directory.

A single-site run is read from ``r-iteration-##``. Those files are stored
with ``step##`` at the start of the name, so the viewers list them as step01,
step02, step03, and so on. When that run also wrote a map for an additional
site, the summary keeps the map of the reconstructed site, which is the map
the iteration's PyMOL script loads.

A run that reconstructs two sites is read from ``r-site0-iteration-##`` and
``r-site1-iteration-##``. Summary files are named ``site0_step01``,
``site1_step01``, and so on. The Maestro project puts each site in its own
group, and each group holds that site's PDBs and maps. VMD and ChimeraX have
no entry groups. Their scripts still load every site, site 0 and then site 1,
and the file names keep each site's steps together. Site 0 uses the map the
PyMOL script loads. Site 1 uses the other clip, the additional-site map.

An omit-map run, which has ``*_refined.pdb`` and no ``r-iteration-##``
directories, writes the same summary from three models: the reference, the
initial omit model, and the final refined model. Each is clipped to the site
and its neighbouring residues. The Fo-Fc clip is attached to the final model.
An additional site repeats those three entries in a second Maestro group and
uses that site's clip.

The viewer scripts load the reference, then each added model and its map.
The atom placed in an iteration is bright green. A step that adds no atom is
not highlighted. For one site, the reconstructed final model is loaded last.
For two sites, that final model is loaded after both sites only when the run
wrote an ``r-final`` refinement. A Maestro project has one entry per step,
with that step's PDB and map. The command script builds those same entries
when the project cannot be written.

Example::

    python scripts/prepare_summary.py \\
        runs/reconstruct/9z35_confA_omitOEXsidechains6HOH_refmac20 \\
        --resid A602,A170,A189,A332,A333,A342,A344,C354,A705,A712,A738,A776,A814,A856

    python scripts/prepare_summary.py runs/refinement/6w1v_omitO6_single_confB
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import shutil
import struct
import subprocess
import sys
import tempfile
from dataclasses import dataclass, field
from pathlib import Path


ITERATION_RE = re.compile(r"^r-iteration-(\d+)$")
SITE_ITERATION_RE = re.compile(r"^r-site(\d+)-iteration-(\d+)$")
# The site tag, when a run reconstructs two sites, sits immediately before
# the step tag: ``_site0_step01``. A single-site name has only ``_step01``.
_STEP_TAG_RE = re.compile(r"(?:_site(\d+))?_step(\d+)(?=\.[^.]+$)")
_ADDED_FILE_RE = re.compile(r"_refined_added_.+_step\d+\.pdb$")
_REFINED_ONLY_RE = re.compile(r"_refined(?:_site\d+)?_step\d+\.pdb$")
_MAP_FILE_RE = re.compile(r"_extended_.+_10A(?:_site\d+)?_step\d+\.map$")
_PML_MAP_RE = re.compile(r'load\s+"([^"]+\.map)"')
_MAP_RESIDUE_RE = re.compile(
    r"_([A-Za-z0-9])(\d+)_\d+A(?:_site\d+)?_step\d+\.map$"
)
RESIDUE_RE = re.compile(r"^([A-Za-z0-9])(\d+)$")
# ``select site, xyz and chain A and resi 602`` is how the map app draws a residue.
PML_RESIDUE_RE = re.compile(
    r"^select\s+[A-Za-z0-9_]+\s*,\s*xyz and chain\s+(\S)\s+and resi\s+(\d+)\b"
)

@dataclass(frozen=True)
class Residue:
    chain: str
    resseq: int

    def __str__(self) -> str:
        return f"{self.chain}{self.resseq}"


@dataclass(frozen=True)
class AtomRecord:
    chain: str
    resseq: int
    resname: str
    name: str
    serial: int | None

    def describe(self) -> str:
        serial = "?" if self.serial is None else str(self.serial)
        return f"{self.chain}{self.resseq} {self.resname} {self.name} serial {serial}"


@dataclass
class FilteredPdb:
    path: Path
    natoms: int
    # Kept atom with the highest PDB serial. The reconstruction gives that
    # serial to the atom it places, then inserts the record beside its residue,
    # so the placed atom is not always the last line of the file.
    highlight: AtomRecord | None
    highlight_index: int | None
    newest_source: AtomRecord | None
    newest_source_kept: bool
    # Clipped coordinates for the Maestro project. ``path`` is the summary
    # link the viewer scripts open, which still points at the full source file.
    structure_path: Path | None = None


@dataclass
class MapCopy:
    path: Path
    stdev: float
    level: float
    # Contour in units of ``stdev``: one below the highest density in the map.
    sigma: float


@dataclass
class IterationSummary:
    step: int
    added: FilteredPdb | None = None
    map_file: MapCopy | None = None
    # None is a single-site run. Two-site runs number the site 0, then 1.
    site: int | None = None
    # False for a residual model, the step that inserted no atom.
    placed: bool = True
    # Residues drawn for this step. Empty means the caller's shared list.
    residues: list[Residue] = field(default_factory=list)
    # An omit-map summary names each entry. Reconstruction leaves this empty.
    title: str | None = None
    # Silver ball-and-stick, used for the reference model.
    silver: bool = False


@dataclass(frozen=True)
class IterationSlot:
    """One iteration's files, before they are linked into the summary."""

    site: int | None
    step: int
    added: Path | None = None
    refined: Path | None = None
    map_file: Path | None = None


def parse_residues(text: str, *, option: str = "--resid") -> list[Residue]:
    """Parse ``A602,a189,C354`` into chain/residue pairs, preserving order.

    The chain character is kept as written. PDB chain ids are case-sensitive,
    so ``a189`` and ``A189`` are different residues.
    """
    residues: list[Residue] = []
    seen: set[tuple[str, int]] = set()
    for part in text.split(","):
        token = part.strip()
        if not token:
            continue
        match = RESIDUE_RE.fullmatch(token)
        if match is None:
            raise SystemExit(
                f"Invalid residue {token!r} in {option}. Use a chain id plus a "
                "residue number, for example A602 or a189."
            )
        residue = Residue(match.group(1), int(match.group(2)))
        key = (residue.chain, residue.resseq)
        if key in seen:
            continue
        seen.add(key)
        residues.append(residue)
    if not residues:
        raise SystemExit(f"No residues were given to {option}.")
    return residues


def _iteration_folders(run_dir: Path) -> list[tuple[int | None, int, Path]]:
    """Return ``(site, step, folder)`` in reconstruction order.

    A single-site run uses ``r-iteration-##`` and site is None. A run that
    reconstructs two sites uses ``r-site0-iteration-##``, then
    ``r-site1-iteration-##``.
    """
    found: list[tuple[int | None, int, Path]] = []
    for folder in run_dir.iterdir():
        if not folder.is_dir():
            continue
        plain = ITERATION_RE.fullmatch(folder.name)
        if plain is not None:
            found.append((None, int(plain.group(1)), folder))
            continue
        numbered = SITE_ITERATION_RE.fullmatch(folder.name)
        if numbered is not None:
            found.append((int(numbered.group(1)), int(numbered.group(2)), folder))
    found.sort(
        key=lambda item: (
            item[0] is not None,
            item[0] if item[0] is not None else -1,
            item[1],
            item[2].name,
        )
    )
    return found


def _is_iteration_dir(name: str) -> bool:
    return (
        ITERATION_RE.fullmatch(name) is not None
        or SITE_ITERATION_RE.fullmatch(name) is not None
    )


def run_directory(path: Path) -> Path:
    """The reconstruction directory, even when ``path`` is one iteration folder.

    The web result records the last iteration directory. The residue record
    and ``inputs/`` live in the parent of that folder.
    """
    path = path.expanduser().resolve()
    if _is_iteration_dir(path.name) and not (path / "inputs").is_dir():
        return path.parent
    return path


def residues_from_pymol(run_dir: Path, *, site: int | None = None) -> list[Residue]:
    """Residues drawn by the PyMOL scripts for one site.

    ``site`` None reads ``r-iteration-##``. A numbered site reads only
    ``r-siteN-iteration-##``. Selections are read in iteration order. A
    residue is kept the first time it appears. The chain id is not changed:
    the scripts already use the chain stored in the model.
    """
    option = "--resid" if site in (None, 0) else "--resid1"
    scripts: list[Path] = []
    for folder_site, _step, folder in _iteration_folders(run_dir):
        if folder_site != site:
            continue
        scripts.extend(sorted(path for path in folder.glob("*.pml") if path.is_file()))
    if not scripts:
        where = "r-iteration-##" if site is None else f"r-site{site}-iteration-##"
        raise SystemExit(
            f"No PyMOL scripts in the {where} directories of {run_dir}. "
            f"Pass {option} to name the residues to keep."
        )
    residues: list[Residue] = []
    seen: set[tuple[str, int]] = set()
    for script in scripts:
        text = script.read_text(encoding="utf-8", errors="replace")
        for raw in text.splitlines():
            found = PML_RESIDUE_RE.match(raw.strip())
            if found is None:
                continue
            residue = Residue(found.group(1), int(found.group(2)))
            key = (residue.chain, residue.resseq)
            if key in seen:
                continue
            seen.add(key)
            residues.append(residue)
    if not residues:
        names = ", ".join(script.name for script in scripts[:3])
        raise SystemExit(
            "The PyMOL scripts do not select any residues "
            f"({names}). Pass {option} to name the residues to keep."
        )
    return residues


def _atom_record(line: str) -> AtomRecord | None:
    if not line.startswith(("ATOM", "HETATM")) or len(line) < 27:
        return None
    try:
        resseq = int(line[22:26])
    except ValueError:
        return None
    serial: int | None
    try:
        serial = int(line[6:11])
    except ValueError:
        serial = None
    return AtomRecord(
        chain=line[21],
        resseq=resseq,
        resname=line[17:20].strip() or "UNK",
        name=line[12:16].strip() or "?",
        serial=serial,
    )


def _remark_block(residues: list[Residue], source_name: str) -> list[str]:
    lines = [
        "REMARK   4",
        "REMARK   4 FILTERED BY prepare_summary.py",
        f"REMARK   4 SOURCE: {source_name}"[:80],
    ]
    kept = ",".join(str(residue) for residue in residues)
    prefix = "REMARK   4 KEPT: "
    while kept:
        room = 80 - len(prefix)
        chunk, kept = kept[:room], kept[room:]
        lines.append(prefix + chunk)
        prefix = "REMARK   4 "
    return lines


def _is_newer(candidate: AtomRecord, current: AtomRecord) -> bool:
    """Higher PDB serial is the atom most recently inserted."""
    candidate_serial = -1 if candidate.serial is None else candidate.serial
    current_serial = -1 if current.serial is None else current.serial
    return candidate_serial >= current_serial


def filter_pdb(
    source: Path,
    dest: Path,
    residues: list[Residue],
    *,
    keep_newest: bool = False,
) -> FilteredPdb:
    """Write ``dest`` with ATOM/HETATM records for ``residues``.

    Records stay in source order. The highlight is the kept atom with the
    highest PDB serial. For a refined_added model, ``keep_newest`` also
    retains that atom when its residue is not in ``residues``: it is the
    atom this iteration inserted, and it is the one drawn in bright green.
    """
    wanted = {(residue.chain, residue.resseq) for residue in residues}
    raw_lines = source.read_text(encoding="utf-8", errors="replace").splitlines()
    newest_source: AtomRecord | None = None
    newest_index: int | None = None
    for index, line in enumerate(raw_lines):
        record = _atom_record(line)
        if record is None:
            continue
        if newest_source is None or _is_newer(record, newest_source):
            newest_source = record
            newest_index = index

    header: list[str] = []
    body: list[str] = []
    highlight: AtomRecord | None = None
    highlight_index: int | None = None
    kept_index = 0
    keep_aniso = False
    for index, line in enumerate(raw_lines):
        if line.startswith(("CRYST1", "ORIGX", "SCALE", "MTRIX")):
            header.append(line)
            keep_aniso = False
            continue
        record = _atom_record(line)
        if record is not None:
            forced = keep_newest and index == newest_index
            keep_aniso = forced or (record.chain, record.resseq) in wanted
            if keep_aniso:
                if highlight is None or _is_newer(record, highlight):
                    highlight = record
                    highlight_index = kept_index
                kept_index += 1
                body.append(line)
            continue
        if keep_aniso and line.startswith("ANISOU"):
            body.append(line)
        keep_aniso = False

    newest_outside = (
        keep_newest
        and newest_source is not None
        and (newest_source.chain, newest_source.resseq) not in wanted
    )
    dest.parent.mkdir(parents=True, exist_ok=True)
    previous_chain: str | None = None
    with dest.open("w", encoding="utf-8", newline="\n") as handle:
        for line in _remark_block(residues, source.name):
            handle.write(line + "\n")
        if newest_outside and newest_source is not None:
            handle.write(f"REMARK   4 ALSO: {newest_source.describe()}"[:80] + "\n")
        for line in header:
            handle.write(line + "\n")
        for line in body:
            record = _atom_record(line)
            if record is not None:
                if previous_chain is not None and record.chain != previous_chain:
                    handle.write("TER\n")
                previous_chain = record.chain
            handle.write(line + "\n")
        if previous_chain is not None:
            handle.write("TER\n")
        handle.write("END\n")

    newest_source_kept = newest_source is not None and (
        (newest_source.chain, newest_source.resseq) in wanted or newest_outside
    )
    return FilteredPdb(
        path=dest,
        natoms=kept_index,
        highlight=highlight,
        highlight_index=highlight_index,
        newest_source=newest_source,
        newest_source_kept=newest_source_kept,
    )


def _ccp4_voxels(raw: bytes):
    """Return the float32 voxel array of a CCP4 map."""
    import numpy as np

    for endian in ("<", ">"):
        nx, ny, nz, mode = struct.unpack_from(endian + "4i", raw, 0)
        if mode != 2 or min(nx, ny, nz) <= 0 or max(nx, ny, nz) > 20000:
            continue
        nsymbt = struct.unpack_from(endian + "i", raw, 23 * 4)[0]
        if nsymbt < 0:
            continue
        count = nx * ny * nz
        offset = 1024 + nsymbt
        if offset + count * 4 > len(raw):
            continue
        return np.frombuffer(raw, dtype=endian + "f4", count=count, offset=offset)
    raise ValueError("Not a mode-2 CCP4 map, or the grid does not fit the file")


def choose_contour(stdev: float, peak: float) -> tuple[float, float]:
    """Return the contour in sigma and in map units.

    The contour is one standard deviation below the highest density.
    ``peak`` is the maximum voxel value, so the level is ``(peak / stdev) - 1``
    in sigma units.
    """
    if stdev <= 0:
        return 0.0, peak
    used = peak / stdev - 1.0
    return used, used * stdev


def chimerax_map_origin(path: Path) -> tuple[float, float, float] | None:
    """Return a map origin that ChimeraX would otherwise discard.

    A cut-out CCP4 map keeps the original grid index in ``ncstart``,
    ``nrstart``, and ``nsstart``, while ``mx``, ``my``, and ``mz`` describe
    only the cut-out. ChimeraX treats a start index larger than ten times
    that grid as uninitialized and places the map at the coordinate origin,
    away from the model. The returned point is the position of grid index
    0, 0, 0 in angstroms. ``None`` means ChimeraX already keeps the origin.
    """
    raw = path.read_bytes()[:1024]
    for endian in ("<", ">"):
        nc, nr, ns, mode = struct.unpack_from(endian + "4i", raw, 0)
        if mode != 2 or min(nc, nr, ns) <= 0 or max(nc, nr, ns) > 20000:
            continue
        ncstart, nrstart, nsstart = struct.unpack_from(endian + "3i", raw, 16)
        mx, my, mz = struct.unpack_from(endian + "3i", raw, 28)
        xlen, ylen, zlen, alpha, beta, gamma = struct.unpack_from(
            endian + "6f", raw, 40
        )
        mapc, mapr, maps = struct.unpack_from(endian + "3i", raw, 64)
        break
    else:
        return None
    if mx <= 0 or my <= 0 or mz <= 0 or min(xlen, ylen, zlen) <= 0:
        return None
    step = (xlen / mx, ylen / my, zlen / mz)
    if {mapc, mapr, maps} == {1, 2, 3}:
        crs_to_ijk = (mapc - 1, mapr - 1, maps - 1)
        ijk_to_crs = [0, 0, 0]
        for axis, crs in enumerate(crs_to_ijk):
            ijk_to_crs[crs] = axis
    else:
        ijk_to_crs = (0, 1, 2)
    crs_size = (nc, nr, ns)
    crs_start = (ncstart, nrstart, nsstart)
    ijk_start = [crs_start[axis] for axis in ijk_to_crs]
    data_size = [crs_size[axis] for axis in ijk_to_crs]
    limit = 10 * max(mx, my, mz, max(data_size))
    if all(abs(start) <= limit for start in ijk_start):
        return None
    origin = _skew_origin(ijk_start, step, (alpha, beta, gamma))
    if not all(
        math.isfinite(value) and (spacing <= 0 or value + spacing != value)
        for value, spacing in zip(origin, step)
    ):
        return None
    return origin


def _skew_origin(
    ijk: list[int],
    step: tuple[float, float, float],
    angles: tuple[float, float, float],
) -> tuple[float, float, float]:
    """Map a grid index to Cartesian angstroms, matching ChimeraX."""
    if tuple(angles) == (90.0, 90.0, 90.0):
        cosine_gamma = cosine_beta = cosine_1 = 0.0
        sine_gamma = cosine_2 = 1.0
    else:
        alpha, beta, gamma = (math.radians(angle) for angle in angles)
        cosine_gamma = math.cos(gamma)
        sine_gamma = math.sin(gamma)
        cosine_beta = math.cos(beta)
        cosine_alpha = math.cos(alpha)
        cosine_1 = (cosine_alpha - cosine_beta * cosine_gamma) / sine_gamma
        cosine_2 = math.sqrt(max(0.0, 1 - cosine_beta ** 2 - cosine_1 ** 2))
    scaled = [spacing * index for spacing, index in zip(step, ijk)]
    return (
        scaled[0] + cosine_gamma * scaled[1] + cosine_beta * scaled[2],
        sine_gamma * scaled[1] + cosine_1 * scaled[2],
        cosine_2 * scaled[2],
    )


def map_contour(raw: bytes) -> tuple[float, float, float]:
    """Return standard deviation, contour in sigma, and absolute level."""
    voxels = _ccp4_voxels(raw)
    stdev = float(voxels.std())
    peak = float(voxels.max())
    used, level = choose_contour(stdev, peak)
    return stdev, used, level


def _link_file(source: Path, dest: Path) -> None:
    """Replace ``dest`` with a relative symbolic link to ``source``.

    An existing regular file at ``dest`` is removed. The link target is not.
    """
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.is_symlink() or dest.exists():
        dest.unlink()
    dest.symlink_to(Path(os.path.relpath(source, dest.parent)))


def copy_map(source: Path, dest: Path) -> MapCopy:
    """Record contour statistics and link ``dest`` at ``source``."""
    raw = source.read_bytes()
    stdev, used, level = map_contour(raw)
    _link_file(source, dest)
    return MapCopy(path=dest, stdev=stdev, level=level, sigma=used)


def _place_pdb(
    source: Path,
    dest: Path,
    clipped_dir: Path,
    residues: list[Residue],
    *,
    keep_newest: bool = False,
) -> FilteredPdb:
    """Link ``dest`` at the full PDB and keep a clipped copy for Maestro."""
    filtered = filter_pdb(
        source, clipped_dir / dest.name, residues, keep_newest=keep_newest
    )
    _link_file(source, dest)
    filtered.structure_path = filtered.path
    filtered.path = dest
    return filtered


def summary_filename(source_name: str, site: int | None = None) -> str:
    """Move a trailing ``_step##`` to the front of a summary file name.

    ``model_refined_added_MN2_step01.pdb`` becomes
    ``step01_model_refined_added_MN2.pdb``. Names without that suffix, such
    as the light reference, are unchanged. The step number stays zero-padded
    so step01 sorts before step10. A two-site file is prefixed with the site
    as well, so site 0 sorts before site 1: ``site0_step01_...``.
    """
    match = re.search(r"_step(\d+)(?=\.[^.]+$)", source_name)
    if match is None:
        return source_name
    label = match.group(1).zfill(2)
    remainder = source_name[: match.start()] + source_name[match.end() :]
    if site is None:
        return f"step{label}_{remainder}"
    remainder = re.sub(rf"_site{site}(?=\.[^.]+$)", "", remainder)
    return f"site{site}_step{label}_{remainder}"


def _step_tag(name: str) -> tuple[int | None, int] | None:
    """Site number and step number encoded at the end of an output name."""
    match = _STEP_TAG_RE.search(name)
    if match is None:
        return None
    site = int(match.group(1)) if match.group(1) else None
    return site, int(match.group(2))


def _output_role(name: str) -> str | None:
    """Whether ``name`` is an added PDB, a refined PDB, or a site map."""
    if _ADDED_FILE_RE.search(name):
        return "added"
    if _REFINED_ONLY_RE.search(name):
        return "refined"
    if _MAP_FILE_RE.search(name):
        return "map"
    return None


def _loaded_map_names(folder: Path) -> set[str]:
    """Map file names that the iteration's PyMOL scripts load."""
    found: set[str] = set()
    for script in sorted(folder.glob("*.pml")):
        if not script.is_file():
            continue
        text = script.read_text(encoding="utf-8", errors="replace")
        for match in _PML_MAP_RE.finditer(text):
            found.add(Path(match.group(1)).name)
    return found


def _choose_map(folder: Path, maps: list[Path], site: int | None) -> Path:
    """Pick the clip that this iteration searched.

    One map is that clip. When the additional site was also exported, the
    folder holds two clips that share the step tag. The PyMOL script loads
    the reconstructed site's clip. Site 1 is searched on the other clip.
    """
    if len(maps) == 1:
        return maps[0]
    loaded = _loaded_map_names(folder)
    if site == 1:
        chosen = [path for path in maps if path.name not in loaded]
        which = "additional-site map, the clip the PyMOL script does not load"
    else:
        chosen = [path for path in maps if path.name in loaded]
        which = "map loaded by the PyMOL script"
    if len(chosen) == 1:
        return chosen[0]
    listed = "\n  ".join(path.name for path in maps)
    raise SystemExit(
        f"{folder.name} has {len(maps)} maps and the {which} "
        f"could not be chosen:\n  {listed}"
    )


def _residue_from_map_name(name: str) -> Residue | None:
    """Chain and residue encoded in a Coot fragment name.

    The chain character is the one written into the file name. ``a189`` is
    not rewritten as ``A189``.
    """
    match = _MAP_RESIDUE_RE.search(name)
    if match is None:
        return None
    return Residue(match.group(1), int(match.group(2)))


def residues_from_site_record(record: dict) -> list[Residue]:
    """One site, then its neighbouring residues, with chain case kept."""
    residues: list[Residue] = []
    seen: set[tuple[str, int]] = set()

    def add(chain, resi) -> None:
        if not isinstance(chain, str) or len(chain) != 1:
            return
        try:
            number = int(resi)
        except (TypeError, ValueError):
            return
        key = (chain, number)
        if key in seen:
            return
        seen.add(key)
        residues.append(Residue(chain, number))

    add(record.get("chain"), record.get("resi"))
    for item in record.get("extra_residues") or []:
        if isinstance(item, dict):
            add(item.get("chain"), item.get("resi"))
    return residues


def _read_json_object(path: Path) -> dict | None:
    if not path.is_file():
        return None
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError):
        return None
    return data if isinstance(data, dict) else None


def _recorded_site(run_dir: Path, index: int) -> dict | None:
    """One site from ``inputs/sites.json``.

    A run saved before that file existed may still have site 1 in
    ``inputs/additional_site.json``.
    """
    data = _read_json_object(run_dir / "inputs" / "sites.json")
    if data:
        for site in data.get("sites") or []:
            if isinstance(site, dict) and site.get("index") == index:
                return site
    if index == 1:
        legacy = _read_json_object(run_dir / "inputs" / "additional_site.json")
        if legacy and "chain" in legacy:
            return legacy
    return None


def _merge_residues(first: list[Residue], second: list[Residue]) -> list[Residue]:
    """``first``, then any residue in ``second`` that is not already listed."""
    merged: list[Residue] = []
    seen: set[tuple[str, int]] = set()
    for residue in first + second:
        key = (residue.chain, residue.resseq)
        if key in seen:
            continue
        seen.add(key)
        merged.append(residue)
    return merged


def _residues_from_site_maps(slots: list[IterationSlot], site: int) -> list[Residue]:
    """Residues named by the maps searched for one site, in step order."""
    residues: list[Residue] = []
    seen: set[tuple[str, int]] = set()
    for slot in slots:
        if slot.site != site or slot.map_file is None:
            continue
        residue = _residue_from_map_name(slot.map_file.name)
        if residue is None:
            continue
        key = (residue.chain, residue.resseq)
        if key in seen:
            continue
        seen.add(key)
        residues.append(residue)
    return residues


def _print_residues(label: str, residues: list[Residue]) -> None:
    print(f"{label}: " + ",".join(str(residue) for residue in residues))


def _residues_by_site(
    run_dir: Path,
    slots: list[IterationSlot],
    residues: list[Residue] | None,
    residues1: list[Residue] | None,
) -> dict[int | None, list[Residue]]:
    """Residue list for each reconstructed site.

    One site uses ``residues`` (``--resid``), or the PyMOL selection when that
    argument is omitted. Two sites keep those lists apart. Site 0 uses
    ``--resid`` or the PyMOL selection in ``r-site0-iteration-##``. Site 1
    uses ``--resid1``. When ``--resid1`` is omitted, site 1 is the additional
    site and the neighbouring residues in ``inputs/sites.json``, then any
    residue named in the site 1 map that is not already listed.
    The PyMOL scripts select site 0, so they are not the source for site 1.
    """
    present = sorted(
        {slot.site for slot in slots if slot.site is not None},
        key=lambda site: site,
    )
    if not present:
        if residues1 is not None:
            raise SystemExit(
                "--resid1 names residues for site 1. This run reconstructed one site."
            )
        chosen = residues if residues is not None else residues_from_pymol(run_dir)
        _print_residues("residues", chosen)
        return {None: chosen}

    chosen_sites: dict[int | None, list[Residue]] = {}
    if 0 in present:
        if residues is not None:
            chosen_sites[0] = residues
        else:
            chosen_sites[0] = residues_from_pymol(run_dir, site=0)
        _print_residues("residues site 0", chosen_sites[0])
    elif residues is not None:
        print(
            "note: --resid was given, but this run has no site 0 iterations.",
            file=sys.stderr,
        )
    if 1 in present:
        if residues1 is not None:
            chosen_sites[1] = residues1
        else:
            recorded = residues_from_site_record(_recorded_site(run_dir, 1) or {})
            chosen_sites[1] = _merge_residues(recorded, _residues_from_site_maps(slots, 1))
            if not chosen_sites[1]:
                raise SystemExit(
                    "Site 1 residues were not found in the map file names "
                    "or in inputs/sites.json. "
                    "Pass --resid1, for example a189,a170."
                )
        _print_residues("residues site 1", chosen_sites[1])
    elif residues1 is not None:
        print(
            "note: --resid1 was given, but this run has no site 1 iterations.",
            file=sys.stderr,
        )
    return chosen_sites


def _union_residues(by_site: dict[int | None, list[Residue]]) -> list[Residue]:
    """Site lists in order, without repeating a chain and residue number."""
    merged: list[Residue] = []
    seen: set[tuple[str, int]] = set()
    for site in sorted(by_site, key=lambda item: (item is not None, item or -1)):
        for residue in by_site[site]:
            key = (residue.chain, residue.resseq)
            if key in seen:
                continue
            seen.add(key)
            merged.append(residue)
    return merged


def _residues_for(by_site: dict[int | None, list[Residue]], site: int | None) -> list[Residue]:
    if site in by_site:
        return by_site[site]
    if None in by_site:
        return by_site[None]
    raise SystemExit(f"No residue list for site {site}.")


def collect_iterations(run_dir: Path) -> list[IterationSlot]:
    """Added PDBs and searched maps, in reconstruction order.

    A single-site directory contributes its added PDB and its one map. When
    an additional-site map is present as well, that map is left out. A
    two-site directory is kept with its own site number, so site 0 step 01
    and site 1 step 01 stay separate.
    """
    pending: dict[tuple[int | None, int], dict[str, Path | list[Path] | None]] = {}
    order: list[tuple[int | None, int]] = []

    def slot_for(site: int | None, step: int) -> dict[str, Path | list[Path] | None]:
        key = (site, step)
        if key not in pending:
            pending[key] = {"added": None, "refined": None, "map": None}
            order.append(key)
        return pending[key]

    def take_one(
        site: int | None, step: int, kind: str, path: Path
    ) -> None:
        slot = slot_for(site, step)
        previous = slot.get(kind)
        if previous is not None and previous != path:
            if site is None:
                where = f"Step {step:02d}"
            else:
                where = f"Site {site} step {step:02d}"
            raise SystemExit(
                f"{where} has two {kind} files:\n  {previous}\n  {path}"
            )
        slot[kind] = path

    for folder_site, folder_step, folder in _iteration_folders(run_dir):
        maps: list[Path] = []
        for path in sorted(folder.iterdir()):
            if not path.is_file():
                continue
            role = _output_role(path.name)
            tagged = _step_tag(path.name)
            if role is None or tagged is None:
                continue
            file_site, file_step = tagged
            if file_step != folder_step or file_site != folder_site:
                tagged_as = (
                    f"step {file_step:02d}"
                    if file_site is None
                    else f"site {file_site} step {file_step:02d}"
                )
                print(
                    f"warning: {path.name} is in {folder.name} "
                    f"but its tag is {tagged_as}",
                    file=sys.stderr,
                )
            if role == "map":
                maps.append(path)
                continue
            take_one(folder_site, folder_step, role, path)
        if maps:
            chosen = _choose_map(folder, maps, folder_site)
            take_one(folder_site, folder_step, "map", chosen)

    slots: list[IterationSlot] = []
    for site, step in order:
        raw = pending[(site, step)]
        added = raw.get("added")
        refined = raw.get("refined")
        chosen_map = raw.get("map")
        slots.append(
            IterationSlot(
                site=site,
                step=step,
                added=added if isinstance(added, Path) else None,
                refined=refined if isinstance(refined, Path) else None,
                map_file=chosen_map if isinstance(chosen_map, Path) else None,
            )
        )
    return slots


def collect_finals(run_dir: Path) -> list[Path]:
    """Reconstructed models written beside the iteration folders."""
    return sorted(
        path
        for path in run_dir.glob("*_reconstructed_final.pdb")
        if path.is_file()
    )


def _omit_scene(steps: list[IterationSummary]) -> bool:
    """True when the entries come from an omit-map run rather than reconstruction."""
    return any(step.title for step in steps)


def _entry_comment(step: IterationSummary) -> str | None:
    """Comment for an omit-map entry. Reconstruction steps keep their own wording."""
    if not step.title:
        return None
    place = f"site {step.site} " if step.site is not None else ""
    names = {
        "reference": "reference",
        "omit": "initial omit model",
        "final": "final refined model",
    }
    return f"# {place}{names.get(step.title, step.title)}"


def _entry_title(step: IterationSummary) -> str:
    if step.title:
        return step.title
    return f"step{step.step:02d}"


def _step_map_caption(step: IterationSummary) -> str:
    item = step.map_file
    if item is None:
        return ""
    if step.title:
        where = "Fo-Fc map" if step.site is None else f"site {step.site} Fo-Fc map"
        maximum = item.sigma + 1.0
        return (
            f"# {where}: {item.sigma:.4g} sigma "
            f"(1 below the maximum {maximum:.4g}), "
            f"sd={item.stdev:.6g}, level={item.level:.6g}"
        )
    return _map_caption(step.step, item, step.site)


def _step_phrase(step: int, site: int | None = None) -> str:
    """Label used in viewer comments. A single site stays ``step 01``."""
    if site is None:
        return f"step {step:02d}"
    return f"site {site} step {step:02d}"


def _map_caption(step: int, item: MapCopy, site: int | None = None) -> str:
    """One-line description of the contour used for a summary map."""
    maximum = item.sigma + 1.0
    return (
        f"# {_step_phrase(step, site)} map: {item.sigma:.4g} sigma "
        f"(1 below the maximum {maximum:.4g}), "
        f"sd={item.stdev:.6g}, level={item.level:.6g}"
    )


def _data_name(path: Path) -> str:
    """File name inside the summary directory."""
    return path.name


def _displayed_residues(
    residues: list[Residue], extra: AtomRecord | None = None
) -> list[Residue]:
    """Residues to draw, including a placed atom that falls outside the list."""
    shown = list(residues)
    if extra is None:
        return shown
    if (extra.chain, extra.resseq) not in {
        (residue.chain, residue.resseq) for residue in residues
    }:
        shown.append(Residue(extra.chain, extra.resseq))
    return shown


def _vmd_selection(residues: list[Residue]) -> str:
    if not residues:
        return "none"
    return " or ".join(
        f"(chain {residue.chain} and resid {residue.resseq})" for residue in residues
    )


def _cx_residue_spec(model_id: int, residues: list[Residue]) -> str:
    grouped: dict[str, list[int]] = {}
    order: list[str] = []
    for residue in residues:
        if residue.chain not in grouped:
            grouped[residue.chain] = []
            order.append(residue.chain)
        if residue.resseq not in grouped[residue.chain]:
            grouped[residue.chain].append(residue.resseq)
    if not order:
        return f"#{model_id}"
    return "|".join(
        f"#{model_id}/{chain}:{','.join(str(number) for number in grouped[chain])}"
        for chain in order
    )


def _tcl_quote(name: str) -> str:
    if "{" in name or "}" in name:
        raise SystemExit(f"VMD cannot quote this path safely: {name}")
    return "{" + name + "}"


def _cx_quote(name: str) -> str:
    return '"' + name.replace("\\", "\\\\").replace('"', '\\"') + '"'


def write_vmd(
    path: Path,
    references: list[FilteredPdb],
    steps: list[IterationSummary],
    finals: list[FilteredPdb],
    residues: list[Residue],
    include_final: bool = True,
) -> None:
    omit = _omit_scene(steps)
    lines = [
        "# loadVMD.cmd",
        "# Generated by prepare_summary.py",
        "#",
        "# From this directory:",
        "#   vmd -e loadVMD.cmd",
        "#",
        "# PDB and map paths are relative to this directory. vmd -e does not",
        "# record the script location, so start VMD from this directory. Sourcing",
        "# the script by its full path does change to that directory.",
        "# Those names are symbolic links to the model and map files.",
        "# Only the residues named below are drawn.",
        "#",
        *(
            [
                "# The reference model is ball-and-stick in silver, material Ghost.",
                "# The initial omit model and the final refined model are",
                "# ball-and-stick colored by atom name, with no bright-green atom.",
                "# The Fo-Fc clip is loaded with the final model. It is a white",
                "# wireframe at one sigma below the highest density in that map.",
                "# No boundary box.",
                "# Only the reference is drawn. The other molecules are loaded",
                "# with Drawn off.",
            ]
            if omit
            else [
                "# The light reference is ball-and-stick in silver, material Ghost.",
                "# Each refined_added model is ball-and-stick colored by atom name.",
                "# The atom placed in that iteration, the one with the highest PDB",
                "# serial, is bright green.",
                "# The reconstructed final model is loaded last, colored by atom name,",
                "# with no bright-green atom.",
                "# Each map is a white wireframe at one sigma below the highest",
                "# density in that map.",
                "# No boundary box.",
                "# Only the light reference is drawn. The other molecules are loaded",
                "# with Drawn off.",
            ]
        ),
        "# Edit BALL_SCALE and BOND_RADIUS to change the ball-and-stick size.",
        "",
        "set BALL_SCALE 0.45",
        "set BOND_RADIUS 0.15",
        "set SILVER [colorinfo index silver]",
        "set WHITE [colorinfo index white]",
        "set BRIGHT [colorinfo index green2]",
        "color change rgb $BRIGHT 0.0 1.0 0.0",
        "color Display Background black",
        "display projection Orthographic",
        "display depthcue off",
        "axes location Off",
        "",
        "proc clear_reps {molid} {",
        "    set nreps [molinfo $molid get numreps]",
        "    for {set i 0} {$i < $nreps} {incr i} {",
        "        mol delrep 0 $molid",
        "    }",
        "}",
        "",
        "proc show_ballstick {molid selection colorid material} {",
        "    global BALL_SCALE BOND_RADIUS",
        "    mol representation CPK $BALL_SCALE $BOND_RADIUS 16 16",
        "    mol color ColorID $colorid",
        "    mol selection $selection",
        "    mol material $material",
        "    mol addrep $molid",
        "}",
        "",
        "proc load_reference {filepath selection} {",
        "    global SILVER",
        "    set molid [mol new $filepath type pdb waitfor all]",
        "    clear_reps $molid",
        "    show_ballstick $molid $selection $SILVER Ghost",
        "    mol rename $molid [file tail $filepath]",
        "    return $molid",
        "}",
        "",
        "proc load_added {filepath selection serial} {",
        "    global BRIGHT",
        "    set molid [mol new $filepath type pdb waitfor all]",
        "    clear_reps $molid",
        "    set natoms [molinfo $molid get numatoms]",
        "    if {$natoms <= 0} {",
        "        mol rename $molid [file tail $filepath]",
        "        molinfo $molid set drawn 0",
        "        return $molid",
        "    }",
        "    if {$serial < 0} {",
        "        set placed \"index [expr {$natoms - 1}]\"",
        "    } else {",
        "        set placed \"serial $serial\"",
        "    }",
        "    mol representation CPK $::BALL_SCALE $::BOND_RADIUS 16 16",
        "    mol color Name",
        "    mol selection \"($selection) and not ($placed)\"",
        "    mol material Opaque",
        "    mol addrep $molid",
        "    show_ballstick $molid \"($selection) and ($placed)\" $BRIGHT Opaque",
        "    mol rename $molid [file tail $filepath]",
        "    molinfo $molid set drawn 0",
        "    return $molid",
        "}",
        "",
        "proc load_colored {filepath selection} {",
        "    set molid [mol new $filepath type pdb waitfor all]",
        "    clear_reps $molid",
        "    mol representation CPK $::BALL_SCALE $::BOND_RADIUS 16 16",
        "    mol color Name",
        "    mol selection $selection",
        "    mol material Opaque",
        "    mol addrep $molid",
        "    mol rename $molid [file tail $filepath]",
        "    molinfo $molid set drawn 0",
        "    return $molid",
        "}",
        "",
        "# Isosurface arguments: isovalue volid show draw step size",
        "# show 0 draws the surface without the boundary box.",
        "# draw 1 is wireframe.",
        "proc load_map {filepath level} {",
        "    global WHITE",
        "    set molid [mol new $filepath type ccp4 waitfor all]",
        "    clear_reps $molid",
        "    mol representation Isosurface $level 0 0 1 1 2",
        "    mol color ColorID $WHITE",
        "    mol selection all",
        "    mol material Opaque",
        "    mol addrep $molid",
        "    mol rename $molid [file tail $filepath]",
        "    molinfo $molid set drawn 0",
        "    return $molid",
        "}",
        "",
        "set _script_path [info script]",
        "if {[file pathtype $_script_path] eq \"absolute\"} {",
        "    cd [file dirname $_script_path]",
        "}",
        "",
    ]

    def load_structure(
        pdb: FilteredPdb,
        comment: str,
        *,
        highlight: bool,
        shown_residues: list[Residue],
    ) -> None:
        shown = _displayed_residues(
            shown_residues, pdb.highlight if highlight else None
        )
        selection = _tcl_quote(_vmd_selection(shown))
        if not highlight:
            lines.append(f"# {comment}")
            lines.append(
                f"load_colored {_tcl_quote(_data_name(pdb.path))} {selection}"
            )
            return
        placed = pdb.highlight
        note = placed.describe() if placed else "none"
        serial = -1 if placed is None or placed.serial is None else placed.serial
        lines.append(f"# {comment}: {note}")
        lines.append(
            f"load_added {_tcl_quote(_data_name(pdb.path))} {selection} {serial}"
        )

    if any(step.site is not None for step in steps):
        if omit:
            lines.extend([
                "# More than one site was requested. VMD has one molecule",
                "# list, so each file name starts with the site",
                "# (site0_reference). Site 0 is loaded, then site 1. Each",
                "# site is drawn with its own residues. Chain a is not chain A.",
                "",
            ])
        else:
            lines.extend([
                "# More than one site was reconstructed. VMD has one molecule",
                "# list, so each file name starts with the site (site0_step01).",
                "# Site 0 is loaded, then site 1. A step that adds no atom is",
                "# that site's residual model. Each site is drawn with its own",
                "# residues. Chain a is not chain A. The reconstructed final",
                "# model is loaded after both sites only when the run wrote",
                "# r-final, and then it shows both sites' residues.",
                "",
            ])
    base = _tcl_quote(_vmd_selection(residues))
    for reference in references:
        lines.append(
            f"load_reference {_tcl_quote(_data_name(reference.path))} {base}"
        )
    for step in steps:
        phrase = _step_phrase(step.step, step.site)
        shown = step.residues or residues
        named = _entry_comment(step)
        if step.added is not None and named is not None and step.silver:
            selection = _tcl_quote(_vmd_selection(shown))
            lines.append(named)
            lines.append(
                f"load_reference {_tcl_quote(_data_name(step.added.path))} {selection}"
            )
        elif step.added is not None and named is not None:
            load_structure(
                step.added,
                named[2:],
                highlight=False,
                shown_residues=shown,
            )
        elif step.added is not None:
            if step.placed:
                load_structure(
                    step.added,
                    f"{phrase} placed atom",
                    highlight=True,
                    shown_residues=shown,
                )
            else:
                load_structure(
                    step.added,
                    f"{phrase} residual model, no highlight",
                    highlight=False,
                    shown_residues=shown,
                )
        if step.map_file is not None:
            lines.append(_step_map_caption(step))
            lines.append(
                f"load_map {_tcl_quote(_data_name(step.map_file.path))} "
                f"{step.map_file.level:.8f}"
            )
    if include_final:
        for final in finals:
            load_structure(
                final,
                "reconstructed final, colored by atom name, no highlight",
                highlight=False,
                shown_residues=residues,
            )
    lines.extend([
        "",
        "display resetview",
        "display update",
        "",
    ])
    path.write_text("\n".join(lines), encoding="utf-8")


def _cx_model_lines(
    model_id: int,
    *,
    color: str,
    shown: str,
    last: AtomRecord | None = None,
) -> list[str]:
    spec = f"#{model_id}"
    lines = [
        f"style {spec} ball",
        f"size {spec} ballScale 0.175 stickRadius 0.075",
        f"hide {spec}",
        f"show {shown}",
        f"hide {spec} cartoons",
        f"hide {spec} pseudobonds",
        f"show {shown}",
        f"color {shown} {color}",
    ]
    if last is not None and last.serial is not None:
        lines.append(f"color {spec}@@serial_number={last.serial} lime")
    elif last is not None:
        lines.append(
            f"color {spec}/{last.chain}:{last.resseq}@{last.name} lime"
        )
    return lines


def write_chimerax(
    path: Path,
    references: list[FilteredPdb],
    steps: list[IterationSummary],
    finals: list[FilteredPdb],
    residues: list[Residue],
    include_final: bool = True,
) -> None:
    """Write a ChimeraX command script.

    ChimeraX only auto-detects command scripts that end in ``.cxc``. This
    file keeps the requested name, so it is opened with an explicit format.
    """
    omit = _omit_scene(steps)
    lines = [
        "# loadChimeraX.cmd",
        "# Generated by prepare_summary.py",
        "#",
        "# ChimeraX command script. From this directory:",
        "#   chimerax --cmd 'open loadChimeraX.cmd format \"cmd\"'",
        "#",
        "# Or, in the ChimeraX command line:",
        '#   open loadChimeraX.cmd format cmd',
        "#",
        "# PDB and map paths are relative to this script. ChimeraX runs the",
        "# script from the directory that contains it. Those names are",
        "# symbolic links to the model and map files. Only the residues",
        "# named below are shown.",
        "#",
        *(
            [
                "# The reference model is ball-and-stick in silver.",
                "# The initial omit model and the final refined model are",
                "# ball-and-stick colored by element, with no lime atom.",
                "# The Fo-Fc clip is opened with the final model. It is a",
                "# white mesh at one sigma below the highest density.",
                "# No outline box.",
                "# The background is black so the white mesh stays visible.",
            ]
            if omit
            else [
                "# The light reference is ball-and-stick in silver.",
                "# Each refined_added model is ball-and-stick colored by element",
                "# (ChimeraX has no PDB atom-name scheme; element is the matching one).",
                "# The atom placed in that iteration, the one with the highest PDB",
                "# serial, is lime (#00ff00).",
                "# The reconstructed final model is loaded last, colored by element,",
                "# with no lime atom.",
                "# Each map is a white mesh at one sigma below the highest",
                "# density in that map.",
                "# No outline box.",
                "# The background is black so the white mesh stays visible.",
            ]
        ),
        "",
        "set bgColor black",
        "lighting soft",
        "",
    ]
    if any(step.site is not None for step in steps):
        if omit:
            lines.extend([
                "# More than one site was requested. ChimeraX has one model",
                "# list, so each file name starts with the site",
                "# (site0_reference). Site 0 is opened, then site 1. Each",
                "# site is drawn with its own residues. Chain a is not chain A.",
                "",
            ])
        else:
            lines.extend([
                "# More than one site was reconstructed. ChimeraX has one model",
                "# list, so each file name starts with the site (site0_step01).",
                "# Site 0 is opened, then site 1. A step that adds no atom is",
                "# that site's residual model. Each site is drawn with its own",
                "# residues. Chain a is not chain A. The reconstructed final",
                "# model is opened after both sites only when the run wrote",
                "# r-final, and then it shows both sites' residues.",
                "",
            ])
    model_id = 1
    for reference in references:
        lines.append(f"open {_cx_quote(_data_name(reference.path))}")
        lines.extend(
            _cx_model_lines(
                model_id,
                color="silver",
                shown=_cx_residue_spec(model_id, residues),
            )
        )
        lines.append("")
        model_id += 1
    for step in steps:
        phrase = _step_phrase(step.step, step.site)
        shown = step.residues or residues
        named = _entry_comment(step)
        if step.added is not None:
            placed = None if step.silver or not step.placed else step.added.highlight
            if named is not None:
                lines.append(named)
            elif step.placed:
                note = placed.describe() if placed else "no atoms"
                lines.append(f"# {phrase} placed atom: {note}")
            else:
                lines.append(f"# {phrase} residual model, no highlight")
            lines.append(f"open {_cx_quote(_data_name(step.added.path))}")
            lines.extend(
                _cx_model_lines(
                    model_id,
                    color="silver" if step.silver else "byelement",
                    shown=_cx_residue_spec(
                        model_id, _displayed_residues(shown, placed)
                    ),
                    last=placed,
                )
            )
            lines.append("")
            model_id += 1
        if step.map_file is not None:
            lines.append(_step_map_caption(step))
            lines.append(f"open {_cx_quote(_data_name(step.map_file.path))}")
            origin = chimerax_map_origin(step.map_file.path)
            # meshLighting false keeps the wireframe white. Lit mesh lines
            # shade toward black and disappear on the black background.
            # The origin puts a cut-out map back on the model. ChimeraX
            # drops that grid index when it is large compared with the
            # cut-out size.
            origin_text = ""
            if origin is not None:
                origin_text = " origin " + ",".join(f"{value:.6f}" for value in origin)
            lines.append(
                f"volume #{model_id} style mesh color white step 1 "
                f"level {step.map_file.level:.8f} showOutlineBox false "
                f"meshLighting false{origin_text}"
            )
            lines.append("")
            model_id += 1
    if include_final:
        for final in finals:
            lines.append("# reconstructed final, colored by element, no highlight")
            lines.append(f"open {_cx_quote(_data_name(final.path))}")
            lines.extend(
                _cx_model_lines(
                    model_id,
                    color="byelement",
                    shown=_cx_residue_spec(model_id, residues),
                )
            )
            lines.append("")
            model_id += 1
    lines.append("hide pseudobonds")
    lines.append("view")
    lines.append("")
    path.write_text("\n".join(lines), encoding="utf-8")


# VMD Name coloring, as RGB 0-255. Carbon is cyan, as in VMD.
_NAME_RGB = {
    1: (255, 255, 255),
    6: (0, 255, 255),
    7: (0, 0, 255),
    8: (255, 0, 0),
    15: (255, 128, 0),
    16: (255, 255, 0),
    20: (144, 144, 160),
    25: (178, 102, 255),
}
_SILVER = (192, 192, 192)
_BRIGHT_GREEN = (0, 255, 0)
# Element symbols for the VMD Name colors above. Maestro ASL uses these symbols.
_NAME_ELEMENT = (
    (1, "H"),
    (6, "C"),
    (7, "N"),
    (8, "O"),
    (15, "P"),
    (16, "S"),
    (20, "Ca"),
    (25, "Mn"),
)


def _mae_quote(text: str) -> str:
    return '"' + text.replace("\\", "\\\\").replace('"', '\\"') + '"'


def _maestro_residue_expr(residues: list[Residue]) -> str:
    if not residues:
        return "NOT all"
    return " OR ".join(
        f"(chain.name {residue.chain} AND res.num {residue.resseq})"
        for residue in residues
    )


def _maestro_shown_asl(entry_id: int, residues: list[Residue]) -> str:
    return f"((entry.id {entry_id}) AND ({_maestro_residue_expr(residues)}))"


def _maestro_highlight_asl(entry_id: int, pdb: FilteredPdb) -> str:
    atom = pdb.highlight
    if atom is None:
        return f"(entry.id {entry_id})"
    if atom.serial is not None:
        target = f"atom.i_pdb_PDB_serial {atom.serial}"
    elif pdb.highlight_index is not None:
        target = f"atom.num {pdb.highlight_index + 1}"
    else:
        target = (
            f"chain.name {atom.chain} AND res.num {atom.resseq} "
            f"AND atom.pt {_mae_quote(atom.name.strip())}"
        )
    return f"((entry.id {entry_id}) AND ({target}))"


def _maestro_color_line(red: int, green: int, blue: int, asl: str) -> str:
    return f"coloratomrgb red={red} green={green} blue={blue} {asl}"


def _maestro_style_lines(
    entry_id: int,
    pdb: FilteredPdb,
    residues: list[Residue],
    *,
    silver: bool,
    highlight: bool,
) -> list[str]:
    """Ball-and-stick for one entry while that entry is in the Workspace."""
    shown = _displayed_residues(residues, pdb.highlight if highlight else None)
    visible = _maestro_shown_asl(entry_id, shown)
    lines = [
        f"undisplayatom ((entry.id {entry_id}) AND NOT ({_maestro_residue_expr(shown)}))",
        f"displayatom {visible}",
        f"ribbon style=none (entry.id {entry_id})",
        f"repatom rep=ballnstick {visible}",
        "repbond rep=ballnstick",
    ]
    if silver:
        red, green, blue = _SILVER
        lines.append(_maestro_color_line(red, green, blue, visible))
        return lines
    red, green, blue = (200, 200, 200)
    lines.append(_maestro_color_line(red, green, blue, visible))
    for number, symbol in _NAME_ELEMENT:
        red, green, blue = _NAME_RGB[number]
        lines.append(
            _maestro_color_line(
                red, green, blue, f"({visible} AND (atom.ele {symbol}))"
            )
        )
    if highlight and pdb.highlight is not None:
        red, green, blue = _BRIGHT_GREEN
        lines.append(
            _maestro_color_line(red, green, blue, _maestro_highlight_asl(entry_id, pdb))
        )
    return lines


def _maestro_import_line(filename: str, title: str) -> str:
    # The entry has to be in the Workspace for the style commands to stick.
    # wsreplace drops the previous entry from the Workspace after its styles
    # have been stored on that project row.
    return (
        "entryimport wsreplace=true wsinclude=true "
        f"entry_title={_mae_quote(title)} {_mae_quote(filename)}"
    )


def _maestro_map_lines(entry_id: int, item: MapCopy) -> list[str]:
    """Fo-Fc mesh pair for one difference map, with the volume hidden.

    ``visimport`` names the positive surface from the file stem and, for an
    Fo-Fc map, pairs it with the negative surface of that name plus ``-``.
    The volume uses the file stem, which is what ``volumedisplay`` hides.
    Both contours use the same absolute level: one sigma below the highest
    density. Positive density is blue and negative density is red.
    """
    filename = _data_name(item.path)
    surface = Path(filename).stem
    negative = surface + "-"
    quoted = _mae_quote(surface)
    quoted_negative = _mae_quote(negative)
    return [
        f"visimport entry={entry_id} map_type={_mae_quote('Fo-Fc')} {_mae_quote(filename)}",
        f"surfacesetisovalue {quoted} entry={entry_id} isovalue={item.level:.8f} "
        "invert_for_paired_surface=true",
        f"surfacestyle {quoted} entry={entry_id} style=mesh",
        f"surfacestyle {quoted_negative} entry={entry_id} style=mesh",
        f"surfacescheme {quoted} entry={entry_id} scheme={_mae_quote('Color')} "
        f"color={_mae_quote('blue')}",
        f"surfacescheme {quoted_negative} entry={entry_id} scheme={_mae_quote('Color')} "
        f"color={_mae_quote('red')}",
        f"surfacedisplay entry={entry_id} display=true {quoted}",
        f"surfacedisplay entry={entry_id} display=true {quoted_negative}",
        f"volumedisplay entry={entry_id} display=false bounding_box=false {quoted}",
    ]


def _maestro_group_lines(entry_id: int, site: int, created: set[int]) -> list[str]:
    name = _mae_quote(f"Site {site}")
    if site not in created:
        created.add(site)
        return [f"entrygroupcreate {name} entry {_mae_quote(str(entry_id))}"]
    return [f"entrymovetogroup {name} entry {_mae_quote(str(entry_id))}"]


def write_maestro_commands(
    path: Path,
    references: list[FilteredPdb],
    steps: list[IterationSummary],
    finals: list[FilteredPdb],
    residues: list[Residue],
    include_final: bool = True,
) -> None:
    """Write a Maestro command script that builds the same entries as the project.

    The script is what a machine without Schrödinger can hand to Maestro later.
    It opens the summary links, so those files have to stay beside the script.
    Entry numbers start at 1, which is true in a new project.
    """
    omit = _omit_scene(steps)
    lines = [
        "# loadMaestro.cmd",
        "# Generated by prepare_summary.py",
        "#",
        "# Maestro command script. Start a new project, then run this file",
        "# from the command script editor, or drag it onto the Workspace.",
        "# PDB and map paths are relative to this script. Those names are",
        "# symbolic links to the reconstruction files.",
        "#",
        "# Entry numbers below start at 1. That is the numbering of a new,",
        "# empty project, which is the project this script expects.",
        "#",
        *(
            [
                "# The reference model is ball-and-stick in silver, and it is",
                "# the only entry in the Workspace when the script finishes.",
                "# The initial omit model and the final refined model are",
                "# ball-and-stick in VMD Name colors, with no green atom.",
                "# The Fo-Fc clip is imported into the final entry as an Fo-Fc",
                "# map. Positive density is a blue mesh and negative density",
                "# is a red mesh, both at one sigma below the highest density.",
                "# The volume and its outline box are hidden.",
                "# Only the residues named below are shown. Chain a is not chain A.",
            ]
            if omit
            else [
                "# The light reference is ball-and-stick in silver, and it is the",
                "# only entry in the Workspace when the script finishes.",
                "# Each added model is ball-and-stick in VMD Name colors. The atom",
                "# placed in that iteration, the one with the highest PDB serial,",
                "# is bright green.",
                "# The reconstructed final model uses the same colors, with no",
                "# green atom.",
                "# Each map is imported as an Fo-Fc map. Positive density is a blue",
                "# mesh and negative density is a red mesh, both at one sigma",
                "# below the highest density in that map. The volume and its",
                "# outline box are hidden.",
                "# Only the residues named below are shown. Chain a is not chain A.",
            ]
        ),
        "",
    ]
    if any(step.site is not None for step in steps):
        if omit:
            lines.extend([
                "# More than one site was requested. Site 0 is the model site",
                "# and site 1 is the additional site. Each site is an entry",
                "# group holding the reference, the initial omit model, and",
                "# the final refined model. The final entry carries that",
                "# site's Fo-Fc clip. Each site is drawn with its own residues.",
                "# Chain a is not chain A.",
                "",
            ])
        else:
            lines.extend([
                "# More than one site was reconstructed. Each site is an entry",
                "# group. Site 0 is imported, then site 1. A step that adds no",
                "# atom is that site's residual model. Each site is drawn with",
                "# its own residues. The reconstructed final model is imported",
                "# after both sites only when the run wrote r-final, and then",
                "# it shows both sites' residues. The reference and that final",
                "# model stay outside the groups.",
                "",
            ])
    entry_id = 1
    reference_entry = None
    grouped: set[int] = set()
    for reference in references:
        lines.append(f"# reference ({_data_name(reference.path)})")
        lines.append(_maestro_import_line(_data_name(reference.path), "reference"))
        lines.extend(
            _maestro_style_lines(
                entry_id, reference, residues, silver=True, highlight=False
            )
        )
        lines.append("")
        reference_entry = entry_id
        entry_id += 1
    final_used = False
    for step in steps:
        model = step.added
        highlight = step.placed
        if model is None and step.map_file is not None and finals:
            model = finals[-1]
            highlight = False
            final_used = True
        if model is None:
            continue
        phrase = _step_phrase(step.step, step.site)
        shown = step.residues or residues
        title = _entry_title(step)
        named = _entry_comment(step)
        if named is not None:
            lines.append(named)
        elif highlight:
            placed = model.highlight
            note = placed.describe() if placed else "no atoms"
            lines.append(f"# {phrase} placed atom: {note}")
        else:
            lines.append(f"# {phrase} residual model, no highlight")
        lines.append(_maestro_import_line(_data_name(model.path), title))
        lines.extend(
            _maestro_style_lines(
                entry_id,
                model,
                shown,
                silver=step.silver,
                highlight=highlight and not step.silver,
            )
        )
        if step.silver and reference_entry is None:
            reference_entry = entry_id
        if step.site is not None:
            lines.extend(_maestro_group_lines(entry_id, step.site, grouped))
        if step.map_file is not None:
            lines.append(_step_map_caption(step))
            lines.extend(_maestro_map_lines(entry_id, step.map_file))
        lines.append("")
        entry_id += 1
    if not final_used and include_final:
        for final in finals:
            lines.append("# reconstructed final, no highlight")
            lines.append(_maestro_import_line(_data_name(final.path), "final"))
            lines.extend(
                _maestro_style_lines(
                    entry_id, final, residues, silver=False, highlight=False
                )
            )
            lines.append("")
            entry_id += 1
    if reference_entry is not None:
        lines.append(f"entrywsincludeonly entry {_mae_quote(str(reference_entry))}")
    lines.append("fit")
    lines.append("")
    path.write_text("\n".join(lines), encoding="utf-8")


def _schrodinger_run() -> Path | None:
    """Return the Schrödinger ``run`` launcher, if one is installed."""
    candidates: list[Path] = []
    env = os.environ.get("SCHRODINGER")
    if env:
        candidates.append(Path(env) / "run")
    opt = Path("/opt/schrodinger")
    if opt.is_dir():
        candidates.extend(sorted(opt.glob("suites*/run")))
    apps = Path("/Applications")
    if apps.is_dir():
        for folder in sorted(apps.glob("SchrodingerSuites*")):
            candidates.append(folder / "run")
            candidates.append(folder / "Contents/MacOS/run")
    for candidate in candidates:
        if candidate.is_file():
            return candidate
    return None


def write_maestro_project(
    path: Path,
    references: list[FilteredPdb],
    steps: list[IterationSummary],
    finals: list[FilteredPdb],
    residues: list[Residue],
    include_final: bool = True,
) -> Path:
    """Write a Maestro project archive, or a command script when Maestro is absent.

    A two-site run puts each site's entries in a group. The reference, and a
    final refinement when ``include_final`` is set, stay outside those groups.
    The archive is written only when Schrödinger's ``run`` launcher is
    installed. Otherwise this writes ``loadMaestro.cmd`` and does not import
    Schrödinger modules. The returned path is the file that was written.
    """
    command = path.with_name("loadMaestro.cmd")
    if _schrodinger_run() is None:
        write_maestro_commands(
            command, references, steps, finals, residues, include_final
        )
        if path.is_file() and path.resolve() != command.resolve():
            path.unlink()
        return command
    try:
        import schrodinger.infra.mmproj    # type: ignore[import-not-found]
    except ImportError:
        _write_maestro_project_via_schrodinger(
            path, references, steps, finals, include_final
        )
    else:
        _write_maestro_project(path, references, steps, finals, include_final)
    if command.is_file() and command.resolve() != path.resolve():
        command.unlink()
    return path


def _atom_payload(record: AtomRecord | None) -> dict | None:
    if record is None:
        return None
    return {
        "chain": record.chain,
        "resseq": record.resseq,
        "resname": record.resname,
        "name": record.name,
        "serial": record.serial,
    }


def _pdb_payload(item: FilteredPdb) -> dict:
    return {
        "path": str(item.path),
        "structure_path": (
            None if item.structure_path is None else str(item.structure_path)
        ),
        "natoms": item.natoms,
        "highlight": _atom_payload(item.highlight),
        "highlight_index": item.highlight_index,
        "newest_source": _atom_payload(item.newest_source),
        "newest_source_kept": item.newest_source_kept,
    }


def _map_payload(item: MapCopy | None) -> dict | None:
    if item is None:
        return None
    return {
        "path": str(item.path),
        "stdev": item.stdev,
        "level": item.level,
        "sigma": item.sigma,
    }


def _maestro_payload(
    path: Path,
    references: list[FilteredPdb],
    steps: list[IterationSummary],
    finals: list[FilteredPdb],
    include_final: bool = True,
) -> dict:
    """Plain data the Schrödinger process can rebuild without pickle."""
    return {
        "archive": str(path),
        "references": [_pdb_payload(item) for item in references],
        "steps": [
            {
                "step": item.step,
                "site": item.site,
                "placed": item.placed,
                "title": item.title,
                "silver": item.silver,
                "added": None if item.added is None else _pdb_payload(item.added),
                "map_file": _map_payload(item.map_file),
            }
            for item in steps
        ],
        "finals": [_pdb_payload(item) for item in finals],
        "include_final": include_final,
    }


def _atom_from_payload(data: dict | None) -> AtomRecord | None:
    if data is None:
        return None
    return AtomRecord(
        chain=data["chain"],
        resseq=data["resseq"],
        resname=data["resname"],
        name=data["name"],
        serial=data["serial"],
    )


def _pdb_from_payload(data: dict) -> FilteredPdb:
    raw_clip = data.get("structure_path")
    return FilteredPdb(
        path=Path(data["path"]),
        natoms=data["natoms"],
        highlight=_atom_from_payload(data["highlight"]),
        highlight_index=data["highlight_index"],
        newest_source=_atom_from_payload(data["newest_source"]),
        newest_source_kept=data["newest_source_kept"],
        structure_path=None if not raw_clip else Path(raw_clip),
    )


def _map_from_payload(data: dict | None) -> MapCopy | None:
    if data is None:
        return None
    return MapCopy(
        path=Path(data["path"]),
        stdev=data["stdev"],
        level=data["level"],
        sigma=data["sigma"],
    )


def _maestro_from_payload(
    payload: dict,
) -> tuple[Path, list[FilteredPdb], list[IterationSummary], list[FilteredPdb], bool]:
    references = [_pdb_from_payload(item) for item in payload["references"]]
    steps = [
        IterationSummary(
            step=item["step"],
            site=item.get("site"),
            placed=item.get("placed", True),
            title=item.get("title"),
            silver=bool(item.get("silver", False)),
            added=None if item["added"] is None else _pdb_from_payload(item["added"]),
            map_file=_map_from_payload(item["map_file"]),
        )
        for item in payload["steps"]
    ]
    finals = [_pdb_from_payload(item) for item in payload["finals"]]
    return (
        Path(payload["archive"]),
        references,
        steps,
        finals,
        bool(payload.get("include_final", True)),
    )


def _write_maestro_project_via_schrodinger(
    path: Path,
    references: list[FilteredPdb],
    steps: list[IterationSummary],
    finals: list[FilteredPdb],
    include_final: bool = True,
) -> None:
    runner = _schrodinger_run()
    if runner is None:
        raise SystemExit(
            "Schrödinger Maestro is required to write the project archive, "
            "and the run launcher was not found."
        )
    # The script runs as __main__, so its dataclasses pickle as __main__.FilteredPdb.
    # Schrödinger's python imports this file as a module and cannot resolve that.
    with tempfile.NamedTemporaryFile("w", suffix=".json", delete=False) as handle:
        json.dump(
            _maestro_payload(path, references, steps, finals, include_final),
            handle,
        )
        payload = handle.name
    code = (
        "import json, os, sys\n"
        f"sys.path.insert(0, {str(Path(__file__).resolve().parent)!r})\n"
        "import prepare_summary as tool\n"
        "payload = json.load(open(os.environ['XFEL_MAESTRO_PAYLOAD']))\n"
        "archive, references, steps, finals, include_final = "
        "tool._maestro_from_payload(payload)\n"
        "tool._write_maestro_project("
        "archive, references, steps, finals, include_final)\n"
    )
    env = os.environ.copy()
    env["XFEL_MAESTRO_PAYLOAD"] = payload
    try:
        subprocess.check_call([str(runner), "python3", "-c", code], env=env)
    finally:
        os.unlink(payload)


def _style_structure(
    st, pdb: FilteredPdb, *, silver: bool, highlight: bool
) -> None:
    """Ball-and-stick. Silver for the reference, VMD Name colors otherwise."""
    from schrodinger import structure
    from schrodinger.infra import mm    # type: ignore[import-not-found]

    st.applyStyle(structure.ATOM_BALLNSTICK, structure.BOND_BALLNSTICK)
    for atom in st.atom:
        mm.mmctg_atom_set_ribbon_style(
            st.handle, atom.index, mm.MMCT_RIBBON_STYLE_NONE
        )
        if silver:
            atom.color = _SILVER
        else:
            atom.color = _NAME_RGB.get(atom.atomic_number, (200, 200, 200))
    if silver or not highlight or pdb.highlight is None:
        return
    chosen = None
    serial = pdb.highlight.serial
    if serial is not None:
        for atom in st.atom:
            if atom.property.get("i_pdb_PDB_serial") == serial:
                chosen = atom
                break
    if chosen is None:
        index = (pdb.highlight_index or 0) + 1
        if 1 <= index <= st.atom_total:
            chosen = st.atom[index]
    if chosen is not None:
        chosen.color = _BRIGHT_GREEN


def _isosurface(ivol, center, level: float, name: str, color: tuple[int, int, int]):
    """One mesh of ``ivol`` at ``level``, typed as an Fo-Fc contour."""
    from schrodinger.infra import mmsurf    # type: ignore[import-not-found]

    surface = mmsurf.mmsurf_new_isosurface(
        ivol,
        level,
        False,
        0.0,
        float(center[0]),
        float(center[1]),
        float(center[2]),
        0,
    )
    mmsurf.mmsurf_generate_molecular_isolines(ivol, surface)
    mmsurf.mmsurf_set_name(surface, name)
    mmsurf.mmsurf_set_surface_type(surface, "Fo-Fc")
    mmsurf.mmsurf_set_rgb_color(surface, color)
    mmsurf.mmsurf_set_style(surface, mmsurf.MMSURF_STYLE_MESH)
    mmsurf.mmsurf_set_transparency(surface, 0)
    mmsurf.mmsurf_set_visibility(surface, True)
    volume_name = mmsurf.mmvol_get_name(ivol)
    mmsurf.mmsurf_set_volume_name(surface, volume_name)
    mmsurf.mmsurf_set_scheme_volume_name(surface, volume_name)
    return surface


def _add_map(proj, row, item: MapCopy, label: str) -> int:
    """Attach an Fo-Fc mesh pair of ``item`` to a project row.

    The volume is copied into the project, including when ``item.path`` is a
    symbolic link, so the archive does not depend on that link later. The
    positive contour is blue and the negative contour is red. They share one
    absolute level, one sigma below the highest density, and Maestro pairs
    them because the negative surface name is the positive name plus ``-``.
    The returned count is the number of vertices in both meshes. The volume
    itself stays hidden.
    """
    from schrodinger.infra import _mmsurf, mmproj, mmsurf    # type: ignore[import-not-found]

    ivol, center, _kind, _comment = mmsurf.mmvisio_read_ccp4(str(item.path))
    entry_index = mmproj.mmproj_project_entry_id_to_index(
        proj.handle, int(row.entry_id)
    )
    mmproj.mmproj_index_entry_add_volume(proj.handle, entry_index, ivol)
    level = float(item.level)
    mmsurf.mmsurf_set_gen_isolines(True)
    negative_name = _mmsurf.mmsurf_get_paired_name(label)
    positive = _isosurface(ivol, center, level, label, (0, 0, 255))
    negative = _isosurface(ivol, center, -level, negative_name, (255, 0, 0))
    mmsurf.mmvol_set_visible(ivol, False)
    mmproj.mmproj_index_entry_add_surface(proj.handle, entry_index, positive, None)
    mmproj.mmproj_index_entry_add_surface(proj.handle, entry_index, negative, None)
    return int(mmsurf.mmsurf_get_num_vertices(positive)) + int(
        mmsurf.mmsurf_get_num_vertices(negative)
    )


_WATER_NAMES = frozenset({"HOH", "WAT", "DOD", "H2O", "TIP", "SPC"})
# Full source structures, reused while one project is written.
_MAESTRO_SOURCES: dict[Path, object] = {}


def _residue_key(atom) -> tuple[str, int, str]:
    return (atom.chain, atom.resnum, atom.inscode or " ")


def _is_protein_residue(atoms) -> bool:
    """A residue with a carbon alpha. Calcium named CA1 is not one."""
    return any(atom.element == "C" and atom.pdbname.strip() == "CA" for atom in atoms)


def _is_water_residue(atoms) -> bool:
    return bool(atoms) and atoms[0].pdbres.strip() in _WATER_NAMES


def _read_maestro_source(path: Path):
    from schrodinger import structure

    key = path.expanduser().resolve()
    source = _MAESTRO_SOURCES.get(key)
    if source is None:
        source = structure.Structure.read(str(key))
        _MAESTRO_SOURCES[key] = source
    return source


def _extract_residues(source, keys: set[tuple[str, int, str]]):
    indices = [atom.index for atom in source.atom if _residue_key(atom) in keys]
    return source.extract(indices)


def _protein_residue_numbers(source) -> dict[tuple[str, str], list[int]]:
    grouped: dict[tuple[str, int, str], list] = {}
    for atom in source.atom:
        grouped.setdefault(_residue_key(atom), []).append(atom)
    numbers: dict[tuple[str, str], list[int]] = {}
    for (chain, resnum, inscode), atoms in grouped.items():
        if _is_protein_residue(atoms):
            numbers.setdefault((chain, inscode), []).append(resnum)
    for key in numbers:
        numbers[key] = sorted(set(numbers[key]))
    return numbers


def _connect_ligand_residue(model, atoms) -> None:
    """Join one site residue into a single covalent molecule.

    Maestro ignores zero-order bonds when it decides what a ligand is, so a
    metal cluster whose oxygens are only coordinated stays several pieces and
    is labeled Other. Single bonds are added only inside this residue.
    """
    index = {atom.index: atom for atom in atoms}
    for bond in list(model.bond):
        if bond.order == 0 and bond.atom1.index in index and bond.atom2.index in index:
            bond.order = 1
    parent = {atom.index: atom.index for atom in atoms}

    def find(item: int) -> int:
        while parent[item] != item:
            parent[item] = parent[parent[item]]
            item = parent[item]
        return item

    def union(left: int, right: int) -> None:
        left_root = find(left)
        right_root = find(right)
        if left_root != right_root:
            parent[right_root] = left_root

    for bond in model.bond:
        if (
            bond.order >= 1
            and bond.atom1.index in index
            and bond.atom2.index in index
        ):
            union(bond.atom1.index, bond.atom2.index)
    components: dict[int, list] = {}
    for atom in atoms:
        components.setdefault(find(atom.index), []).append(atom)
    roots = list(components)
    if len(roots) < 2:
        return
    anchor = components[roots[0]][0]
    for root in roots[1:]:
        model.addBond(anchor, components[root][0], 1)


def _connect_ligand_residues(model) -> None:
    grouped: dict[tuple[str, int, str], list] = {}
    for atom in model.atom:
        grouped.setdefault(_residue_key(atom), []).append(atom)
    for atoms in grouped.values():
        if _is_protein_residue(atoms) or _is_water_residue(atoms):
            continue
        _connect_ligand_residue(model, atoms)


def _protein_ligand_keys(model) -> set[tuple[str, int, str]]:
    """Amino acids Maestro currently calls a ligand."""
    from schrodinger.structutils import analyze

    grouped: dict[tuple[str, int, str], list] = {}
    for atom in model.atom:
        grouped.setdefault(_residue_key(atom), []).append(atom)
    hits: set[tuple[str, int, str]] = set()
    for ligand in analyze.find_ligands(model):
        for index in ligand.atom_indexes:
            key = _residue_key(model.atom[index])
            atoms = grouped.get(key)
            if atoms and _is_protein_residue(atoms):
                hits.add(key)
    return hits


def _with_protein_context(source, shown: set[tuple[str, int, str]]):
    """Displayed amino acids stay protein, and each other residue is a ligand.

    A short peptide is small enough for Maestro to call it a ligand. Residues
    further along that chain are included until the chain is too long to be a
    ligand. The caller hides those extra residues, so the Workspace still
    shows the selected site. A residue that is not protein and not water, the
    site cluster, is connected into one ligand.
    """
    included = set(shown)
    numbers = _protein_residue_numbers(source)
    model = _extract_residues(source, included)
    for _ in range(80):
        _connect_ligand_residues(model)
        hits = _protein_ligand_keys(model)
        if not hits:
            return model
        added = False
        chains = {(chain, inscode) for chain, _resnum, inscode in hits}
        for chain, inscode in chains:
            targets = [
                resnum
                for hit_chain, resnum, hit_code in hits
                if hit_chain == chain and hit_code == inscode
            ]
            present = {
                resnum
                for hit_chain, resnum, hit_code in included
                if hit_chain == chain and hit_code == inscode
            }
            available = [
                resnum
                for resnum in numbers.get((chain, inscode), ())
                if resnum not in present
            ]
            if not targets or not available:
                continue
            neighbor = min(
                available,
                key=lambda resnum: min(abs(resnum - target) for target in targets),
            )
            included.add((chain, neighbor, inscode))
            added = True
        if not added:
            return model
        model = _extract_residues(source, included)
    _connect_ligand_residues(model)
    return model


def _maestro_model(pdb: FilteredPdb, title: str, *, silver: bool, highlight: bool):
    """The structure imported for one Maestro entry."""
    from schrodinger import structure

    clip_path = pdb.structure_path or pdb.path
    clip = structure.Structure.read(str(clip_path))
    shown = {_residue_key(atom) for atom in clip.atom}
    source_path = pdb.path.expanduser().resolve()
    if clip_path.expanduser().resolve() == source_path:
        source = clip
    else:
        source = _read_maestro_source(pdb.path)
    model = _with_protein_context(source, shown)
    _style_structure(model, pdb, silver=silver, highlight=highlight)
    for atom in model.atom:
        if _residue_key(atom) not in shown:
            atom.visible = False
    model.title = title
    return model


def _import_entry(
    proj, pdb: FilteredPdb, title: str, *, silver: bool, highlight: bool
):
    model = _maestro_model(pdb, title, silver=silver, highlight=highlight)
    return proj.importStructure(model, name=title)


def _maestro_group(project, row, site: int, titled: set[int]) -> None:
    """Move one row into the group for ``site``, creating the group if needed."""
    group_id = f"site{site}"
    row.moveToGroup(group_id)
    if site not in titled:
        project.groups[group_id].title = f"Site {site}"
        titled.add(site)


def _write_maestro_project(
    path: Path,
    references: list[FilteredPdb],
    steps: list[IterationSummary],
    finals: list[FilteredPdb],
    include_final: bool = True,
) -> None:
    from schrodinger import project
    from schrodinger.infra import mm, mmproj, mmsurf    # type: ignore[import-not-found]

    path = path.expanduser().resolve()
    path.parent.mkdir(parents=True, exist_ok=True)
    mmsurf.mmsurf_initialize(mm.MMERR_DEFAULT_HANDLER)
    mmsurf.mmvisio_initialize(mm.MMERR_DEFAULT_HANDLER)
    work = Path(tempfile.mkdtemp(prefix="xfel-maestro-"))
    project_dir = work / "loadMaestro.prj"
    try:
        handle = mmproj.mmproj_project_new(str(project_dir))
        opened = project.Project(project_handle=handle)
        reference_row = None
        grouped: set[int] = set()
        for reference in references:
            reference_row = _import_entry(
                opened, reference, "reference", silver=True, highlight=False
            )
            print(f"maestro: reference ({reference.path.name})")
        final_used = False
        for step in steps:
            model = step.added
            highlight = step.placed
            if model is None and step.map_file is not None and finals:
                model = finals[-1]
                highlight = False
                final_used = True
            if model is None:
                continue
            title = _entry_title(step)
            row = _import_entry(
                opened,
                model,
                title,
                silver=step.silver,
                highlight=highlight and not step.silver,
            )
            if step.silver and reference_row is None:
                reference_row = row
            if step.site is not None:
                _maestro_group(opened, row, step.site, grouped)
            vertices = 0
            if step.map_file is not None:
                vertices = _add_map(opened, row, step.map_file, f"{title} map")
            note = "" if highlight else ", no highlight"
            label = title if step.site is None else f"site {step.site} {title}"
            print(
                f"maestro: {label} ({model.path.name}{note}, "
                f"mesh vertices {vertices})"
            )
        if not final_used and include_final:
            for final in finals:
                _import_entry(
                    opened, final, "final", silver=False, highlight=False
                )
                print(f"maestro: final ({final.path.name}, no highlight)")
        if reference_row is not None:
            reference_row.includeOnly()
        opened.close()
        if path.exists():
            path.unlink()
        written = Path(project.zip_project(str(project_dir), str(path.parent)))
        if written.resolve() != path.resolve():
            written.replace(path)
        print(f"maestro: {path}")
    finally:
        _MAESTRO_SOURCES.clear()
        shutil.rmtree(work, ignore_errors=True)



_FRAGMENT_SITE_RE = re.compile(r"_([A-Za-z0-9])(\d+)_\d+A\.map$")
_MODEL_SUFFIXES = {".pdb", ".ent", ".cif", ".mmcif"}


def _is_omit_directory(run_dir: Path) -> bool:
    """An omit-map run has a refined model and no reconstruction iterations."""
    if _iteration_folders(run_dir):
        return False
    if any(run_dir.glob("*_refined.pdb")):
        return True
    inputs = run_dir / "inputs"
    if not inputs.is_dir():
        return False
    return any(inputs.glob("reference.*")) and any(inputs.glob("omit.*"))


def _model_link(run_dir: Path, stem: str) -> Path:
    """``inputs/reference.pdb`` or ``inputs/omit.pdb``, saved when the job starts."""
    folder = run_dir / "inputs"
    found = []
    if folder.is_dir():
        found = sorted(
            path
            for path in folder.glob(stem + ".*")
            if path.is_file() and path.suffix.lower() in _MODEL_SUFFIXES
        )
    if len(found) == 1:
        return found[0]
    if not found:
        raise SystemExit(
            f"The {stem} model was not found in {folder}. "
            "An omit-map calculation saves it there when the job starts."
        )
    names = ", ".join(path.name for path in found)
    raise SystemExit(f"{folder} has more than one {stem} model: {names}")


def _require_pdb(path: Path, role: str) -> None:
    text = path.read_text(encoding="utf-8", errors="replace")
    if "ATOM" not in text and "HETATM" not in text:
        raise SystemExit(
            f"The {role} model {path.name} has no ATOM records, so its residues cannot be clipped."
        )


def _refined_pdb(run_dir: Path) -> Path:
    found = sorted(path for path in run_dir.glob("*_refined.pdb") if path.is_file())
    if len(found) == 1:
        return found[0]
    if not found:
        raise SystemExit(f"No *_refined.pdb file in {run_dir}.")
    names = "\n".join(f"  {path.name}" for path in found)
    raise SystemExit(f"More than one refined model in {run_dir}:\n{names}")


def _fragment_residue(path: Path) -> Residue | None:
    match = _FRAGMENT_SITE_RE.search(path.name)
    if match is None:
        return None
    return Residue(match.group(1), int(match.group(2)))


def _omit_fragments(run_dir: Path) -> dict[tuple[str, int], Path]:
    """The newest Fo-Fc clip for each chain and residue named in a fragment."""
    chosen: dict[tuple[str, int], Path] = {}
    for path in sorted(run_dir.glob("*.map")):
        if not path.is_file():
            continue
        residue = _fragment_residue(path)
        if residue is None:
            continue
        key = (residue.chain, residue.resseq)
        previous = chosen.get(key)
        if previous is None or path.stat().st_mtime >= previous.stat().st_mtime:
            chosen[key] = path
    return chosen


def _residues_from_top_pymol(run_dir: Path) -> list[Residue]:
    """Residues selected by the omit-map PyMOL script in the run directory."""
    scripts = sorted(
        path
        for path in run_dir.glob("pymol_*.pml")
        if path.is_file() and not path.name.endswith("_render.pml")
    )
    residues: list[Residue] = []
    seen: set[tuple[str, int]] = set()
    for script in scripts:
        text = script.read_text(encoding="utf-8", errors="replace")
        for raw in text.splitlines():
            found = PML_RESIDUE_RE.match(raw.strip())
            if found is None:
                continue
            residue = Residue(found.group(1), int(found.group(2)))
            key = (residue.chain, residue.resseq)
            if key in seen:
                continue
            seen.add(key)
            residues.append(residue)
    return residues


def _omit_filename(role: str, site: int | None, suffix: str) -> str:
    stem = role if site is None else f"site{site}_{role}"
    return stem + suffix


def _omit_sites(
    run_dir: Path,
    residues: list[Residue] | None,
    residues1: list[Residue] | None,
) -> list[tuple[int | None, list[Residue], Path]]:
    """Each site's residue list and Fo-Fc clip.

    One site is unnumbered, so its entries stay outside a Maestro group.
    An additional site makes site 0 and site 1, and site 1 is the second group.
    """
    fragments = _omit_fragments(run_dir)
    if not fragments:
        raise SystemExit(
            f"No Fo-Fc clip (*_<chain><residue>_<radius>A.map) in {run_dir}."
        )
    recorded = []
    for index in (0, 1):
        record = _recorded_site(run_dir, index)
        if record and record.get("chain") is not None and record.get("resi") is not None:
            recorded.append((index, record))

    def shown_for(record: dict | None, explicit: list[Residue] | None, key: tuple[str, int]) -> list[Residue]:
        if explicit is not None:
            return explicit
        if record is not None:
            chosen = residues_from_site_record(record)
            if chosen:
                return chosen
        return [Residue(*key)]

    if recorded:
        if residues1 is not None and all(index != 1 for index, _record in recorded):
            raise SystemExit(
                "--resid1 names residues for the additional site. This omit run has one site."
            )
        sites: list[tuple[int | None, list[Residue], Path]] = []
        for index, record in recorded:
            key = (str(record["chain"]), int(record["resi"]))
            fragment = fragments.get(key)
            if fragment is None:
                raise SystemExit(
                    f"No Fo-Fc clip for site {index} residue {key[0]}{key[1]} in {run_dir}."
                )
            explicit = residues if index == 0 else residues1
            shown = shown_for(record, explicit, key)
            if not shown:
                raise SystemExit(f"Site {index} has no residues to display.")
            sites.append((index, shown, fragment))
        if len(sites) == 1:
            _index, shown, fragment = sites[0]
            return [(None, shown, fragment)]
        return sites

    keys = list(fragments)
    if len(keys) > 2:
        names = "\n".join(f"  {fragments[key].name}" for key in keys)
        raise SystemExit(f"More than two Fo-Fc clips in {run_dir}:\n{names}")
    if residues1 is not None and len(keys) < 2:
        raise SystemExit(
            "--resid1 names residues for the additional site. This omit run has one Fo-Fc clip."
        )
    pymol = _residues_from_top_pymol(run_dir)
    sites = []
    for index, key in enumerate(keys):
        explicit = residues if index == 0 else residues1
        if explicit is not None:
            shown = explicit
        elif index == 0 and pymol:
            shown = pymol
        else:
            shown = [Residue(*key)]
        site_index = None if len(keys) == 1 else index
        sites.append((site_index, shown, fragments[key]))
    return sites


def _prepare_omit(
    run_dir: Path,
    residues: list[Residue] | None,
    residues1: list[Residue] | None,
) -> Path:
    """Link the reference, the initial omit model, the refined model, and each Fo-Fc clip."""
    reference = _model_link(run_dir, "reference")
    omit = _model_link(run_dir, "omit")
    refined = _refined_pdb(run_dir)
    for path, role in (
        (reference, "reference"),
        (omit, "initial omit"),
        (refined, "final refined"),
    ):
        _require_pdb(path, role)
    sites = _omit_sites(run_dir, residues, residues1)
    summary = run_dir / "summary"
    summary.mkdir(parents=True, exist_ok=True)
    print(f"summary: {summary}")
    clipped = Path(tempfile.mkdtemp(prefix="xfel-summary-"))
    steps: list[IterationSummary] = []
    try:
        for site_index, shown, fragment in sites:
            where = "" if site_index is None else f"site {site_index} "
            for title, source, silver in (
                ("reference", reference, True),
                ("omit", omit, False),
                ("final", refined, False),
            ):
                dest = summary / _omit_filename(title, site_index, source.suffix)
                placed = _place_pdb(source, dest, clipped, shown)
                print(f"{where}{title}: {dest.name} ({placed.natoms} atoms)")
                map_file = None
                if title == "final":
                    map_dest = summary / _omit_filename("fofc", site_index, ".map")
                    print(f"{where}map: {map_dest.name}")
                    map_file = copy_map(fragment, map_dest)
                steps.append(
                    IterationSummary(
                        step=0,
                        added=placed,
                        map_file=map_file,
                        site=site_index,
                        placed=False,
                        residues=list(shown),
                        title=title,
                        silver=silver,
                    )
                )
        shared = _union_residues(
            {
                site_index: shown
                for site_index, shown, _fragment in sites
            }
        )
        write_vmd(
            summary / "loadVMD.cmd",
            [],
            steps,
            [],
            shared,
            include_final=False,
        )
        write_chimerax(
            summary / "loadChimeraX.cmd",
            [],
            steps,
            [],
            shared,
            include_final=False,
        )
        maestro = write_maestro_project(
            summary / "loadMaestro.prjzip",
            [],
            steps,
            [],
            shared,
            include_final=False,
        )
    finally:
        shutil.rmtree(clipped, ignore_errors=True)
    print(f"wrote {summary / 'loadVMD.cmd'}")
    print(f"wrote {summary / 'loadChimeraX.cmd'}")
    print(f"wrote {maestro}")
    return summary


def prepare(
    run_dir: Path,
    residues: list[Residue] | None = None,
    residues1: list[Residue] | None = None,
) -> Path:
    run_dir = run_directory(run_dir)
    if not run_dir.is_dir():
        raise SystemExit(f"Run directory not found: {run_dir}")
    if _is_omit_directory(run_dir):
        return _prepare_omit(run_dir, residues, residues1)
    inputs = run_dir / "inputs"
    if not inputs.is_dir():
        raise SystemExit(f"No inputs directory in {run_dir}")
    light_paths = sorted(inputs.glob("light_*.pdb"))
    if not light_paths:
        raise SystemExit(f"No light_*.pdb file in {inputs}")

    iterations = collect_iterations(run_dir)
    if not iterations:
        raise SystemExit(
            f"No r-iteration-## or r-site#-iteration-## directories in {run_dir}"
        )
    by_site = _residues_by_site(run_dir, iterations, residues, residues1)
    shared = _union_residues(by_site)
    final_paths = collect_finals(run_dir)
    if not final_paths:
        raise SystemExit(f"No *_reconstructed_final.pdb file in {run_dir}")
    # One site always loads the reconstructed final. Two sites already show
    # each site's residual model, so the separate final is the r-final pass.
    dual = any(slot.site is not None for slot in iterations)
    include_final = (not dual) or (run_dir / "r-final").is_dir()

    summary = run_dir / "summary"
    summary.mkdir(parents=True, exist_ok=True)
    print(f"summary: {summary}")
    for stale in summary.glob("step*_refined.pdb"):
        stale.unlink()

    clipped = Path(tempfile.mkdtemp(prefix="xfel-summary-"))
    references: list[FilteredPdb] = []
    steps: list[IterationSummary] = []
    finals: list[FilteredPdb] = []
    try:
        references, steps, finals = _fill_summary(
            summary, clipped, light_paths, iterations, final_paths, by_site
        )
        write_vmd(
            summary / "loadVMD.cmd",
            references,
            steps,
            finals,
            shared,
            include_final=include_final,
        )
        write_chimerax(
            summary / "loadChimeraX.cmd",
            references,
            steps,
            finals,
            shared,
            include_final=include_final,
        )
        maestro = write_maestro_project(
            summary / "loadMaestro.prjzip",
            references,
            steps,
            finals,
            shared,
            include_final=include_final,
        )
    finally:
        shutil.rmtree(clipped, ignore_errors=True)
    print(f"wrote {summary / 'loadVMD.cmd'}")
    print(f"wrote {summary / 'loadChimeraX.cmd'}")
    print(f"wrote {maestro}")
    return summary


def _fill_summary(
    summary: Path,
    clipped: Path,
    light_paths: list[Path],
    iterations: list[IterationSlot],
    final_paths: list[Path],
    by_site: dict[int | None, list[Residue]],
) -> tuple[list[FilteredPdb], list[IterationSummary], list[FilteredPdb]]:
    shared = _union_residues(by_site)
    references: list[FilteredPdb] = []
    for source in light_paths:
        dest = summary / source.name
        filtered = _place_pdb(source, dest, clipped, shared)
        references.append(filtered)
        print(f"reference: {dest.name} ({filtered.natoms} atoms)")

    steps: list[IterationSummary] = []
    for slot in iterations:
        site_residues = _residues_for(by_site, slot.site)
        item = IterationSummary(
            step=slot.step, site=slot.site, residues=list(site_residues)
        )
        # A single-site residual has no added PDB here. Maestro attaches
        # that step's map to the reconstructed final, as before. A two-site
        # residual keeps the refined model of that site.
        source = slot.added
        placed = source is not None
        if source is None and slot.site is not None:
            source = slot.refined
        if source is not None:
            dest = summary / summary_filename(source.name, slot.site)
            item.added = _place_pdb(
                source, dest, clipped, site_residues, keep_newest=placed
            )
            item.placed = placed
            phrase = _step_phrase(slot.step, slot.site)
            if placed:
                described = (
                    item.added.highlight.describe()
                    if item.added.highlight
                    else "no atoms"
                )
                print(
                    f"{phrase} added:   {dest.name} "
                    f"({item.added.natoms} atoms, green {described})"
                )
                wanted = {
                    (residue.chain, residue.resseq) for residue in site_residues
                }
                outside = (
                    item.added.newest_source is not None
                    and (item.added.newest_source.chain, item.added.newest_source.resseq)
                    not in wanted
                )
                if outside:
                    print(
                        "note: the atom placed in "
                        f"{source.name} is {item.added.newest_source.describe()}, "
                        "which is outside the residue list for this site. "
                        "It is kept and highlighted.",
                        file=sys.stderr,
                    )
            else:
                print(
                    f"{phrase} model:   {dest.name} "
                    f"({item.added.natoms} atoms, no highlight)"
                )
        if slot.map_file is not None:
            source = slot.map_file
            dest = summary / summary_filename(source.name, slot.site)
            phrase = _step_phrase(slot.step, slot.site)
            print(f"{phrase} map:     {dest.name}")
            item.map_file = copy_map(source, dest)
            print(f"         {_map_caption(slot.step, item.map_file, slot.site)[2:]}")
        if item.added is None and item.map_file is None:
            continue
        steps.append(item)

    finals: list[FilteredPdb] = []
    for source in final_paths:
        dest = summary / summary_filename(source.name)
        filtered = _place_pdb(source, dest, clipped, shared)
        finals.append(filtered)
        print(f"final: {dest.name} ({filtered.natoms} atoms, no highlight)")
        if filtered.newest_source is not None and not filtered.newest_source_kept:
            print(
                "warning: the newest atom in "
                f"{source.name} is {filtered.newest_source.describe()}, "
                "which is outside the residue list and is not shown.",
                file=sys.stderr,
            )

    return references, steps, finals


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Link a reconstruction or omit-map run into a summary folder and "
            "write VMD, ChimeraX, and Maestro files for the selected residues."
        )
    )
    parser.add_argument(
        "run_dir",
        type=Path,
        help=(
            "Reconstruction directory containing inputs/ and "
            "r-iteration-##/ or r-site#-iteration-##/, or an omit-map "
            "directory containing *_refined.pdb"
        ),
    )
    parser.add_argument(
        "--resid",
        help=(
            "Residues to keep for site 0, or for the only site. Chain id plus "
            "residue number, comma-separated. The chain character is kept as "
            "written, so a189 is not A189. Example: A602,A170,A189. When "
            "omitted, residues come from inputs/sites.json, or from the "
            "PyMOL scripts when that file has no site list."
        ),
    )
    parser.add_argument(
        "--resid1",
        help=(
            "Residues to keep for site 1 when the run has an additional site. "
            "Same form as --resid. Example: a189,a170,a332. When omitted, "
            "site 1 is the additional site and the neighbouring residues saved "
            "in inputs/sites.json. A one-site run rejects this option."
        ),
    )
    args = parser.parse_args(argv)
    residues = parse_residues(args.resid) if args.resid else None
    residues1 = parse_residues(args.resid1, option="--resid1") if args.resid1 else None
    prepare(args.run_dir, residues, residues1)


if __name__ == "__main__":
    main()
