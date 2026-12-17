"""Rebuild an omit model by placing reference atoms on omit-map peaks.

Each iteration refines the current omit model, calculates the omit map, and
inserts the closest reference atom at the highest peak. The next iteration
starts from those refined coordinates with the new atom included. The peak
search is the local-maximum and optional spline placement in ``xfel_web.peaks``.
"""

from __future__ import annotations

import csv
import json
import math
import re
import shutil
import time
import zipfile
from dataclasses import dataclass
from pathlib import Path
from xml.sax.saxutils import escape

import gemmi

from xfel_web.ccp4 import _element_symbol
from xfel_web.interrupt import check as check_stopped
from xfel_web.peaks import DensityMap, choose_peak, spline_maximum_index
from xfel_web.restraints import harmonic_atom_key, site_and_additional_residues

def format_duration(seconds: float) -> str:
    """A short clock reading, such as ``12.4 s`` or ``3 min 5 s``."""
    seconds = max(0.0, float(seconds))
    if seconds < 60:
        return f"{seconds:.1f} s"
    whole = int(round(seconds))
    minutes, secs = divmod(whole, 60)
    hours, minutes = divmod(minutes, 60)
    if hours:
        return f"{hours} h {minutes} min {secs} s"
    return f"{minutes} min {secs} s"


WARN_DISTANCE_A = 1.0
STOP_DISTANCE_A = 3.0
SECTION_HALF_A = 2.0
SECTION_STEP_A = 0.05


@dataclass(frozen=True)
class PdbAtom:
    chain: str
    resseq: int
    icode: str
    name: str
    alt: str
    resname: str
    element: str
    occ: float
    xyz: tuple[float, float, float]
    line: str

    @property
    def identity(self) -> tuple:
        """Chain, residue, insertion code, and atom name. Altloc is not included."""
        return (self.chain, self.resseq, self.icode, self.name)

    @property
    def record_key(self) -> tuple:
        return self.identity + (self.alt,)


def read_pdb_atoms(path: Path) -> list[PdbAtom]:
    atoms = []
    with Path(path).open(encoding="utf-8", errors="replace") as handle:
        for raw in handle:
            if not raw.startswith(("ATOM", "HETATM")) or len(raw) < 54:
                continue
            try:
                resseq = int(raw[22:26])
                xyz = (float(raw[30:38]), float(raw[38:46]), float(raw[46:54]))
            except ValueError:
                continue
            occ_text = raw[54:60].strip() if len(raw) >= 60 else ""
            try:
                occ = float(occ_text) if occ_text else 1.0
            except ValueError:
                occ = 1.0
            atoms.append(
                PdbAtom(
                    chain=raw[21],
                    resseq=resseq,
                    icode=raw[26] if len(raw) > 26 else " ",
                    name=raw[12:16].strip(),
                    alt=raw[16],
                    resname=raw[17:20].strip(),
                    element=_element_symbol(raw),
                    occ=occ,
                    xyz=xyz,
                    line=raw.rstrip("\n"),
                )
            )
    return atoms


def describe_atom(atom: PdbAtom) -> str:
    icode = atom.icode.strip()
    residue = f"{atom.resseq}{icode}"
    alt = atom.alt.strip() or "blank"
    return (
        f"{atom.name} {atom.resname} chain {atom.chain} residue {residue} "
        f"altloc {alt} element {atom.element}"
    )


def missing_atoms(
    reference: list[PdbAtom],
    omit: list[PdbAtom],
    excluded: set[tuple],
    *,
    include_present: bool = False,
) -> list[PdbAtom]:
    """Heavy reference atoms that may be placed on a peak.

    Hydrogens and non-positive occupancies are left out. Unless
    ``include_present`` is set, an atom whose name is already in the omit
    model is left out as well. ``excluded`` holds atoms already placed in
    this run.
    """
    present = set() if include_present else {atom.identity for atom in omit}
    missing = []
    for atom in reference:
        if atom.element in {"H", "D"} or atom.occ <= 0:
            continue
        if atom.identity in present or atom.record_key in excluded:
            continue
        missing.append(atom)
    return missing


def closest_atom(
    atoms: list[PdbAtom], xyz: tuple[float, float, float]
) -> tuple[PdbAtom | None, float | None]:
    best = None
    best_distance = None
    for atom in atoms:
        distance = math.dist(atom.xyz, xyz)
        if best_distance is None or distance < best_distance:
            best = atom
            best_distance = distance
    return best, best_distance


def place_record_at(record: str, xyz: tuple[float, float, float]) -> str:
    """Copy a PDB atom record and set columns 31–54 to orthogonal coordinates."""
    text = record.rstrip("\n")
    if len(text) < 54 or not text.startswith(("ATOM", "HETATM")):
        raise ValueError("The reference atom is not an ATOM or HETATM record.")
    x, y, z = (float(value) for value in xyz)
    return f"{text[:30]}{x:8.3f}{y:8.3f}{z:8.3f}{text[54:]}".rstrip()


def _refined_added_name(dark_id: str, atom_name: str, iteration: int, site: int | None = None) -> str:
    """File name for the refined model after one atom has been inserted."""
    label = "".join(ch if ch.isalnum() else "_" for ch in atom_name.strip()) or "atom"
    return f"{dark_id}_refined_added_{label}{_step_tag(iteration, site)}.pdb"


def _line_identity(line: str) -> tuple | None:
    """Chain, residue, insertion code, and atom name of one PDB record."""
    if not line.startswith(("ATOM", "HETATM")) or len(line) < 27:
        return None
    try:
        resseq = int(line[22:26])
    except ValueError:
        return None
    icode = line[26] if len(line) > 26 else " "
    return (line[21], resseq, icode, line[12:16].strip())


def _identity_positions(pdb_text: str, identity: tuple) -> list[tuple[float, float, float]]:
    """Cartesian coordinates of every record with this identity."""
    found = []
    for line in pdb_text.splitlines():
        if _line_identity(line) != identity or len(line) < 54:
            continue
        try:
            found.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
        except ValueError:
            continue
    return found


def _moved_record(distances: list[float]):
    """One distance, or each distance when the removed records were not together."""
    if not distances:
        return None
    if len({round(item, 2) for item in distances}) == 1:
        return float(distances[0])
    return [float(item) for item in distances]


def _moved_text(moved) -> str:
    if isinstance(moved, list):
        return " and ".join(f"{item:.2f} Å" for item in moved)
    return f"{moved:.2f} Å"


def remove_atom_identity(pdb_text: str, identity: tuple) -> str:
    """Remove every ATOM and HETATM record with this identity. Altloc is ignored."""
    kept = [line for line in pdb_text.splitlines() if _line_identity(line) != identity]
    return "\n".join(kept) + ("\n" if kept else "")


def _identity_label(atom: PdbAtom) -> str:
    """Chain, residue, and atom name. Altloc is not part of the identity."""
    icode = atom.icode.strip()
    return f"{atom.name} chain {atom.chain} residue {atom.resseq}{icode}"


def _link_record(line: str) -> str | None:
    """Return one PDB ``LINK`` record, or None when the line is not one.

    A record that already starts in column 1 keeps its spacing. Leading
    whitespace is removed so a text file of extracted records is accepted.
    ``LINKR`` and any other name that merely begins with ``LINK`` are left alone.
    """
    text = line.rstrip("\r\n")
    body = text.lstrip(" \t")
    if len(body) < 4 or not body.startswith("LINK"):
        return None
    rest = body[4:]
    if rest and not rest[0].isspace():
        return None
    if text.startswith("LINK"):
        return text
    return body


def read_link_records(path: Path) -> list[str]:
    """LINK records in ``path``, in file order. Exact repeats are omitted."""
    records = []
    with Path(path).open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            record = _link_record(line)
            if record is not None:
                records.append(record)
    return _unique_link_records(records)


def _unique_link_records(records: list[str]) -> list[str]:
    """First occurrence of each LINK record. Trailing space does not make a new one."""
    unique = []
    seen = set()
    for record in records:
        key = record.rstrip()
        if key in seen:
            continue
        seen.add(key)
        unique.append(key)
    return unique


def apply_link_records(pdb_text: str, records: list[str]) -> str:
    """Replace every LINK record in a PDB with ``records``.

    An empty list leaves the text unchanged. Existing LINK records are
    removed, including repeats, and each supplied record is written once.
    The new records stand where the first old record stood. A file that had
    none receives them immediately before the first ``ATOM`` or ``HETATM``
    record, or before ``END`` when the file has no atoms.
    """
    records = _unique_link_records(records)
    if not records:
        return pdb_text
    lines = pdb_text.splitlines()
    kept: list[str] = []
    insert_at = None
    for line in lines:
        if _link_record(line) is not None:
            if insert_at is None:
                insert_at = len(kept)
            continue
        kept.append(line)
    if insert_at is None:
        insert_at = next(
            (index for index, line in enumerate(kept) if line.startswith(("ATOM", "HETATM"))),
            None,
        )
    if insert_at is None:
        insert_at = next(
            (index for index, line in enumerate(kept) if line.startswith("END")),
            len(kept),
        )
    updated = kept[:insert_at] + list(records) + kept[insert_at:]
    text = "\n".join(updated)
    if pdb_text.endswith(("\n", "\r\n")) or not pdb_text:
        text += "\n"
    return text


def replace_link_records(path: Path, records: list[str]) -> None:
    """Replace the LINK records in ``path``. An empty list leaves the file unchanged."""
    if not records:
        return
    text = path.read_text(encoding="utf-8", errors="replace")
    updated = apply_link_records(text, records)
    if updated != text:
        path.write_text(updated, encoding="utf-8")


def _link_distance_text(distance: float) -> str:
    """Five-column PDB distance. Three decimals while the value fits."""
    text = f"{distance:.3f}"
    if len(text) > 5:
        text = f"{distance:.2f}"
    if len(text) > 5:
        text = f"{distance:.1f}"
    return f"{text:>5}"[:5]


def _link_atom_fields(record: str, start: int) -> dict | None:
    """One LINK endpoint. ``start`` is the atom-name column, 12 or 42."""
    name = record[start:start + 4].strip()
    if not name:
        return None
    chain_at = start + 9
    resseq_at = start + 10
    try:
        resseq = int(record[resseq_at:resseq_at + 4])
    except ValueError:
        return None
    return {
        "name": name,
        "alt": record[start + 4].strip(),
        "chain": record[chain_at],
        "resi": resseq,
        "icode": record[resseq_at + 4].strip() if len(record) > resseq_at + 4 else "",
    }


def _link_coordinate(index: dict, atom: dict) -> tuple[float, float, float] | None:
    """Coordinates of one LINK endpoint. A blank altloc uses the only position."""
    key = (atom["chain"], atom["resi"], atom["icode"], atom["name"])
    if atom["alt"]:
        found = index.get((*key, atom["alt"]), [])
    else:
        found = index.get((*key, ""), [])
        if not found:
            found = []
            for (chain, resi, icode, name, _alt), xyzs in index.items():
                if (chain, resi, icode, name) == key:
                    found.extend(xyzs)
    if not found:
        return None
    distinct = {tuple(round(value, 3) for value in xyz) for xyz in found}
    if len(distinct) != 1:
        return None
    return found[0]


# REFMAC writes this esd on a link whose target is the sum of ionic radii.
# An external restraint with the same sigma changes the target and not the weight.
SITE_LINK_SIGMA = 0.02


def _atom_index(pdb_path: Path) -> dict[tuple, list]:
    index: dict[tuple, list] = {}
    for atom in read_pdb_atoms(pdb_path):
        key = (atom.chain, int(atom.resseq), atom.icode.strip(), atom.name, atom.alt.strip())
        index.setdefault(key, []).append(atom.xyz)
    return index


def _eligible_site_link(record: str, index: dict, sites: set[tuple[str, int]]):
    """A site link whose atoms are both present, or None.

    The link touches ``sites`` when either atom has that chain and residue
    number. Both symmetry operators are the identity. A missing atom, a
    symmetry copy, and a link outside the sites return None.
    """
    line = record.rstrip("\n")
    padded = line.ljust(78)
    first = _link_atom_fields(padded, 12)
    second = _link_atom_fields(padded, 42)
    if first is None or second is None:
        return None
    in_site = (first["chain"], first["resi"]) in sites or (second["chain"], second["resi"]) in sites
    identity = padded[58:65].strip() in {"", "1555"} and padded[66:73].strip() in {"", "1555"}
    if not in_site or not identity:
        return None
    if _link_coordinate(index, first) is None or _link_coordinate(index, second) is None:
        return None
    return first, second, padded


def _restraint_atom_key(atom: dict) -> tuple:
    chain = str(atom.get("chain") or " ")[:1]
    return (chain, int(atom["resi"]), str(atom.get("name") or "").strip().upper())


def _restraint_pair_keys(specs) -> set[frozenset]:
    """Atom pairs already named by the distance-restraint rows."""
    found: set[frozenset] = set()
    for spec in specs or []:
        first, second = spec.get("atom1"), spec.get("atom2")
        if not first or not second:
            continue
        found.add(frozenset((_restraint_atom_key(first), _restraint_atom_key(second))))
    return found


def _exte_dist_atom(atom: dict, role: str) -> str:
    parts = [role, "chain", atom["chain"], "resi", str(int(atom["resi"]))]
    if atom["icode"]:
        parts.extend(("inse", atom["icode"]))
    parts.extend(("atom", atom["name"]))
    if atom["alt"]:
        parts.extend(("altecode", atom["alt"]))
    return " ".join(parts)


def site_link_distance_keywords(
    records: list[str],
    pdb_path: Path,
    residues,
    reserved=None,
    sigma: float = SITE_LINK_SIGMA,
) -> tuple[str, int, int]:
    """External distance lines for site LINK records whose atoms are both present.

    The target is the distance written in the record. ``sigma`` is the
    external-restraint weight, 0.02 Å unless the form sets another positive
    value. A pair already named by ``reserved`` distance restraints is omitted,
    so that row stays the one REFMAC keeps. The count of lines and the count
    of omitted pairs are returned with the text.
    """
    sites = {(str(chain)[:1], int(resi)) for chain, resi in residues}
    if not records or not sites:
        return "", 0, 0
    index = _atom_index(pdb_path)
    reserved_pairs = _restraint_pair_keys(reserved)
    lines: list[str] = []
    skipped = 0
    seen: set[frozenset] = set()
    for record in records:
        parsed = _eligible_site_link(record, index, sites)
        if parsed is None:
            continue
        first, second, padded = parsed
        raw = padded[73:78].strip()
        try:
            distance = float(raw)
        except ValueError:
            continue
        pair = frozenset(
            (
                (first["chain"], first["resi"], first["name"].upper()),
                (second["chain"], second["resi"], second["name"].upper()),
            )
        )
        if pair in seen:
            continue
        seen.add(pair)
        if pair in reserved_pairs:
            skipped += 1
            continue
        lines.append(
            f"exte dist {_exte_dist_atom(first, 'first')} {_exte_dist_atom(second, 'second')} "
            f"value {distance:.3f} sigma {sigma:.3f} type 0"
        )
    return "\n".join(lines), len(lines), skipped


def _assign_site_link_restraints(child: dict, records: list[str], pdb_path: Path) -> str:
    """Store site LINK distances on ``child`` for this refinement, and describe them."""
    if not child.get("update_link_distances"):
        return ""
    sigma = float(child.get("link_distance_sigma", SITE_LINK_SIGMA))
    text, count, skipped = site_link_distance_keywords(
        records,
        pdb_path,
        site_and_additional_residues(child),
        child.get("distance_restraints"),
        sigma,
    )
    child["link_distance_restraints"] = text
    if count == 0:
        note = (
            "No site LINK distance was sent to REFMAC. "
            "A record is used once both of its atoms are present."
        )
    else:
        noun = "distance" if count == 1 else "distances"
        note = (
            f"{count} site LINK {noun} sent to REFMAC as external restraints, "
            f"sigma {sigma:.3f} Å."
        )
    if skipped:
        named = "pair is" if skipped == 1 else "pairs are"
        note += f" {skipped} {named} already named by a distance restraint, which is kept."
    return note


def _apply_site_link_restraints(child: dict, records: list[str], pdb_path: Path, log) -> None:
    """Attach this step's site LINK targets and record how many were sent."""
    note = _assign_site_link_restraints(child, records, pdb_path)
    if note:
        log(note)


def update_site_link_distances(
    records: list[str],
    pdb_path: Path,
    residues,
) -> tuple[list[str], list[str]]:
    """Replace target distances for LINK records that touch the sites.

    A record is updated when at least one atom lies in ``residues`` (chain and
    residue number), both atoms are present in ``pdb_path``, and both symmetry
    operators are the identity. The distance becomes the Cartesian distance in
    that model. A record whose atoms are missing, or that names a symmetry
    copy, is returned unchanged.
    """
    sites = {(str(chain)[:1], int(resi)) for chain, resi in residues}
    if not records or not sites:
        return list(records), []
    index = _atom_index(pdb_path)
    updated: list[str] = []
    notes: list[str] = []
    for record in records:
        parsed = _eligible_site_link(record, index, sites)
        if parsed is None:
            updated.append(record.rstrip())
            continue
        first, second, padded = parsed
        distance = math.dist(
            _link_coordinate(index, first),
            _link_coordinate(index, second),
        )
        old_text = padded[73:78].strip()
        try:
            old_distance = float(old_text) if old_text else None
        except ValueError:
            old_distance = None
        if old_distance is not None and abs(old_distance - distance) < 5e-4:
            updated.append(record.rstrip())
            continue
        rewritten = padded[:73] + _link_distance_text(distance) + padded[78:]
        updated.append(rewritten.rstrip())
        notes.append(
            f"LINK {first['name']} {first['chain']}{first['resi']} — "
            f"{second['name']} {second['chain']}{second['resi']}: "
            f"{old_text or 'blank'} Å replaced by {distance:.3f} Å."
        )
    return _unique_link_records(updated), notes


def _prepare_omit_snapshot(working: Path, snapshot: Path, records: list[str]) -> None:
    """Copy the working model and replace its LINK records with ``records``."""
    if working.resolve() != snapshot.resolve():
        shutil.copy2(working, snapshot)
    replace_link_records(snapshot, records)


def _link_count_text(count: int) -> str:
    noun = "LINK record" if count == 1 else "LINK records"
    return f"{count} {noun}"


def configured_link_records(cfg: dict, emit) -> list[str]:
    """LINK records that replace those in every omit model before refinement.

    The switch defaults to on. The source is the starting omit model, unless
    ``link_records`` names another file. Either source replaces the LINK
    records already in the initial omit model and in each step. The switch
    being off yields no records.
    """
    if not cfg.get("restore_links", True):
        return []
    external = cfg.get("link_records")
    source = Path(external) if external else Path(cfg["files"]["dark_pdb"])
    if not source.is_file():
        raise ValueError(f"The LINK record file was not found: {source}")
    records = read_link_records(source)
    if external and not records:
        raise ValueError(
            f"{source.name} contains no LINK records. "
            "Leave the LINK record file empty to use the starting omit model."
        )
    if records:
        emit(
            f"LINK records: {_link_count_text(len(records))} from {source.name}. "
            "They replace the LINK records in the initial omit model and in each step's omit model "
            "before refinement."
        )
    else:
        emit(f"{source.name} contains no LINK records, so none are copied.")
    return records


def insert_atom_record(pdb_text: str, record: str) -> str:
    """Insert one PDB atom, with a fresh serial, beside its residue or before END."""
    record = record.rstrip("\n")
    if len(record) < 54 or not record.startswith(("ATOM", "HETATM")):
        raise ValueError("The reference atom is not an ATOM or HETATM record.")
    lines = pdb_text.splitlines()
    serial = 0
    for line in lines:
        if line.startswith(("ATOM", "HETATM")) and len(line) >= 11:
            try:
                serial = max(serial, int(line[6:11]))
            except ValueError:
                continue
    padded = record.ljust(80)
    updated = f"{padded[:6]}{serial + 1:5d}{padded[11:]}".rstrip()
    chain = record[21]
    resseq = int(record[22:26])
    icode = record[26] if len(record) > 26 else " "
    last_match = None
    end_at = None
    for index, line in enumerate(lines):
        if line.startswith(("ATOM", "HETATM")) and len(line) > 26:
            try:
                same = line[21] == chain and int(line[22:26]) == resseq and line[26] == icode
            except ValueError:
                same = False
            if same:
                last_match = index
        if end_at is None and line.startswith("END"):
            end_at = index
    if last_match is not None:
        lines.insert(last_match + 1, updated)
    elif end_at is not None:
        lines.insert(end_at, updated)
    else:
        lines.append(updated)
    return "\n".join(lines) + "\n"


def locate_peak(map_path: Path, neighborhood_size: int, spline_seed: bool, spline_order: int):
    """Return the highest local-maximum voxel, or None when the map has no finite peak.

    ``spline_seed`` moves the reported point to the spline maximum inside the
    neighborhood. The density is the value on the voxel ``choose_peak`` selected.
    """
    import numpy as np

    density_map = DensityMap(map_path)
    rho = density_map.original
    valid = np.isfinite(rho)
    exclusion = np.zeros(rho.shape, dtype=bool)
    found = choose_peak(rho, valid, exclusion, int(neighborhood_size))
    if found is None:
        return None
    index, density = found
    point = np.asarray(index, dtype=float)
    if spline_seed:
        point = np.asarray(
            spline_maximum_index(rho, index, int(neighborhood_size), int(spline_order)),
            dtype=float,
        )
    xyz = np.asarray(density_map.to_cart(point), dtype=float).reshape(3)
    grid_index = tuple(int(value) for value in np.asarray(index).reshape(3))
    voxel_xyz = np.asarray(
        density_map.to_cart(np.asarray(grid_index, dtype=float)),
        dtype=float,
    ).reshape(3)
    return {
        "index": grid_index,
        "point": tuple(float(value) for value in point.reshape(3)),
        "xyz": tuple(float(value) for value in xyz),
        "voxel_xyz": tuple(float(value) for value in voxel_xyz),
        "density": float(density),
        "map": density_map,
    }


def _sample_density(values, index):
    """Trilinear density at a continuous array index. Outside the grid is NaN."""
    import numpy as np

    point = np.asarray(index, dtype=float).reshape(3)
    shape = np.asarray(values.shape, dtype=int)
    if np.any(point < 0) or np.any(point > shape - 1):
        return float("nan")
    base = np.floor(point).astype(int)
    upper = np.minimum(base + 1, shape - 1)
    weight = point - base
    total = 0.0
    for dx in (0, 1):
        for dy in (0, 1):
            for dz in (0, 1):
                corner = (
                    int(upper[0] if dx else base[0]),
                    int(upper[1] if dy else base[1]),
                    int(upper[2] if dz else base[2]),
                )
                factor = (
                    (weight[0] if dx else 1.0 - weight[0])
                    * (weight[1] if dy else 1.0 - weight[1])
                    * (weight[2] if dz else 1.0 - weight[2])
                )
                total += factor * float(values[corner])
    return float(total)


def _section_directions() -> list[tuple[str, tuple[float, float, float]]]:
    """Unit vectors for the Cartesian cube through the peak.

    The three axes, six face diagonals, and four body diagonals are lines
    through the same point. Each vector has length 1 Å, so an offset along
    it is a distance in angstroms. A face diagonal is divided by √2 and a
    body diagonal by √3.
    """
    face = math.sqrt(2.0)
    body = math.sqrt(3.0)
    directions = [
        ("density_x", (1.0, 0.0, 0.0)),
        ("density_y", (0.0, 1.0, 0.0)),
        ("density_z", (0.0, 0.0, 1.0)),
        ("density_xy_p", (1.0 / face, 1.0 / face, 0.0)),
        ("density_xy_m", (1.0 / face, -1.0 / face, 0.0)),
        ("density_xz_p", (1.0 / face, 0.0, 1.0 / face)),
        ("density_xz_m", (1.0 / face, 0.0, -1.0 / face)),
        ("density_yz_p", (0.0, 1.0 / face, 1.0 / face)),
        ("density_yz_m", (0.0, 1.0 / face, -1.0 / face)),
    ]
    for signs in ((1, 1, 1), (1, 1, -1), (1, -1, 1), (1, -1, -1)):
        label = "".join("p" if sign > 0 else "m" for sign in signs)
        directions.append(
            (
                f"density_xyz_{label}",
                tuple(sign / body for sign in signs),
            )
        )
    return directions


def write_cross_sections(density_map, xyz, path: Path, *, header: list[str]) -> None:
    """Write density profiles through ``xyz``, from −2 Å to +2 Å along each line."""
    import numpy as np

    origin = np.asarray(xyz, dtype=float)
    directions = _section_directions()
    count = round((2 * SECTION_HALF_A) / SECTION_STEP_A)
    offsets = [-SECTION_HALF_A + index * SECTION_STEP_A for index in range(count + 1)]
    columns = []
    for _name, direction in directions:
        vector = np.asarray(direction, dtype=float)
        samples = []
        for offset in offsets:
            point = origin + float(offset) * vector
            samples.append(_sample_density(density_map.original, density_map.to_index(point)))
        columns.append(samples)
    lines = list(header)
    lines.append(
        "# offset_A is the signed distance in angstroms along each line. "
        "Face diagonals are unit vectors with components ±1/sqrt(2). "
        "Body diagonals are unit vectors with components ±1/sqrt(3). "
        "p is positive and m is negative, in x, y, z order."
    )
    lines.append("# offset_A " + " ".join(name for name, _direction in directions))

    def _fmt(value: float) -> str:
        if not math.isfinite(value):
            return "nan"
        return f"{value:.6f}"

    for row, offset in enumerate(offsets):
        values = " ".join(_fmt(column[row]) for column in columns)
        lines.append(f"{float(offset):7.3f} {values}")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


class _IterationLog:
    def __init__(self, emit, path: Path):
        self._emit = emit
        self._path = path
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("", encoding="utf-8")

    def __call__(self, message: str = "") -> None:
        text = str(message).rstrip("\n")
        self._emit(text)
        with self._path.open("a", encoding="utf-8") as handle:
            handle.write(text + "\n")


def _harmonic_selection(cfg: dict, added: list[dict]) -> list[dict]:
    """Harmonic targets for one refinement, each carrying its own sigma.

    Atoms added in earlier iterations use the sigma for that switch. Specified
    atoms use the sigma on their line, or the default for that list. A specified
    atom replaces an added atom of the same identity, so the line sigma is the
    one written.
    """
    specified = []
    if cfg.get("harmonic_positions"):
        default = float(cfg.get("harmonic_position_sigma", 0.03))
        for item in cfg.get("harmonic_position_atoms") or []:
            raw = item.get("sigma")
            specified.append(
                {
                    "chain": item["chain"],
                    "resi": int(item["resi"]),
                    "name": item["name"],
                    "alt": item.get("alt") or "",
                    "icode": item.get("icode") or "",
                    "sigma": default if raw in (None, "") else float(raw),
                }
            )
    held = {harmonic_atom_key(atom) for atom in specified}
    chosen = []
    if cfg.get("harmonic_added") and added:
        sigma = float(cfg.get("harmonic_sigma", 0.1))
        for item in added:
            atom = {
                "chain": item["chain"],
                "resi": int(item["resi"]),
                "name": item["name"],
                "alt": item.get("alt") or "",
                "icode": item.get("icode") or "",
                "sigma": sigma,
            }
            if harmonic_atom_key(atom) in held:
                continue
            chosen.append(atom)
    chosen.extend(specified)
    return chosen


def _omit_config(
    cfg: dict,
    omit_pdb: Path,
    output_dir: Path,
    added: list[dict],
    *,
    render_png: bool,
) -> dict:
    """Omit-map settings for one iteration, plus the harmonic restraints for that step."""
    child = _iteration_config(cfg, omit_pdb, output_dir)
    child["render_png"] = render_png
    # The starting model is refined before any atom is added. Later steps,
    # including the residual map of the finished model, keep refmac_ncyc.
    if not added and "initial_refmac_ncyc" in cfg:
        child["refmac_ncyc"] = int(cfg["initial_refmac_ncyc"])
    atoms = _harmonic_selection(cfg, added)
    if atoms:
        child["harmonic_atoms"] = atoms
        child["harmonic_sigma"] = float(cfg.get("harmonic_sigma", 0.1))
    return child


def _iteration_config(cfg: dict, omit_pdb: Path, output_dir: Path) -> dict:
    child = dict(cfg)
    child["output_dir"] = output_dir
    child["files"] = dict(cfg["files"])
    child["files"]["dark_pdb"] = omit_pdb
    child["recompute_map"] = True
    child["recompute_fragment"] = True
    child["ray_trace"] = True
    child["show_oec_bonds"] = False
    child["geometry_bonds"] = True
    child["viewer_light_label"] = "Reference site"
    return child


def _present(
    result: dict,
    *,
    view_id: str,
    iteration: int,
    checkpoint: bool,
    caption: str,
    extras: list,
    steps: list | None = None,
    site: int | None = None,
    final_refinement: bool = False,
) -> dict:
    shown = dict(result)
    shown["view_id"] = view_id
    shown["iteration"] = iteration
    shown["checkpoint"] = checkpoint
    shown["caption"] = caption
    if final_refinement:
        shown["final_refinement"] = True
    files = list(result.get("files") or [])
    for role, path in extras:
        if Path(path).is_file():
            files.append({"role": role, "path": str(path)})
    shown["files"] = files
    if steps is not None:
        shown["steps"] = steps
    if site is not None:
        shown["site"] = int(site)
    return shown


def _xyz_text(xyz) -> str:
    return f"{xyz[0]:.3f} {xyz[1]:.3f} {xyz[2]:.3f}"


def _atom_table_label(atom: PdbAtom) -> str:
    """Short residue label for one row of the reconstruction table."""
    icode = atom.icode.strip()
    label = f"{atom.name} {atom.resname} {atom.chain}{atom.resseq}{icode}"
    alt = atom.alt.strip()
    if alt:
        label += f" alt {alt}"
    return label


def _residue_label(atom: PdbAtom) -> str:
    """Residue named beside the voxel marker in the 3D viewer."""
    icode = atom.icode.strip()
    label = f"{atom.resname} {atom.chain}{atom.resseq}{icode}"
    alt = atom.alt.strip()
    if alt:
        label += f" alt {alt}"
    return label


def _viewer_voxel(peak, atom: PdbAtom | None, distance: float | None) -> dict | None:
    """Marker for the strongest voxel, plus the nearest reference atom when one exists."""
    if peak is None:
        return None
    marker = {"xyz": [float(value) for value in peak["voxel_xyz"]]}
    if atom is not None and distance is not None:
        marker["atom"] = atom.name
        marker["residue"] = _residue_label(atom)
        marker["distance"] = float(distance)
    return marker


def _refmac_log(directory: Path, cfg: dict) -> Path:
    cycles = int(cfg.get("refmac_ncyc") or 0)
    return directory / f"{cfg['dark_id']}_vs_{cfg['light_id']}_refmac{cycles}.log"


_FINAL_BLOCK = re.compile(r"Final results\s*\$\$(.*?)\n\s*\$\$", re.DOTALL)
_STAT_LINE = re.compile(
    r"^[ \t]*(R factor|R free)[ \t]+([+-]?\d+(?:\.\d+)?)(?:[ \t]+([+-]?\d+(?:\.\d+)?))?[ \t]*$",
    re.MULTILINE,
)
# Spaces stay on one line. A missing free-R column must not consume the next cycle.
_CYCLE_POINT = re.compile(
    r"^[ \t]*(?:\$\$)?[ \t]*(\d+)[ \t]+([+-]?\d+(?:\.\d+)?)(?:[ \t]+([+-]?\d+(?:\.\d+)?))?",
    re.MULTILINE,
)
_RFACTOR_TABLE = "Rfactor analysis, stats vs cycle"
_NUMBER = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"
# CGMAT prints the cycle number, then the accepted positional shift for that cycle.
# A gamma retry can print the shift line again before the next cycle starts.
_SHIFT_EVENT = re.compile(
    rf"CGMAT cycle number\s*=\s*(\d+)"
    rf"|average,\s+maximum and rms of positional shifts\s+({_NUMBER})\s+({_NUMBER})\s+({_NUMBER})"
)


def _site_label(text) -> str:
    """Blank PDB and mmCIF placeholders become an empty label."""
    cleaned = str(text).replace("\x00", "").strip()
    if cleaned in {".", "?"}:
        return ""
    return cleaned


def _model_positions(path: Path) -> dict[tuple, list[tuple[float, float, float]]]:
    """Coordinates of the first model, keyed by chain, residue, name, and altloc."""
    structure = gemmi.read_structure(str(path))
    positions: dict[tuple, list[tuple[float, float, float]]] = {}
    if len(structure) == 0:
        return positions
    for chain in structure[0]:
        chain_name = _site_label(chain.name)
        for residue in chain:
            icode = _site_label(residue.seqid.icode)
            residue_number = int(residue.seqid.num)
            for atom in residue:
                key = (
                    chain_name,
                    residue_number,
                    icode,
                    _site_label(atom.name),
                    _site_label(atom.altloc),
                )
                point = (float(atom.pos.x), float(atom.pos.y), float(atom.pos.z))
                positions.setdefault(key, []).append(point)
    return positions


def coordinate_rmsd(initial: Path, final: Path) -> tuple[float | None, int]:
    """Unsuperposed RMSD of atoms present in both models.

    Atoms match on chain, residue number, insertion code, atom name, and
    altloc. The coordinates stay in the model frame, so a shift from
    refinement is included. A pair of files with no shared atom, or a file
    that cannot be read, returns ``(None, 0)``.
    """
    initial = Path(initial)
    final = Path(final)
    if not initial.is_file() or not final.is_file():
        return None, 0
    try:
        left = _model_positions(initial)
        right = _model_positions(final)
    except (OSError, RuntimeError, ValueError):
        return None, 0
    total = 0.0
    count = 0
    for key, starts in left.items():
        ends = right.get(key)
        if not ends:
            continue
        for start, end in zip(starts, ends):
            total += math.dist(start, end) ** 2
            count += 1
    if count == 0:
        return None, 0
    return math.sqrt(total / count), count


def _cycle_points(section: str) -> list[dict]:
    """Rows of a REFMAC cycle table. The third number, when present, is R-free."""
    points = []
    seen: set[int] = set()
    for cycle, r_factor, r_free in _CYCLE_POINT.findall(section):
        number = int(cycle)
        if number in seen:
            continue
        seen.add(number)
        points.append(
            {
                "cycle": number,
                "r_factor": float(r_factor),
                "r_free": float(r_free) if r_free else None,
            }
        )
    points.sort(key=lambda row: row["cycle"])
    return points


def _rfactor_section(text: str) -> str:
    """The R-factor-versus-cycle table, without a later geometry table."""
    start = text.rfind(_RFACTOR_TABLE)
    if start < 0:
        return ""
    rest = text[start + len(_RFACTOR_TABLE):]
    newline = rest.find("\n")
    if newline < 0:
        return ""
    body = rest[newline + 1:]
    cut = len(body)
    for token in ("\n$TABLE", "\n$TEXT"):
        pos = body.find(token)
        if 0 <= pos < cut:
            cut = pos
    return body[:cut]


def _final_r_pairs(text: str) -> dict[str, tuple[float | None, float]]:
    """Initial and final values from the ``Final results`` block.

    Two numbers are the initial and final columns. One number is the final
    value, and the initial value stays unset so the cycle table can supply it.
    """
    block = _FINAL_BLOCK.search(text)
    if not block:
        return {}
    found: dict[str, tuple[float | None, float]] = {}
    for kind, first, second in _STAT_LINE.findall(block.group(1)):
        if second:
            found[kind] = (float(first), float(second))
        else:
            found[kind] = (None, float(first))
    return found


def _positional_shifts(text: str) -> list[dict]:
    """Average, maximum, and RMS positional shift at each CGMAT cycle.

    The three numbers are those on the REFMAC line ``average, maximum and
    rms of positional shifts``, in that order, in Å. A cycle that prints the
    line more than once keeps the last value, which is the accepted step.
    A log with the shift lines but no cycle numbers numbers them from 1.
    """
    by_cycle: dict[int, dict] = {}
    current = None
    unnumbered: list[dict] = []
    for match in _SHIFT_EVENT.finditer(text):
        if match.group(1):
            current = int(match.group(1))
            continue
        point = {
            "average": float(match.group(2)),
            "maximum": float(match.group(3)),
            "rms": float(match.group(4)),
        }
        if current is None:
            unnumbered.append(point)
            continue
        point["cycle"] = current
        by_cycle[current] = point
    if by_cycle:
        return [by_cycle[cycle] for cycle in sorted(by_cycle)]
    for index, point in enumerate(unnumbered, start=1):
        point["cycle"] = index
    return unnumbered


def read_refmac_refinement(log_path: Path) -> dict | None:
    """R factors and positional shifts for each refinement cycle.

    ``cycles`` is the last cycle number. Cycle 0 is the model before
    refinement, so that number is the count of refinement cycles. The Final
    results block supplies the R-factor endpoints when it has them. Otherwise
    the first and last rows of the cycle table are used. ``shifts`` holds the
    average, maximum, and RMS positional shift at each cycle. A missing log,
    or a log with neither R factors nor shifts, returns None.
    """
    if not log_path.is_file():
        return None
    text = log_path.read_text(encoding="utf-8", errors="replace")
    series = _cycle_points(_rfactor_section(text))
    pairs = _final_r_pairs(text)
    shifts = _positional_shifts(text)
    if not series:
        block = _FINAL_BLOCK.search(text)
        if block:
            series = _cycle_points(block.group(1))
    r_initial, r_final = pairs.get("R factor", (None, None))
    free_initial, free_final = pairs.get("R free", (None, None))
    if series:
        if r_initial is None:
            r_initial = series[0]["r_factor"]
        if r_final is None:
            r_final = series[-1]["r_factor"]
        if free_initial is None:
            free_initial = series[0]["r_free"]
        if free_final is None:
            free_final = series[-1]["r_free"]
    if r_final is None and not series and not shifts:
        return None
    return {
        "cycles": series[-1]["cycle"] if series else None,
        "r_initial": r_initial,
        "r_final": r_final,
        "rfree_initial": free_initial,
        "rfree_final": free_final,
        "series": series,
        "shifts": shifts,
    }


def read_refmac_rfactors(log_path: Path) -> tuple[float | None, float | None]:
    """Final working and free R factors from a refmac5 log.

    The Final column of the ``Final results`` block is preferred. When that
    block is absent, the last row of the cycle table is used. A missing log
    or an unrecognised log returns ``(None, None)``.
    """
    parsed = read_refmac_refinement(log_path)
    if not parsed:
        return None, None
    return parsed.get("r_final"), parsed.get("rfree_final")


def omit_refinement_summary(
    ncyc: int,
    log_path: Path,
    initial_pdb: Path,
    final_pdb: Path,
) -> dict | None:
    """Statistics for an omit-model refinement with a positive cycle count.

    Zero cycles return None, because REFMAC did not move the atoms. R factors
    come from the refmac5 log. The RMSD is the coordinate RMSD between the
    initial omit model and the refined model.
    """
    ncyc = int(ncyc)
    if ncyc <= 0:
        return None
    parsed = read_refmac_refinement(log_path) or {}
    rmsd, n_atoms = coordinate_rmsd(initial_pdb, final_pdb)
    logged = parsed.get("cycles")
    cycles = int(logged) if isinstance(logged, int) and logged > 0 else ncyc
    return {
        "cycles": cycles,
        "r_initial": parsed.get("r_initial"),
        "r_final": parsed.get("r_final"),
        "rfree_initial": parsed.get("rfree_initial"),
        "rfree_final": parsed.get("rfree_final"),
        "rmsd": rmsd,
        "rmsd_atoms": n_atoms,
        "series": list(parsed.get("series") or []),
        "shifts": list(parsed.get("shifts") or []),
    }


def _publish_steps(steps: list[dict], report_row) -> None:
    """Hand the completed rows to the caller without pausing the search."""
    if report_row is None:
        return
    report_row([dict(row) for row in steps])


def _step_row(
    step: int,
    r_factor: float | None,
    r_free: float | None,
    *,
    atom: str = "",
    coordinates=None,
    distance: float | None = None,
    density: float | None = None,
    moved=None,
    note: str = "",
    time: str = "",
    site: int | None = None,
    label: str | None = None,
) -> dict:
    row = {
        "step": step,
        "time": time,
        "r_factor": r_factor,
        "r_free": r_free,
        "atom": atom,
        "coordinates": None if coordinates is None else [float(value) for value in coordinates],
        "distance": None if distance is None else float(distance),
        "density": None if density is None else float(density),
        "moved": moved,
        "note": note,
    }
    if label:
        row["step_label"] = str(label)
    elif site is not None:
        row["site"] = int(site)
        row["step_label"] = f"{int(site)}-{int(step):02d}"
    return row


_STAMPED_SUFFIXES = {".pdb", ".map", ".ccp4", ".png"}
_BINARY_SUFFIXES = _STAMPED_SUFFIXES | {".ent", ".mrc", ".mtz", ".jpg", ".jpeg", ".gif", ".webp"}


def _step_tag(iteration: int, site: int | None = None) -> str:
    """File suffix for one iteration.

    A single-site run uses ``_step03``. A run that reconstructs both sites
    uses ``_site0_step03``.
    """
    if site is None:
        return f"_step{iteration:02d}"
    return f"_site{site}_step{iteration:02d}"


def _json_ready(value):
    """A JSON value. Paths become strings and tuples become lists."""
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, dict):
        return {str(key): _json_ready(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_ready(item) for item in value]
    if isinstance(value, (str, int, float, bool)) or value is None:
        return value
    return str(value)


def _neighbour_records(items) -> list[dict]:
    """Neighbouring residues as stored on the form, with chain case kept."""
    records = []
    for item in items or []:
        if not isinstance(item, dict) or "chain" not in item or "resi" not in item:
            continue
        record = {"chain": str(item["chain"]), "resi": int(item["resi"])}
        if item.get("label"):
            record["label"] = str(item["label"])
        records.append(record)
    return records


def _reconstruction_counts(source: dict | None) -> dict:
    if not isinstance(source, dict) or "n_atoms" not in source:
        return {}
    counts = {"n_atoms": int(source["n_atoms"])}
    if "density_cutoff" in source:
        counts["density_cutoff"] = float(source["density_cutoff"])
    if "candidate_atoms" in source:
        counts["candidate_atoms"] = source["candidate_atoms"]
    return counts


def sites_from_config(cfg: dict) -> list[dict]:
    """Site 0, and site 1 when the form defined an additional site."""
    sites = []
    if "site_chain" in cfg and "site_resi" in cfg:
        sites.append(
            {
                "index": 0,
                "chain": str(cfg["site_chain"]),
                "resi": int(cfg["site_resi"]),
                "label": str(cfg.get("site_label") or ""),
                "map_center": cfg.get("map_center"),
                "map_center_xyz": _json_ready(cfg.get("map_center_xyz")),
                "extra_residues": _neighbour_records(cfg.get("extra_residues")),
                **_reconstruction_counts(cfg),
            }
        )
    extra = cfg.get("additional_site")
    if isinstance(extra, dict) and "chain" in extra and "resi" in extra:
        record = {
            "index": 1,
            "chain": str(extra["chain"]),
            "resi": int(extra["resi"]),
            "label": str(extra.get("label") or ""),
            "map_center": extra.get("map_center"),
            "map_center_xyz": _json_ready(extra.get("map_center_xyz")),
            "extra_residues": _neighbour_records(extra.get("extra_residues")),
            "reconstructed": bool(cfg.get("additional_reconstruction")),
        }
        record.update(_reconstruction_counts(cfg.get("additional_reconstruction")))
        sites.append(record)
    return sites


def write_sites_file(output_dir: Path, sites: list[dict]) -> None:
    """Write ``inputs/sites.json``."""
    folder = output_dir / "inputs"
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "sites.json").write_text(
        json.dumps({"sites": sites}, indent=2) + "\n",
        encoding="utf-8",
    )


def write_reconstruction_inputs(output_dir: Path, cfg: dict) -> None:
    """Save both sites and the parsed form before any iteration runs.

    ``inputs/sites.json`` is the site chain, residue, label, map center, and
    neighbouring residues for each site. Chain case is kept. ``inputs/form_inputs.json``
    is the configuration the reconstruction started from, for a later report.
    """
    write_sites_file(output_dir, sites_from_config(cfg))
    folder = output_dir / "inputs"
    (folder / "form_inputs.json").write_text(
        json.dumps(_json_ready(cfg), indent=2) + "\n",
        encoding="utf-8",
    )


def _iteration_directory(output_dir: Path, iteration: int, site: int | None) -> Path:
    """Directory for one iteration. Both-site runs include the site number."""
    if site is None:
        return output_dir / f"r-iteration-{iteration:02d}"
    return output_dir / f"r-site{site}-iteration-{iteration:02d}"


def _rewrite_mentions(directory: Path, replacements: list[tuple[str, str]]) -> None:
    """Point logs and scripts at the renamed iteration files."""
    for path in directory.rglob("*"):
        if not path.is_file() or path.suffix.lower() in _BINARY_SUFFIXES:
            continue
        data = path.read_bytes()
        if b"\0" in data:
            continue
        try:
            text = data.decode("utf-8")
        except UnicodeDecodeError:
            continue
        updated = text
        for old, new in replacements:
            updated = updated.replace(old, new)
        if updated != text:
            path.write_text(updated, encoding="utf-8")


def _retarget_paths(value, replacements: list[tuple[str, str]]):
    if isinstance(value, str):
        for old, new in replacements:
            value = value.replace(old, new)
        return value
    if isinstance(value, dict):
        return {key: _retarget_paths(item, replacements) for key, item in value.items()}
    if isinstance(value, list):
        return [_retarget_paths(item, replacements) for item in value]
    return value


def _stamp_iteration_outputs(
    directory: Path,
    iteration: int,
    result: dict,
    site: int | None = None,
    tag: str | None = None,
) -> dict:
    """Append the step suffix to pdb, map, ccp4, png, and density-section names.

    The suffix matches the iteration directory. Paths stored in the omit-map
    result, and the same paths written into logs and scripts, follow the files.
    ``tag`` replaces the step suffix, as in ``_final`` for the last refinement.
    """
    tag = tag or _step_tag(iteration, site)
    renamed: list[tuple[Path, Path]] = []
    for path in list(directory.iterdir()):
        if not path.is_file():
            continue
        if path.suffix.lower() not in _STAMPED_SUFFIXES and path.name != "density_sections.txt":
            continue
        dest = path.with_name(f"{path.stem}{tag}{path.suffix}")
        path.rename(dest)
        renamed.append((path, dest))
    if not renamed:
        return result
    replacements: list[tuple[str, str]] = []
    for old, new in renamed:
        replacements.append((str(old), str(new)))
        replacements.append((old.name, new.name))
    replacements.sort(key=lambda item: len(item[0]), reverse=True)
    _rewrite_mentions(directory, replacements)
    return _retarget_paths(result, replacements)


# Columns of the reconstruction table shown under the viewer.
# kind is int, float, coords, or text. digits is the on-screen precision.
_TABLE_COLUMNS = (
    ("Step", "step", "int", None),
    ("Time", "time", "text", None),
    ("R-factor", "r_factor", "float", 4),
    ("R-free", "r_free", "float", 4),
    ("Added atom", "atom", "text", None),
    ("Coordinates (Å)", "coordinates", "coords", 3),
    ("Distance to reference (Å)", "distance", "float", 2),
    ("Voxel density", "density", "float", 3),
    ("Note", "note", "text", None),
)
_XLSX_STYLE = {
    ("int", None): 2,
    ("float", 4): 3,
    ("float", 2): 4,
    ("float", 3): 5,
}


def _table_value(step: dict, key: str, kind: str):
    if key == "step_label" and not step.get("step_label"):
        value = step.get("step")
        return "" if value is None else str(value)
    if kind == "coords":
        value = step.get(key)
        if not isinstance(value, (list, tuple)) or len(value) != 3:
            return ""
        return ", ".join(f"{float(item):.3f}" for item in value)
    if kind == "text":
        value = step.get(key)
        return "" if value is None else str(value)
    value = step.get(key)
    if value is None:
        return ""
    try:
        number = float(value)
    except (TypeError, ValueError):
        return ""
    if not math.isfinite(number):
        return ""
    if kind == "int":
        return int(number)
    return number


def _csv_cell(value, kind: str, digits: int | None) -> str:
    if value == "":
        return ""
    if kind == "int":
        return str(int(value))
    if kind == "float":
        return f"{float(value):.{digits}f}"
    return str(value)


def _xlsx_column(index: int) -> str:
    letters = ""
    number = index + 1
    while number:
        number, remainder = divmod(number - 1, 26)
        letters = chr(65 + remainder) + letters
    return letters


def _xlsx_cell(column: int, row_number: int, value, kind: str, digits: int | None, *, header: bool) -> str:
    ref = f"{_xlsx_column(column)}{row_number}"
    if header:
        return f'<c r="{ref}" t="inlineStr" s="1"><is><t>{escape(str(value))}</t></is></c>'
    if value == "":
        return ""
    if kind in {"int", "float"}:
        style = _XLSX_STYLE[(kind, digits)]
        return f'<c r="{ref}" s="{style}"><v>{value}</v></c>'
    return f'<c r="{ref}" t="inlineStr" s="0"><is><t>{escape(str(value))}</t></is></c>'


def _table_columns(steps: list[dict]) -> tuple:
    """Step is text when a row names a site or the final refinement, and an integer otherwise."""
    if any(step.get("site") is not None or step.get("step_label") for step in steps):
        return (("Step", "step_label", "text", None),) + _TABLE_COLUMNS[1:]
    return _TABLE_COLUMNS


def _xlsx_sheet(headers: list[str], rows: list[list], columns: tuple) -> str:
    lines = [
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>',
        '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">',
        "<sheetData>",
    ]
    header_cells = "".join(
        _xlsx_cell(index, 1, header, "text", None, header=True)
        for index, header in enumerate(headers)
    )
    lines.append(f'<row r="1">{header_cells}</row>')
    for row_index, row in enumerate(rows, start=2):
        cells = []
        for column, ((_name, _key, kind, digits), value) in enumerate(zip(columns, row)):
            cell = _xlsx_cell(column, row_index, value, kind, digits, header=False)
            if cell:
                cells.append(cell)
        lines.append(f'<row r="{row_index}">{"".join(cells)}</row>')
    lines.append("</sheetData></worksheet>")
    return "".join(lines)


_XLSX_STYLES = """\
<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<styleSheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">
  <numFmts count="2">
    <numFmt numFmtId="164" formatCode="0.0000"/>
    <numFmt numFmtId="165" formatCode="0.000"/>
  </numFmts>
  <fonts count="2">
    <font><sz val="11"/><name val="Calibri"/></font>
    <font><b/><sz val="11"/><name val="Calibri"/></font>
  </fonts>
  <fills count="2">
    <fill><patternFill patternType="none"/></fill>
    <fill><patternFill patternType="gray125"/></fill>
  </fills>
  <borders count="1">
    <border><left/><right/><top/><bottom/><diagonal/></border>
  </borders>
  <cellStyleXfs count="1">
    <xf numFmtId="0" fontId="0" fillId="0" borderId="0"/>
  </cellStyleXfs>
  <cellXfs count="6">
    <xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/>
    <xf numFmtId="0" fontId="1" fillId="0" borderId="0" xfId="0" applyFont="1"/>
    <xf numFmtId="1" fontId="0" fillId="0" borderId="0" xfId="0" applyNumberFormat="1"/>
    <xf numFmtId="164" fontId="0" fillId="0" borderId="0" xfId="0" applyNumberFormat="1"/>
    <xf numFmtId="2" fontId="0" fillId="0" borderId="0" xfId="0" applyNumberFormat="1"/>
    <xf numFmtId="165" fontId="0" fillId="0" borderId="0" xfId="0" applyNumberFormat="1"/>
  </cellXfs>
</styleSheet>
"""


def _write_xlsx(path: Path, headers: list[str], rows: list[list], columns: tuple) -> None:
    """One worksheet whose columns match the reconstruction table."""
    content_types = """\
<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">
  <Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>
  <Default Extension="xml" ContentType="application/xml"/>
  <Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>
  <Override PartName="/xl/worksheets/sheet1.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>
  <Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>
</Types>
"""
    root_rels = """\
<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/>
</Relationships>
"""
    workbook = """\
<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">
  <sheets>
    <sheet name="Reconstruction" sheetId="1" r:id="rId1"/>
  </sheets>
</workbook>
"""
    workbook_rels = """\
<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet1.xml"/>
  <Relationship Id="rId2" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/>
</Relationships>
"""
    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED) as book:
        book.writestr("[Content_Types].xml", content_types)
        book.writestr("_rels/.rels", root_rels)
        book.writestr("xl/workbook.xml", workbook)
        book.writestr("xl/_rels/workbook.xml.rels", workbook_rels)
        book.writestr("xl/styles.xml", _XLSX_STYLES)
        book.writestr("xl/worksheets/sheet1.xml", _xlsx_sheet(headers, rows, columns))


def write_reconstruction_table(directory: Path, stem: str, steps: list[dict]) -> tuple[Path, Path]:
    """Write the finished reconstruction table as CSV and Excel.

    The columns are the ones shown under the viewer. A missing value is a blank
    cell. Numeric Excel cells keep the full value and display the same precision
    as the table. The CSV writes that displayed precision.
    """
    directory.mkdir(parents=True, exist_ok=True)
    columns = _table_columns(steps)
    headers = [name for name, _key, _kind, _digits in columns]
    rows = [
        [_table_value(step, key, kind) for _name, key, kind, _digits in columns]
        for step in steps
    ]
    csv_path = directory / f"{stem}_reconstruction.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(headers)
        for row in rows:
            writer.writerow(
                [
                    _csv_cell(value, kind, digits)
                    for value, (_name, _key, kind, digits) in zip(row, columns)
                ]
            )
    xlsx_path = directory / f"{stem}_reconstruction.xlsx"
    _write_xlsx(xlsx_path, headers, rows, columns)
    return csv_path, xlsx_path


def _reconstruction_plan(cfg: dict) -> list[dict]:
    """Sites that place atoms, main site first.

    One site keeps the original directory and file names. Two sites number
    each step with the site and the step.
    """
    sites = [
        {
            "index": 0,
            "n_atoms": int(cfg["n_atoms"]),
            "density_cutoff": float(cfg.get("density_cutoff", 0.0)),
            "candidate_atoms": cfg.get("candidate_atoms", "missing"),
        }
    ]
    extra = cfg.get("additional_reconstruction")
    if extra:
        sites.append(
            {
                "index": 1,
                "n_atoms": int(extra["n_atoms"]),
                "density_cutoff": float(extra["density_cutoff"]),
                "candidate_atoms": extra.get("candidate_atoms", "missing"),
            }
        )
    return sites


def _peak_clip(result: dict, site: int | None) -> Path:
    """Map clip searched for this site. Site 1 uses the additional-site clip."""
    if site == 1:
        raw = result.get("additional_fragment")
        fragment = Path(raw) if raw else Path()
        if not raw or not fragment.is_file():
            raise FileNotFoundError("The additional-site map clip was not written.")
        return fragment
    fragment = Path(result["fragment"])
    if not fragment.is_file():
        raise FileNotFoundError(f"The omit-map clip was not written: {fragment}")
    return fragment


def _notify_step(report_step, iteration, site: int | None = None) -> None:
    if report_step is None:
        return
    if iteration == "final":
        report_step("final")
        return
    if site is None:
        report_step(iteration)
    else:
        report_step(iteration, site)


def _view_token(kind: str, iteration: int, site: int | None) -> str:
    if site is None:
        return f"{kind}-{iteration}"
    return f"{kind}-{site}-{iteration}"


def run_reconstruct(cfg: dict, emit, pause=None, omit_runner=None, report_step=None, report_row=None) -> dict:
    """Add reference atoms onto omit-map peaks, one atom per iteration."""
    if omit_runner is None:
        from xfel_web.pipelines import run_refinement

        omit_runner = run_refinement

    output_dir = Path(cfg["output_dir"])
    output_dir.mkdir(parents=True, exist_ok=True)
    n_check = int(cfg["n_check_map"])
    reference_path = Path(cfg["files"]["light_pdb"])
    reference = read_pdb_atoms(reference_path)
    if not reference:
        raise ValueError(f"No atoms were found in the reference model {reference_path.name}.")

    working = output_dir / f"{cfg['dark_id']}_working.pdb"
    shutil.copy2(cfg["files"]["dark_pdb"], working)
    if not read_pdb_atoms(working):
        raise ValueError(f"No atoms were found in the omit model {Path(cfg['files']['dark_pdb']).name}.")

    step_cycles = int(cfg.get("refmac_ncyc") or 0)
    initial_cycles = int(cfg.get("initial_refmac_ncyc", step_cycles) or 0)
    final_cycles = int(cfg.get("final_refmac_ncyc") or 0)
    if initial_cycles or step_cycles or final_cycles:
        announcement = (
            f"The initial omit model is refined for {initial_cycles} cycles. "
            f"Each later reconstruction step, including the residual map, uses {step_cycles} cycles. "
        )
        if final_cycles:
            announcement += f"The finished model is then refined for {final_cycles} cycles. "
        announcement += (
            "A new atom is inserted into the refined coordinates, and the next iteration starts from that model."
        )
        emit(announcement)
    link_records = configured_link_records(cfg, emit)
    link_distances_ready = False

    def refresh_link_targets() -> list[str]:
        """Measured site distances for the next refinement, after the first one."""
        nonlocal link_records
        if not (link_distances_ready and cfg.get("update_link_distances") and link_records):
            return []
        link_records, notes = update_site_link_distances(
            link_records, working, site_and_additional_residues(cfg)
        )
        return notes

    if link_records:
        replace_link_records(working, link_records)
        emit(
            f"Replaced the LINK records in the initial omit model {working.name} "
            f"with {_link_count_text(len(link_records))}."
        )

    plan = _reconstruction_plan(cfg)
    dual = len(plan) > 1
    write_reconstruction_inputs(output_dir, cfg)
    added: list[dict] = []
    excluded: set[tuple] = set()
    extras: list[tuple[str, Path]] = []
    steps: list[dict] = []
    result = None
    summaries: list[str] = []
    skip_messages: list[str] = []
    final_dir: Path | None = None
    final_iteration = 0
    final_site: int | None = None

    def finish_step(log, started: float, paused: float, **kwargs) -> None:
        taken = format_duration(max(0.0, time.perf_counter() - started - paused))
        log(f"Step time: {taken}")
        kwargs.setdefault("site", site_index)
        steps.append(_step_row(time=taken, **kwargs))
        _publish_steps(steps, report_row)

    for site_pos, spec in enumerate(plan):
        n_atoms = int(spec["n_atoms"])
        density_cutoff = float(spec["density_cutoff"])
        include_present = spec["candidate_atoms"] == "all"
        site_index = spec["index"] if dual else None
        placed_before = len(added)
        iteration = 0
        stop_reason = ""
        missing = missing_atoms(
            reference, read_pdb_atoms(working), excluded, include_present=include_present
        )
        if include_present:
            counted = (
                f"Heavy atoms in {reference_path.name}: {len(missing)}. "
                "Atoms already in the omit model are eligible. Hydrogens are not candidates."
            )
        else:
            counted = (
                f"Heavy atoms in {reference_path.name} that are absent from the omit model: {len(missing)}. "
                "Hydrogens are not candidates."
            )
        if site_index is not None:
            counted = f"Site {site_index}. {counted}"
        emit(counted)
        if not missing:
            if include_present:
                empty = "The reference model has no heavy atom, so there is nothing to reconstruct."
            else:
                empty = (
                    "The reference model has no heavy atom that is absent from the omit model, "
                    "so there is nothing to reconstruct."
                )
            if not dual:
                raise ValueError(empty)
            emit(f"Site {site_index}. {empty}")
            skip_messages.append(empty)
            summaries.append(f"Site {site_index} added 0 of {n_atoms} atoms. {empty}")
            continue
        if n_atoms > len(missing):
            if include_present:
                warning = (
                    f"Warning: {n_atoms} atoms were requested, and the reference model has only {len(missing)} heavy atoms. "
                    "The run stops when none remain."
                )
            else:
                warning = (
                    f"Warning: {n_atoms} atoms were requested, and only {len(missing)} heavy atoms are missing. "
                    "The run stops when none remain."
                )
            if site_index is not None:
                warning = f"Site {site_index}. {warning}"
            emit(warning)
        if site_index is None:
            emit(
                f"Density cutoff: {density_cutoff:.4f}. "
                "A located peak below this value is treated as noise and stops the run."
            )
        else:
            emit(
                f"Site {site_index}. Density cutoff: {density_cutoff:.4f}. "
                "A located peak below this value is treated as noise and ends reconstruction of this site."
            )

        while len(added) - placed_before < n_atoms:
            check_stopped()
            iteration += 1
            step_started = time.perf_counter()
            paused_seconds = 0.0
            _notify_step(report_step, iteration, site_index)
            iter_dir = _iteration_directory(output_dir, iteration, site_index)
            iter_dir.mkdir(parents=True, exist_ok=True)
            log = _IterationLog(emit, iter_dir / "reconstruction.log")
            snapshot = iter_dir / f"{cfg['dark_id']}_omit.pdb"
            distance_notes = refresh_link_targets()
            _prepare_omit_snapshot(working, snapshot, link_records)
            log("")
            for note in distance_notes:
                log(note)
            if site_index is None:
                log(f"Reconstruction iteration {iteration}: omit model {snapshot.name}, {len(added)} atoms added so far")
            else:
                log(
                    f"Site {site_index}, reconstruction step {iteration}: "
                    f"omit model {snapshot.name}, {len(added)} atoms added so far"
                )
            if link_records:
                log(
                    f"Replaced the LINK records in {snapshot.name} with "
                    f"{_link_count_text(len(link_records))} before refinement."
                )
            # The script is written for every iteration. PyMOL runs only when this
            # step will wait for the 3D viewer, which is a map-check pause.
            checks_map = bool(n_check) and iteration % n_check == 0
            step_cfg = _omit_config(
                cfg,
                snapshot,
                iter_dir,
                added,
                render_png=checks_map and pause is not None,
            )
            _apply_site_link_restraints(step_cfg, link_records, snapshot, log)
            result = _stamp_iteration_outputs(
                iter_dir,
                iteration,
                omit_runner(step_cfg, log),
                site_index,
            )
            link_distances_ready = True
            fragment = _peak_clip(result, site_index)
            r_factor, r_free = read_refmac_rfactors(_refmac_log(iter_dir, step_cfg))

            # Site 1 is searched on the additional-site clip. Every other step uses the main clip.
            peak = locate_peak(
                fragment,
                int(cfg["neighborhood_size"]),
                bool(cfg["spline_seed"]),
                int(cfg["spline_order"]),
            )
            if checks_map:
                if pause is None:
                    log("A map check was requested, but this run cannot pause, so the search continues.")
                else:
                    log("Pausing so the current residual map and refined omit model can be inspected.")
                    marker = None
                    if peak is not None:
                        preview_atoms = missing_atoms(
                            reference,
                            read_pdb_atoms(working),
                            excluded,
                            include_present=include_present,
                        )
                        preview_atom, preview_distance = closest_atom(preview_atoms, peak["voxel_xyz"])
                        marker = _viewer_voxel(peak, preview_atom, preview_distance)
                        if preview_atom is not None and preview_distance is not None:
                            log(
                                f"The closest reference atom ({preview_atom.name}, {_residue_label(preview_atom)}) "
                                f"is {preview_distance:.2f} Å from the voxel."
                            )
                    if site_index is None:
                        caption = (
                            f"Iteration {iteration}. Inspect the residual map and the current omit model, "
                            f"then continue. {len(added)} of {n_atoms} atoms added. {result['caption']}"
                        )
                    else:
                        caption = (
                            f"Site {site_index}, step {iteration}. Inspect the residual map and the current omit model, "
                            f"then continue. {len(added) - placed_before} of {n_atoms} atoms added at this site. "
                            f"{result['caption']}"
                        )
                    shown = _present(
                        result,
                        view_id=_view_token("checkpoint", iteration, site_index),
                        iteration=iteration,
                        checkpoint=True,
                        caption=caption,
                        extras=extras,
                        site=site_index,
                    )
                    if marker is not None and isinstance(shown.get("viewer"), dict):
                        shown["viewer"] = {**shown["viewer"], "voxel": marker}
                    held = time.perf_counter()
                    pause(shown)
                    paused_seconds += time.perf_counter() - held
                    log("Continuing.")

            if peak is None:
                stop_reason = "The clipped difference map has no finite density peak."
                log(f"Stopping: {stop_reason}")
                finish_step(
                    log,
                    step_started,
                    paused_seconds,
                    step=iteration,
                    r_factor=r_factor,
                    r_free=r_free,
                    note=stop_reason,
                )
                break

            xyz = peak["xyz"]
            log(
                f"Peak voxel index {peak['index'][0]} {peak['index'][1]} {peak['index'][2]}, "
                f"density {peak['density']:.4f}, coordinates {_xyz_text(xyz)} Å"
            )
            if cfg["spline_seed"]:
                log(
                    "The spline maximum is on, so those coordinates are the maximum of a "
                    f"spline of order {int(cfg['spline_order'])} inside the "
                    f"{int(cfg['neighborhood_size'])}³ neighborhood. "
                    "The density is the value on the selected voxel."
                )

            header = [
                "# Cross sections of the omit mFo-DFc density through the peak",
                f"# voxel_index {peak['index'][0]} {peak['index'][1]} {peak['index'][2]}",
                f"# voxel_density {peak['density']:.6f}",
                f"# peak_xyz {_xyz_text(xyz)}",
            ]
            action = "stopped"
            placed_atom = ""
            placed_xyz = None
            placed_distance = None
            placed_moved = None
            placed_note = ""
            below_cutoff = peak["density"] < density_cutoff
            if below_cutoff:
                stop_reason = (
                    f"The peak density {peak['density']:.4f} is below the cutoff {density_cutoff:.4f}. "
                    "The peak is treated as noise. The atom was not added."
                )
                header.append("# action not_added")
                log(f"Stopping: {stop_reason}")
                placed_note = (
                    f"Not added. Peak density {peak['density']:.4f} is below the cutoff {density_cutoff:.4f}."
                )
            else:
                candidates = missing_atoms(
                    reference, read_pdb_atoms(working), excluded, include_present=include_present
                )
                atom, distance = closest_atom(candidates, xyz)
            if not below_cutoff and (atom is None or distance is None):
                if include_present:
                    stop_reason = "Every heavy atom in the reference model has already been added."
                else:
                    stop_reason = "The reference model has no heavy atom that is still missing from the omit model."
                header.append("# atom none")
                log(f"Stopping: {stop_reason}")
                placed_note = stop_reason
            elif not below_cutoff:
                header.append(f"# atom {describe_atom(atom)}")
                header.append(f"# distance_A {distance:.4f}")
                kind = "reference" if include_present else "missing"
                log(f"Closest {kind} atom: {describe_atom(atom)}, {distance:.2f} Å from the peak")
                if distance > STOP_DISTANCE_A:
                    stop_reason = (
                        f"{describe_atom(atom)} is {distance:.2f} Å from the peak, farther than "
                        f"{STOP_DISTANCE_A:.0f} Å. The atom was not added."
                    )
                    header.append("# action not_added")
                    log(f"Stopping: {stop_reason}")
                    placed_atom = _atom_table_label(atom)
                    placed_xyz = xyz
                    placed_distance = distance
                    placed_note = f"Not added. Farther than {STOP_DISTANCE_A:.0f} Å from the reference atom."
                else:
                    if distance > WARN_DISTANCE_A:
                        log(
                            f"Warning: {describe_atom(atom)} is {distance:.2f} Å from the peak, "
                            f"farther than {WARN_DISTANCE_A:.0f} Å."
                        )
                    refined_path = iter_dir / f"{cfg['dark_id']}_refined{_step_tag(iteration, site_index)}.pdb"
                    if not refined_path.is_file():
                        raise FileNotFoundError(
                            f"REFMAC did not write {cfg['dark_id']}_refined.pdb in {iter_dir.name}, "
                            "so the atom cannot be inserted into the refined model."
                        )
                    placed = place_record_at(atom.line, xyz)
                    refined_text = refined_path.read_text(encoding="utf-8", errors="replace")
                    working_atoms = read_pdb_atoms(working)
                    already_present = include_present and any(
                        item.identity == atom.identity for item in working_atoms
                    )
                    moved = None
                    if already_present:
                        previous = _identity_positions(refined_text, atom.identity)
                        if not previous:
                            previous = [item.xyz for item in working_atoms if item.identity == atom.identity]
                        moved = _moved_record([math.dist(position, xyz) for position in previous])
                    source_text = (
                        remove_atom_identity(refined_text, atom.identity)
                        if already_present
                        else refined_text
                    )
                    added_text = insert_atom_record(source_text, placed)
                    added_path = iter_dir / _refined_added_name(cfg["dark_id"], atom.name, iteration, site_index)
                    added_path.write_text(added_text, encoding="utf-8")
                    working.write_text(added_text, encoding="utf-8")
                    excluded.add(atom.record_key)
                    added.append(
                        {
                            "name": atom.name,
                            "resname": atom.resname,
                            "chain": atom.chain,
                            "resi": atom.resseq,
                            "alt": atom.alt,
                            "icode": atom.icode,
                            "residue": f"{atom.resseq}{atom.icode.strip()}",
                            "distance": distance,
                            "xyz": list(xyz),
                            "density": peak["density"],
                        }
                    )
                    action = "added"
                    if already_present:
                        identity = _identity_label(atom)
                        moved_text = _moved_text(moved) if moved is not None else "an unknown distance"
                        header.append(
                            f"# action position of an existing atom {identity} has been adjusted"
                        )
                        log(
                            f"The identity {identity} is already in the working model. "
                            f"That atom was moved {moved_text} to the peak coordinates {_xyz_text(xyz)} Å. "
                            f"Next omit model: {added_path.name}."
                        )
                    else:
                        header.append("# action added")
                        log(
                            f"Added {describe_atom(atom)} at the peak coordinates {_xyz_text(xyz)} Å "
                            f"in the refined model. Next omit model: {added_path.name}."
                        )
                    step_name = f"Iteration {iteration}" if site_index is None else f"Site {site_index} step {iteration}"
                    extras.append(
                        (f"{step_name} refined model with {atom.name.strip()}", added_path)
                    )
                    placed_atom = _atom_table_label(atom)
                    placed_xyz = xyz
                    placed_distance = distance
                    placed_moved = moved
                    notes = []
                    if already_present:
                        moved_text = _moved_text(moved) if moved is not None else "an unknown distance"
                        notes.append(
                            f"Position of an existing atom {_identity_label(atom)} has been adjusted by {moved_text}."
                        )
                    if distance > WARN_DISTANCE_A:
                        notes.append(f"Farther than {WARN_DISTANCE_A:.0f} Å from the reference atom.")
                    if cfg["spline_seed"]:
                        notes.append("Coordinates are the spline maximum. Density is the voxel value.")
                    placed_note = " ".join(notes)
            sections = iter_dir / f"density_sections{_step_tag(iteration, site_index)}.txt"
            write_cross_sections(peak["map"], xyz, sections, header=header)
            log(f"Density sections: {sections}")
            section_name = f"Iteration {iteration}" if site_index is None else f"Site {site_index} step {iteration}"
            extras.append((f"{section_name} density sections", sections))
            finish_step(
                log,
                step_started,
                paused_seconds,
                step=iteration,
                r_factor=r_factor,
                r_free=r_free,
                atom=placed_atom,
                coordinates=placed_xyz,
                distance=placed_distance,
                density=peak["density"],
                moved=placed_moved,
                note=placed_note,
            )
            del peak
            if action != "added":
                break

        if len(added) - placed_before == n_atoms:
            check_stopped()
            iteration += 1
            step_started = time.perf_counter()
            _notify_step(report_step, iteration, site_index)
            iter_dir = _iteration_directory(output_dir, iteration, site_index)
            iter_dir.mkdir(parents=True, exist_ok=True)
            log = _IterationLog(emit, iter_dir / "reconstruction.log")
            snapshot = iter_dir / f"{cfg['dark_id']}_omit.pdb"
            distance_notes = refresh_link_targets()
            _prepare_omit_snapshot(working, snapshot, link_records)
            log("")
            for note in distance_notes:
                log(note)
            if site_index is None:
                log(f"Final residual map of the reconstructed model ({len(added)} atoms added)")
            else:
                log(
                    f"Site {site_index}: residual map after {len(added) - placed_before} atoms "
                    "were added at this site"
                )
            if link_records:
                log(
                    f"Replaced the LINK records in {snapshot.name} with "
                    f"{_link_count_text(len(link_records))} before refinement."
                )
            step_cfg = _omit_config(cfg, snapshot, iter_dir, added, render_png=False)
            _apply_site_link_restraints(step_cfg, link_records, snapshot, log)
            result = _stamp_iteration_outputs(
                iter_dir,
                iteration,
                omit_runner(step_cfg, log),
                site_index,
            )
            link_distances_ready = True
            r_factor, r_free = read_refmac_rfactors(_refmac_log(iter_dir, step_cfg))
            finish_step(
                log,
                step_started,
                0.0,
                step=iteration,
                r_factor=r_factor,
                r_free=r_free,
                note="Residual map of the finished model.",
            )
            stop_reason = (
                f"Added all {n_atoms} requested atoms."
                if site_index is None
                else f"Site {site_index} added all {n_atoms} requested atoms."
            )

        placed_here = len(added) - placed_before
        if iteration:
            final_dir = iter_dir
            final_iteration = iteration
            final_site = site_index
            if site_pos + 1 < len(plan):
                carried = iter_dir / f"{cfg['dark_id']}_refined{_step_tag(iteration, site_index)}.pdb"
                if not carried.is_file():
                    raise FileNotFoundError(
                        f"REFMAC did not write {cfg['dark_id']}_refined.pdb in {iter_dir.name}, "
                        "so the next site cannot start from this model."
                    )
                shutil.copy2(carried, working)
                nxt = plan[site_pos + 1]["index"]
                emit(f"Site {nxt} starts from the refined model of site {site_index}.")
        if site_index is None:
            summaries.append(f"{placed_here} of {n_atoms} atoms added. {stop_reason}")
        else:
            summaries.append(f"Site {site_index} added {placed_here} of {n_atoms} atoms. {stop_reason}")

    if result is None:
        if skip_messages:
            raise ValueError(skip_messages[0])
        raise RuntimeError("The reconstruction did not calculate a map.")
    if final_dir is None:
        raise RuntimeError("The reconstruction did not calculate a map.")

    refined = final_dir / f"{cfg['dark_id']}_refined{_step_tag(final_iteration, final_site)}.pdb"
    if not refined.is_file():
        raise FileNotFoundError(
            f"REFMAC did not write {cfg['dark_id']}_refined.pdb in {final_dir.name}, "
            "so the reconstructed model cannot be saved."
        )
    ran_final = False
    if final_cycles > 0:
        check_stopped()
        shutil.copy2(refined, working)
        final_pass = output_dir / "r-final"
        final_pass.mkdir(parents=True, exist_ok=True)
        step_started = time.perf_counter()
        _notify_step(report_step, "final")
        log = _IterationLog(emit, final_pass / "reconstruction.log")
        snapshot = final_pass / f"{cfg['dark_id']}_omit.pdb"
        distance_notes = refresh_link_targets()
        _prepare_omit_snapshot(working, snapshot, link_records)
        log("")
        for note in distance_notes:
            log(note)
        log(
            f"Final refinement of the reconstructed model for {final_cycles} cycles "
            f"({len(added)} atoms added)"
        )
        if link_records:
            log(
                f"Replaced the LINK records in {snapshot.name} with "
                f"{_link_count_text(len(link_records))} before refinement."
            )
        step_cfg = _omit_config(cfg, snapshot, final_pass, added, render_png=False)
        step_cfg["refmac_ncyc"] = final_cycles
        _apply_site_link_restraints(step_cfg, link_records, snapshot, log)
        result = _stamp_iteration_outputs(
            final_pass,
            0,
            omit_runner(step_cfg, log),
            tag="_final",
        )
        link_distances_ready = True
        r_factor, r_free = read_refmac_rfactors(_refmac_log(final_pass, step_cfg))
        finish_step(
            log,
            step_started,
            0.0,
            step=final_iteration,
            r_factor=r_factor,
            r_free=r_free,
            note="Final refinement of the reconstructed model.",
            site=None,
            label="final",
        )
        refined = final_pass / f"{cfg['dark_id']}_refined_final.pdb"
        if not refined.is_file():
            raise FileNotFoundError(
                f"REFMAC did not write {cfg['dark_id']}_refined.pdb in {final_pass.name}, "
                "so the reconstructed model cannot be saved."
            )
        ran_final = True
    reconstructed = output_dir / f"{cfg['dark_id']}_reconstructed_final.pdb"
    shutil.copy2(refined, reconstructed)
    emit(f"Reconstructed model after the final refinement: {reconstructed}")
    extras.append(("Reconstructed model", reconstructed))
    table_csv, table_xlsx = write_reconstruction_table(output_dir, str(cfg["dark_id"]), steps)
    emit(f"Reconstruction table: {table_csv.name} and {table_xlsx.name}")
    extras.append(("Reconstruction table (CSV)", table_csv))
    extras.append(("Reconstruction table (Excel)", table_xlsx))
    if dual:
        detail = " ".join(summaries)
    else:
        detail = f"{len(added)} of {n_atoms} atoms added. {stop_reason}"
    caption = (
        f"Reconstruction of {cfg['dark_id']} against {cfg['light_id']}: "
        f"{detail} "
        f"Each iteration is in {output_dir}. {result['caption']}"
    )
    emit("")
    emit(caption)
    return _present(
        result,
        view_id="final-refinement" if ran_final else _view_token("final", final_iteration, final_site),
        iteration=final_iteration,
        checkpoint=False,
        caption=caption,
        extras=extras,
        steps=steps,
        site=None if ran_final else final_site,
        final_refinement=ran_final,
    )
