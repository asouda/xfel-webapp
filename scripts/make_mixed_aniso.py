#!/usr/bin/env python3
"""
Prepare a model for REFMAC mixed B-factor refinement (REFI BREF MIXED).

Atoms matching any selection get ANISOU records (initialised isotropically
from B, U = B / 8pi^2); all other atoms have their ANISOU records removed.

Selection syntax (wildcards * and ? allowed in every field):

  chain:resname:resnum:atom
      A:OEX:602:MN1     atom MN1 of OEX 602, chain A
      A:GLU:*:*         all atoms of every GLU in chain A
      *:GLU:*:OE2       OE2 of every GLU in every chain
      A:OEX:602         all atoms of OEX 602 in chain A
                        (omitted trailing fields = *)
      A:MG:701:MG       B2:GLU:52A:OE1  (insertion code in resnum)

Usage:
  make_mixed_aniso.py in.pdb 'A:OEX:602:*' '*:GLU:*:OE2' -o out.pdb
  (quote selections containing * so the shell does not expand them)
"""
import argparse
import math
import sys
from fnmatch import fnmatchcase

import gemmi


def parse_selection(s):
    """Return (chain, resname, resnum, atom) patterns, all upper-case."""
    parts = [p.strip() for p in s.strip().upper().split(":")]
    if not 1 <= len(parts) <= 4 or not parts[0]:
        raise ValueError(
            f"cannot parse {s!r}; expected chain:resname:resnum:atom, "
            "e.g. A:OEX:602:MN1")
    parts += ["*"] * (4 - len(parts))
    return tuple(p or "*" for p in parts)


def matches(sel, chain, res, atom):
    c, rn, num, an = sel
    resnum = f"{res.seqid.num}{res.seqid.icode.strip()}"
    return (fnmatchcase(chain.name.upper(), c)
            and fnmatchcase(res.name.upper(), rn)
            and fnmatchcase(resnum.upper(), num)
            and fnmatchcase(atom.name.upper(), an))


def main():
    ap = argparse.ArgumentParser(
        description="Set ANISOU records for selected atoms only "
                    "(for REFMAC 'REFI BREF MIXED').",
        epilog=__doc__.split("Selection syntax")[1].split("Usage:")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input", help="input model (PDB or mmCIF)")
    ap.add_argument("selections", nargs="+", help="atom selections")
    ap.add_argument("-o", "--output",
                    help="output file (default: <input>_mixed.<ext>); "
                         ".cif/.mmcif writes mmCIF, otherwise PDB")
    ap.add_argument("--reset", action="store_true",
                    help="re-initialise selected atoms from B even if they "
                         "already have anisotropic U (default: keep them)")
    args = ap.parse_args()

    try:
        sels = [parse_selection(s) for s in args.selections]
    except ValueError as e:
        sys.exit(f"Error: {e}")

    st = gemmi.read_structure(args.input)
    st.setup_entities()
    hits = [0] * len(sels)
    n_aniso = 0
    zero = gemmi.SMat33f(0, 0, 0, 0, 0, 0)

    for model in st:
        for chain in model:
            for res in chain:
                for atom in res:
                    hit = False
                    for i, sel in enumerate(sels):
                        if matches(sel, chain, res, atom):
                            hits[i] += 1
                            hit = True
                    if hit:
                        if args.reset or not atom.aniso.nonzero():
                            u = atom.b_iso / (8 * math.pi ** 2)
                            atom.aniso = gemmi.SMat33f(u, u, u, 0, 0, 0)
                        n_aniso += 1
                    else:
                        atom.aniso = zero
        break  # first model only (crystal structure)

    for s, sel, n in zip(args.selections, sels, hits):
        flag = "   <-- WARNING: no match" if n == 0 else ""
        print(f"{s:<16} chain={sel[0]} res={sel[1]} num={sel[2]} "
              f"atom={sel[3]}: {n} atoms{flag}")
    print(f"Total anisotropic atoms: {n_aniso}")

    out = args.output
    if not out:
        stem, dot, ext = args.input.rpartition(".")
        out = f"{stem}_mixed.{ext}" if dot else f"{args.input}_mixed.pdb"
    if out.lower().endswith((".cif", ".mmcif")):
        st.make_mmcif_document().write_file(out)
    else:
        st.write_pdb(out)
    print(f"Wrote {out}")


if __name__ == "__main__":
    main()
