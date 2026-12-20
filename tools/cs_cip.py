"""ChemScript CIP check of Bondpaper's stereo labels (R21-1).

Reads `want.tsv` in a folder (written by `tests_r21_1::dump_cip_cases`
with `R21_CIP=<folder>`: name, SMILES, Bondpaper's labels such as
`S2=R C5=S`) and loads each `<name>.mol` there, the drawing Bondpaper made
of the SMILES with its wedges, with ChemScript, the chemistry library
installed with ChemDraw. ChemScript's `DetectAtomStereoCIP` labels of the
molfile, and of the SMILES itself, are compared with Bondpaper's. It prints
one line per case and the number of differences; exit status 1 when any
case differs.

    py -3.9 -I tools/cs_cip.py <folder> [name ...]

A fourth column, when present, is Bondpaper's own SMILES of the drawing
(Copy As SMILES); ChemScript's labels of it must agree too (as a set of
element and label: the SMILES may list the atoms in another order). An input SMILES
with a hydrogen on a marked lone-pair centre (`C[P@H]c1ccccc1`,
`C[S@H]=O`) is not given to ChemScript, which crashes on the first and
drops the mark of the second; Bondpaper's SMILES, which writes that
hydrogen as an atom, is checked instead (R22-1).

Names given after the folder are expected to differ; they are reported
but not counted.

ChemScript is only imported from its installed folder (CHEMSCRIPT_LIB, or
the default install paths): no ChemDraw window is started, nothing is
installed or registered, and nothing is written.
"""
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cs_check import load_chemscript  # noqa: E402  (beside this script)


# A marked P, As, S, Se or Te written with its hydrogen in the bracket.
HYDROGEN_LONE_PAIR = re.compile(r"\[(P|As|S|Se|Te)@{1,2}H")


def kinds(labels):
    """Labels without atom numbers, sorted: `S2=R C5=S` -> `C=S S=R`."""
    if labels is None:
        return None
    return " ".join(sorted("".join(c for c in x if not c.isdigit()) for x in labels.split()))


def cs_labels(cs, m):
    if m is None:
        return None
    found = m.DetectAtomStereoCIP()
    out = []
    for k, a in enumerate(m.Atoms):
        try:
            v = found[a]
        except Exception:  # atoms without a label are not in the dictionary
            v = ""
        v = (v or "").strip("()")
        if v in ("R", "S", "r", "s"):
            out.append("%s%d=%s" % (a.Element, k + 1, v))
    return " ".join(out)


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    folder = sys.argv[1]
    expected = set(sys.argv[2:])
    cs = load_chemscript()
    bad = 0
    with open(os.path.join(folder, "want.tsv"), encoding="utf-8") as f:
        rows = [line.rstrip("\r\n").split("\t") for line in f if line.strip()]
    for row in rows:
        name, smi, ours = row[:3]
        own = row[3] if len(row) > 3 and row[3] else None
        mol = cs_labels(cs, cs.StructureData.LoadFile(os.path.join(folder, name + ".mol")))
        if HYDROGEN_LONE_PAIR.search(smi):
            raw = "-"
        else:
            raw = cs_labels(cs, cs.StructureData.LoadData(smi, "smiles"))
        mine = cs_labels(cs, cs.StructureData.LoadData(own, "smiles")) if own else "-"
        # (Bondpaper's SMILES may list the atoms in another order.)
        ok = mol == ours and raw in (ours, "-") and (mine == "-" or kinds(mine) == kinds(ours)) and not (raw == "-" and mine == "-")
        verdict = "OK" if ok else ("EXPECTED" if name in expected else "DIFF")
        if verdict == "DIFF":
            bad += 1
        print("%s\t%s\tbondpaper=[%s]\tmol=[%s]\tsmiles=[%s]\town=[%s]\t%s\t%s" % (verdict, name, ours, mol, raw, mine, smi, own or ""))
    print("%d cases, %d differences" % (len(rows), bad))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
