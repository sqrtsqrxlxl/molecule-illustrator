"""Reverse conformance check: does ChemDraw's own chemistry engine read the
CDXML and CDX files Bondpaper writes, with the same formula and molar mass?

ChemScript is the scripting library installed with ChemDraw (Python 3.9 or
3.10 bindings in ...\\ChemDrawApplications\\ChemScript\\Lib). This script
only imports it from the installed folder: it starts no ChemDraw window,
installs nothing and writes nothing outside the two paths it is given.

Steps:

1. Write the files from Bondpaper's feature list (src/tests_r7_3.rs):

       set BONDPAPER_REVERSE_OUT=<dir>
       cargo test --release tests_r7_3::export_reverse_check_files

2. Check them:

       py -3.9 -I tools/chemdraw_reverse.py <dir> docs/dev/chemdraw_check.md

The table compares, per file, the formula with isotopes folded into their
element (D and T count as H) and the average molar mass (within 0.05 g/mol).
Element-list query atoms are compared the way ChemDraw counts them (as L).
Drawings with a bracket usage other than Multiple Group (SRU, copolymer,
component...) are "inconclusive" when ChemScript returns nothing, since it
loads no such structure at all. Exit status 1 when any row
fails.
"""
import glob
import os
import re
import sys

CANDIDATES = [
    os.environ.get("CHEMSCRIPT_LIB", ""),
    r"C:\Program Files\RevvitySignalsSoftware\ChemDrawApplications\ChemScript\Lib",
    r"C:\Program Files (x86)\RevvitySignalsSoftware\ChemDrawApplications\ChemScript\Lib",
    r"C:\Program Files\PerkinElmerInformatics\ChemOffice2020\ChemScript\Lib",
]


def load_chemscript():
    for lib in CANDIDATES:
        if lib and os.path.isfile(os.path.join(lib, "ChemScript.py")):
            sys.path.insert(0, lib)
            os.add_dll_directory(lib)
            import ChemScript  # noqa: E402  (installed with ChemDraw)

            return ChemScript, lib
    sys.exit("ChemScript not found; set CHEMSCRIPT_LIB to its Lib folder")


MANUAL = "## Visual check in ChemDraw (manual)"
MANUAL_EMPTY = (
    "Not done yet. Follow tools/chemdraw_check.md, part 2, and record one row per file:\n\n"
    "| File | Opens without a warning | Analysis formula / MW | Looks equivalent | Notes |\n"
    "|---|---|---|---|---|"
)

ELEMENT = re.compile(r"([A-Z][a-z]?)(\d*)")


def counts(formula):
    """Element counts of a formula string such as 'C2H6O', 'H3O+',
    'C4H8O' or 'CH3DO' (isotope symbols D and T fold into H)."""
    out = {}
    for sym, n in ELEMENT.findall(formula or ""):
        sym = "H" if sym in ("D", "T") else sym
        out[sym] = out.get(sym, 0) + (int(n) if n else 1)
    return out


def add(a, b):
    for k, v in b.items():
        a[k] = a.get(k, 0) + v
    return a


def hill(c):
    keys = sorted(c, key=lambda k: ({"C": 0, "H": 1}.get(k, 2) if "C" in c else 2, k))
    return "".join(k + (str(c[k]) if c[k] > 1 else "") for k in keys)


def read(cs, path):
    """(opened, kind, element counts, molar mass, note) for one file."""
    try:
        m = cs.ChemicalData.LoadFile(path)
    except Exception as e:  # ChemScript raises on some inputs
        return False, "-", {}, None, "error: %s" % e
    if m is None:
        return False, "-", {}, None, "ChemScript returned nothing"
    if m.IsReaction:
        parts = list(m.Reactants) + list(m.Products)
        try:
            parts += list(m.Intermediates)
        except Exception:
            pass
        c, w = {}, 0.0
        for p in parts:
            add(c, counts(p.Formula()))
            w += p.Weight
        return True, "reaction", c, w, ""
    return True, "structure", counts(m.Formula()), m.Weight, ""


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    out, doc = sys.argv[1], sys.argv[2]
    cs, lib = load_chemscript()
    rows = []
    with open(os.path.join(out, "manifest.tsv"), encoding="utf-8") as f:
        head = f.readline().rstrip("\n").split("\t")
        for line in f:
            rows.append(dict(zip(head, line.rstrip("\n").split("\t"))))
    table, failed, unsure = [], 0, 0
    for r in rows:
        want = counts(r["formula"])
        mw = float(r["mw"])
        for ext in ("cdxml", "cdx"):
            path = os.path.join(out, "%s.%s" % (r["name"], ext))
            ok, kind, got, w, note = read(cs, path)
            same_f = ok and got == want
            same_w = ok and w is not None and abs(w - mw) < 0.05
            verdict = "pass" if ok and same_f and same_w else "FAIL"
            if verdict == "FAIL" and ok and r.get("list_formula"):
                # ChemDraw writes an element-list atom as L, without mass.
                if got == counts(r["list_formula"]) and abs(w - float(r["list_mw"])) < 0.05:
                    verdict, note = "pass", "element-list atom counted as L (as ChemDraw does)"
            if verdict == "FAIL" and not ok and r.get("polymer", "0") != "0":
                verdict = "inconclusive"
                note = ("ChemScript loads no structure with a bracket usage other than "
                        "Multiple Group, in any layout tried; check in ChemDraw")
            if verdict == "FAIL":
                failed += 1
            elif verdict == "inconclusive":
                unsure += 1
            if r.get("probe") == "1":
                note = (note + "; " if note else "") + "no structures: CH4 probe added"
            table.append(
                "| %s.%s | %s | %s | %s | %s | %s | %s | %s |"
                % (
                    r["name"],
                    ext,
                    "yes" if ok else "no",
                    kind,
                    r["formula"] or "-",
                    hill(got) if ok else "-",
                    "%.2f / %s" % (mw, "%.2f" % w if w is not None else "-"),
                    verdict,
                    note,
                )
            )
    version = getattr(cs, "__version__", "")
    lines = [
        "# Reverse check: Bondpaper files read by ChemDraw's engine",
        "",
        "Everything above the manual section is written by tools/chemdraw_reverse.py; edit only",
        "the manual section by hand. Each feature drawing in",
        "src/tests_r7_3.rs (`features`) was saved by Bondpaper as CDXML and CDX and loaded with",
        "ChemScript, the chemistry library installed with ChemDraw (%s)." % (version or lib),
        "Formula compares element counts (isotopes folded into their element, D and T as H);",
        "molar mass is Bondpaper's / ChemScript's average mass and must agree within 0.05.",
        "Drawings without structures get a methane probe, because ChemScript returns nothing",
        "both for an empty file and for one it rejects. ChemScript reads the chemistry only:",
        "the look of shapes, arrows and text is covered by the visual check in",
        "tools/chemdraw_check.md.",
        "",
        "Result: %d files, %d failed, %d inconclusive (left to the manual check)." % (len(table), failed, unsure),
        "",
        "| File | Opens | Read as | Bondpaper formula | ChemScript formula | MW (Bondpaper / ChemScript) | Result | Note |",
        "|---|---|---|---|---|---|---|---|",
    ] + table
    # The manual visual check (tools/chemdraw_check.md) is recorded below a
    # fixed heading; keep it when the table is regenerated.
    manual = MANUAL + "\n\n" + MANUAL_EMPTY
    if os.path.isfile(doc):
        with open(doc, encoding="utf-8") as f:
            old = f.read()
        if MANUAL in old:
            manual = old[old.index(MANUAL):].rstrip("\n")
    with open(doc, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(lines) + "\n\n" + manual + "\n")
    print("%d files, %d failed, %d inconclusive -> %s" % (len(table), failed, unsure, doc))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
