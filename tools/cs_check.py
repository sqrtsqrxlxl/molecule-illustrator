"""ChemScript formula check of a folder of Bondpaper check files (R19-1).

Reads `index.txt` in the folder (written by
`tests_verify17::write_r17_check_index`: file, formula, Copy As HELM, ...,
one row per CDXML file) and loads each listed `.cdxml` and its `.cdx` twin
with ChemScript, the chemistry library installed with ChemDraw. It prints
one line per file with the index formula, ChemScript's formula and the
result, then the number of mismatches. Exit status 1 when any file differs
or cannot be loaded.

    py -3.9 -I tools/cs_check.py <folder>

ChemScript is only imported from its installed folder (CHEMSCRIPT_LIB, or
the default install paths): no ChemDraw window is started, nothing is
installed or registered, and nothing is written.

Formulas are compared as element counts (charges and the order of the
elements ignored).
"""
import os
import re
import sys

CANDIDATES = [
    os.environ.get("CHEMSCRIPT_LIB", ""),
    r"C:\Program Files\RevvitySignalsSoftware\ChemDrawApplications\ChemScript\Lib",
    r"C:\Program Files (x86)\RevvitySignalsSoftware\ChemDrawApplications\ChemScript\Lib",
    r"C:\Program Files\PerkinElmerInformatics\ChemOffice2020\ChemScript\Lib",
]

ELEMENT = re.compile(r"([A-Z][a-z]?)(\d*)")


def load_chemscript():
    for lib in CANDIDATES:
        if lib and os.path.isfile(os.path.join(lib, "ChemScript.py")):
            sys.path.insert(0, lib)
            os.add_dll_directory(lib)
            import ChemScript  # noqa: E402  (installed with ChemDraw)

            return ChemScript
    sys.exit("ChemScript not found; set CHEMSCRIPT_LIB to its Lib folder")


def counts(formula):
    out = {}
    for e, n in ELEMENT.findall(formula or ""):
        out[e] = out.get(e, 0) + (int(n) if n else 1)
    return {e: n for e, n in out.items() if n}


def index_rows(folder):
    rows = []
    with open(os.path.join(folder, "index.txt"), encoding="utf-8") as f:
        for k, line in enumerate(f):
            cells = line.rstrip("\r\n").split("\t")
            if k == 0 or len(cells) < 2:
                continue
            name, formula = cells[0], cells[1].strip()
            if not name.lower().endswith(".cdxml") or formula in ("", "-"):
                continue
            rows.append((name, formula))
    return rows


def chemscript_formula(cs, path):
    try:
        m = cs.ChemicalData.LoadFile(path)
        if m is None:
            return None, "not loaded"
        return m.Formula(), ""
    except Exception as e:  # ChemScript raises its own types
        return None, "error: %s" % e


def main():
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    folder = sys.argv[1]
    rows = index_rows(folder)
    cs = load_chemscript()
    checked = 0
    bad = []
    print("file\tindex\tChemScript\tresult")
    for name, want in rows:
        for path in (name, name[: -len(".cdxml")] + ".cdx"):
            full = os.path.join(folder, path)
            if not os.path.isfile(full):
                continue
            checked += 1
            got, note = chemscript_formula(cs, full)
            ok = got is not None and counts(got) == counts(want)
            print("%s\t%s\t%s\t%s" % (path, want, got if got is not None else "-", "ok" if ok else "MISMATCH " + note))
            if not ok:
                bad.append(path)
    print("%d files checked, %d mismatches" % (checked, len(bad)))
    sys.exit(1 if bad or not checked else 0)


if __name__ == "__main__":
    main()
