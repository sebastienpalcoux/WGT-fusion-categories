"""Reproduce the companion and compare both printed tables with the data.

Run with Python 3.10 or later from any directory. Outputs are regenerated
in a temporary directory. No shell, network or third-party packages.
"""

import csv
import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path


HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "Perfect.tex"


def require(test, what):
    if not test:
        raise ValueError(what)


def reproduce():
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        for name in ("census", "dimensions", "subgroups", "affine", "profiles", "projection"):
            filename = name + ".py"
            shutil.copyfile(HERE / filename, root / filename)
            out = subprocess.check_output(
                [sys.executable, "-E", "-B", "-s", filename], cwd=root,
                text=True, encoding="utf-8")
            require(out == (HERE / (name + ".txt")).read_text(encoding="utf-8"),
                    "Different output for " + filename)
            print("Reproduced", name + ".txt")
        for name in ("census.csv", "types.csv"):
            require((root / name).read_bytes() == (HERE / name).read_bytes(), name)
            print("Reproduced", name)


def load(name):
    with (HERE / name).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def key(row):
    return int(row["rank"]), int(row["dimension"])


def check_data():
    census = load("census.csv")
    counts = Counter(key(row) for row in census)
    require(len(census) == 299 and counts[1, 1] == 1, "Total or rank one")
    require([row["id"] for row in census] == [f"P{i:03}" for i in range(299)],
            "Identifiers")
    labels = {(r["minimal_group"], r["construction"], r["representative"])
              for r in census}
    require(len(labels) == 299, "Duplicate representatives")
    nontrivial = census[1:]
    require(sum(int(row["orbit_size"]) for row in nontrivial) == 486,
            "Wrong number of initial parameters")
    require(sum(int(row["rank"]) > 44 for row in census) == 190,
            "Class count from rank 45")
    require(sum(r["group_theoretical"] == "yes" for r in nontrivial) == 244,
            "Group-theoretical count")
    signs = Counter(row["construction"].split()[-1] for row in nontrivial
                    if key(row) == (74, 115200))
    require(signs == {"+i": 18, "-i": 18}, "Semion signs")
    types = defaultdict(dict)
    for row in load("types.csv"):
        pair = key(row)
        d, m = int(row["simple_dimension"]), int(row["multiplicity"])
        require(m > 0 and d > 0 and d not in types[pair], row)
        types[pair][d] = m
    require(len(types) == 13 and set(types) == set(counts), "Types")
    for (rank, dim), mult in types.items():
        require(mult.get(1) == 1, "Perfection")
        require(sum(mult.values()) == rank, "Rank")
        require(sum(m*d*d for d, m in mult.items()) == dim, "Global dimension")
        require(all(dim % (d*d) == 0 for d in mult), "Formal codegrees")
    print("Verified 299 classes and 13 dimension multisets including Vec")
    return nontrivial, types


def rows(section, heading):
    table = section.split(heading, 1)[1].split(r"\bottomrule", 1)[0]
    for line in table.splitlines():
        if re.match(r"^\d+\s*&", line):
            yield [s.strip().replace(r"\(", "").replace(r"\)", "")
                   for s in line.removesuffix(r"\\").split("&")]


def dimension(expr):
    m = re.fullmatch(r"(?:(\d+)\\cdot)?(\d+)\^2", expr)
    require(m, expr)
    return int(m[1] or 1) * int(m[2])**2


def check_tables(nontrivial, types):
    tex = SOURCE.read_text(encoding="utf-8")
    expected = Counter((key(r), r["minimal_group"], r["construction"].split()[0])
                       for r in nontrivial)
    table = {}
    for r, group, construction, expr, n in rows(tex, "Construction & Dimension"):
        k = (int(r), dimension(expr)), group.replace("_", ""), construction.split()[0]
        require(k not in table, "Repeated classification row")
        table[k] = int(n)
    require(len(table) == 12 and table == expected, "Classification table")
    printed = {}
    for r, expr, degrees in rows(tex, "Rank&Dimension&Simple dimensions"):
        pair = int(r), dimension(expr)
        require(pair not in printed, "Repeated dimension row")
        mult = {}
        for item in degrees.split(","):
            m = re.fullmatch(r"(\d+)(?:\^\{\[(\d+)\]\})?", item)
            require(m and int(m[1]) not in mult, item)
            mult[int(m[1])] = int(m[2] or 1)
        printed[pair] = mult
    require(printed == {k: v for k, v in types.items() if k != (1, 1)},
            "Simple dimensions in Appendix A")
    print("Verified both twelve-row tables in Perfect.tex")


if __name__ == "__main__":
    reproduce()
    check_tables(*check_data())

