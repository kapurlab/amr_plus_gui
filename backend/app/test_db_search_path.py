"""Databases are looked for in every root, and a broken copy never wins.

A site keeps the shared databases and a user may hold one of their own. Until
now whichever root answered _db_root() was the only copy this tool could see, so
a user who had run `setup-databases` stopped seeing the site's.

And nearest-first cannot mean nearest-whatever-its-state: at NCAH on 2026-12-10
k2_viral had been unpacked into the folder named k2_standard_08gb, so hash.k2d
was there at 0.65 GB, kraken2 ran, and almost nothing classified -- which reads
as a sample with nothing in it rather than a broken database.

Run directly:  <conda>/bin/python backend/app/test_db_search_path.py
"""
from __future__ import annotations

import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from app import config as C  # noqa: E402

FAILED = []
GB = 1024 ** 3


def check(label, ok):
    print(("  OK  " if ok else "  FAIL") + "  " + label)
    if not ok:
        FAILED.append(label)


def _kdb(d: Path, gb: float) -> Path:
    d.mkdir(parents=True, exist_ok=True)
    with open(d / "hash.k2d", "wb") as f:
        f.truncate(int(gb * GB))
    return d


def test_prefers_a_usable_copy():
    print("Kraken2: fit to run on beats near")
    with tempfile.TemporaryDirectory() as tmp:
        mine = _kdb(Path(tmp) / "mine" / "kraken2" / "k2_standard_08gb", 0.65)
        site = _kdb(Path(tmp) / "site" / "kraken2" / "k2_standard_08gb", 7)
        check("the 0.65 GB copy is passed over for the whole one",
              C._first_usable_kraken(str(mine), str(site)) == str(site))
        check("with both whole, the first still wins",
              C._first_usable_kraken(str(site), str(site)) == str(site))
        check("only a broken one is still returned, for the checks to explain",
              C._first_usable_kraken(str(mine)) == str(mine))
        check("nothing at all is \"\"",
              C._first_usable_kraken(str(Path(tmp) / "nowhere")) == "")


def test_pluspf_still_beats_the_standard_db():
    print("Kraken2: the richer database still wins inside a root")
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp) / "r"
        pluspf = _kdb(root / "kraken2" / "k2_standard_pluspf", 20)
        std = _kdb(root / "kraken2" / "k2_standard_08gb", 7)
        order = [str(root / "kraken2" / n) for n in ("k2_standard_pluspf", "k2_standard_08gb")]
        check("PlusPF is chosen when both are installed",
              C._first_usable_kraken(*order) == str(pluspf))
        check("and the standard DB when PlusPF is not there",
              C._first_usable_kraken(str(root / "kraken2" / "absent"), str(std)) == str(std))


def test_roots_include_the_write_root():
    print("the roots always include the one downloads are written to")
    check("_DB_ROOT is among _DB_ROOTS",
          any(str(r) == str(C._DB_ROOT) for r in C._DB_ROOTS))
    check("and each root appears once",
          len({str(r) for r in C._DB_ROOTS}) == len(C._DB_ROOTS))


if __name__ == "__main__":
    test_prefers_a_usable_copy()
    test_pluspf_still_beats_the_standard_db()
    test_roots_include_the_write_root()
    print(("\nFAILED: " + ", ".join(FAILED)) if FAILED else "\nAll AMR database search-path checks passed.")
    sys.exit(1 if FAILED else 0)
