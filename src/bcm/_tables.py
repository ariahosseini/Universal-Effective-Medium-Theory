"""Reader for the CSV tables shipped with the package."""

import csv
from functools import cache
from pathlib import Path

DATA_DIR = Path(__file__).resolve().parent / "data"


@cache
def read_table(name):
    with open(DATA_DIR / name, newline="", encoding="utf-8") as f:
        return tuple(csv.DictReader(f))
