"""Build the derived tables from the raw curves. The raw files are only read.

    python scripts/build_tables.py             # everything except the recovered table
    python scripts/build_tables.py --recover   # also the tables deleted on 14 Jan 2022

--recover reads them from the git history, so it needs a full (not shallow) clone.
"""

import argparse
import csv
import re
import subprocess
from pathlib import Path

import numpy as np

from bcm import fit_lambda0, load_curve, xi, xi_spectrum
from bcm._tables import DATA_DIR, read_table
from bcm.bulk import available_curves, logistic, raw_data_dir

ROOT = Path(__file__).resolve().parents[1]
SYSTEMS = {  # name in the deleted files: (first element, second element, shared element)
    "AlGaAs": ("Al", "Ga", "As"),
    "GaAlN": ("Al", "Ga", "N"),
    "GeSn": ("Ge", "Sn", ""),
    "InAlAs": ("Al", "In", "As"),
    "InGaP": ("Ga", "In", "P"),
    "SiGe": ("Si", "Ge", ""),
    "SiSn": ("Si", "Sn", ""),
}


def write(path, header, rows):
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)
    print(f"{path.relative_to(ROOT)}: {len(rows)} rows")


def fits():
    rows = []
    for material, T in available_curves():
        c = load_curve(material, T)
        lam = fit_lambda0(c.mfp, c.alpha)
        rms = np.sqrt(np.mean((logistic(c.mfp, lam) - c.alpha) ** 2))
        rows.append([material, T, c.mesh, f"{lam * 1e9:.2f}", f"{c.median_mfp * 1e9:.2f}",
                     f"{c.kappa_bulk:g}", f"{rms:.4f}",
                     c.path.relative_to(raw_data_dir().parent).as_posix()])
    write(DATA_DIR / "bulk_from_raw_curves.csv",
          ["material", "T_K", "q_mesh", "Lambda0_nm", "median_mfp_nm", "kappa_W_mK",
           "fit_rms", "raw_file"], rows)


def table3_comparison():
    raw = {(r["material"], r["T_K"]): r for r in read_table("bulk_from_raw_curves.csv")}
    rows = []
    for p in read_table("published_tables2_3_bulk.csv"):
        r = raw.get((p["material"], p["T_K"]))
        if r is None:
            continue
        k3, k = float(p["kappa_W_mK"]), float(r["kappa_W_mK"])
        rows.append([p["material"], p["T_K"], p["Lambda0_um"], f"{float(r['Lambda0_nm']) / 1e3:.3f}",
                     p["kappa_W_mK"], r["kappa_W_mK"], f"{100 * (k3 / k - 1):.1f}"])
    write(ROOT / "docs" / "published_vs_raw.csv",
          ["material", "T_K", "Lambda0_um_table2", "Lambda0_um_raw_fit", "kappa_table3_full_bte",
           "kappa_raw_curve", "table3_minus_raw_percent"], rows)


def family(material):
    return "".join(re.findall(r"[A-Z][a-z]?", material))


def closed_form_error():
    lengths = [10e-9, 100e-9, 1e-6]
    errors = {}
    for r in read_table("bulk_from_raw_curves.csv"):
        c = load_curve(r["material"], int(r["T_K"]))
        lam = float(r["Lambda0_nm"]) * 1e-9
        e = [100 * (xi(lam / L) / xi_spectrum(c.mfp, c.alpha, L) - 1) for L in lengths]
        errors.setdefault(family(c.material), []).append(e)
    rows = []
    for name in sorted(errors):
        e = np.array(errors[name])
        rows.append([name, len(e)] + [f"{round(v)}" for j in range(3) for v in (e[:, j].min(), e[:, j].max())])
    write(ROOT / "docs" / "closed_form_error.csv",
          ["system", "curves", "min_10nm", "max_10nm", "min_100nm", "max_100nm", "min_1um",
           "max_1um"], rows)


def formula(system, i):
    a, b, shared = SYSTEMS[system]
    if i in (0, 10):
        return (b if i == 0 else a) + shared
    return f"{a}0.{i}{b}0.{10 - i}{shared}"


def parse_row(line, path):
    if path.endswith("GaAlN_kappa.out"):  # no space between its first two values
        line = re.sub(r"^(\d+) (\d+\.\d{5})(?=\d)", r"\1 \2 ", line)
    values = [float(v) for v in line.split()]
    if len(values) != 12:
        raise ValueError(f"{path}: expected 12 values, got {len(values)}: {line}")
    return int(values[0]), values[1:]


def recovered():
    def table(path, commit):
        text = subprocess.run(["git", "show", f"{commit}^:{path}"], cwd=ROOT, check=True,
                              capture_output=True, text=True).stdout
        return dict(parse_row(s, path) for s in text.splitlines() if s and s[0] != "#")

    def deletion(path):
        out = subprocess.run(["git", "log", "--diff-filter=D", "--format=%h", "-1", "--", path],
                             cwd=ROOT, check=True, capture_output=True, text=True).stdout.strip()
        if not out:
            raise SystemExit(f"{path} is not in this clone's history. Run git fetch --unshallow.")
        return out

    rows, seen = [], {}
    for system in SYSTEMS:
        lp = f"Characteristic-MFP/{system}_Lambda_o.out"
        kp = f"Bulk-Thermal-Conductivity/{system}_kappa.out"
        lam, kap = table(lp, deletion(lp)), table(kp, deletion(kp))
        for T in sorted(lam):
            for i in range(11):
                key = (formula(system, i), T)
                value = (f"{lam[T][i] * 1e9:.2f}", f"{kap[T][i]:g}")
                if key in seen:  # elements and binaries appear in several tables
                    if seen[key] != value:
                        print(f"note: {key} is {seen[key]} in one table and {value} in {system}")
                    continue
                seen[key] = value
                rows.append([*key, *value, system])
    write(DATA_DIR / "bulk_recovered_from_history.csv",
          ["material", "T_K", "Lambda0_nm", "kappa_W_mK", "deleted_table"], rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--recover", action="store_true")
    args = parser.parse_args()
    if args.recover:
        recovered()
    fits()
    read_table.cache_clear()
    table3_comparison()
    closed_form_error()
