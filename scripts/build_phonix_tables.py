"""Build the Phonix tables from data_all.csv of github.com/phonix-db/phonon_e3nn.

    python scripts/build_phonix_tables.py path/to/data_all.csv

The source file (96 MB, Git LFS) is not in this repository. It is only read.
docs/phonix.md explains the selection.
"""

import argparse
import ast
import csv
import hashlib
import math
import re
from collections import defaultdict

import numpy as np

from bcm import fit_lambda0, lambda0_estimate
from bcm._tables import DATA_DIR
from bcm.bulk import logistic

SOURCE_SHA256 = "2e22c8ae6805ff2dc65a5528a1559958779ce76aa689b053121a0c7ca3dd1b98"
MAX_FORCE_CONSTANT_ERROR = 0.1
MAX_REPEAT_RATIO = 1.5


def reduced(formula):
    parts = [(e, int(n or 1)) for e, n in re.findall(r"([A-Z][a-z]?)(\d*)", formula)]
    divisor = math.gcd(*(n for _, n in parts))
    return "".join(e + (str(n // divisor) if n > divisor else "") for e, n in parts)


def read(path):
    csv.field_size_limit(10**9)
    with open(path, newline="", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            r["mfp"] = np.array(ast.literal_eval(r["mfp"]))
            r["alpha"] = np.array(ast.literal_eval(r["kcumu_norm_mfp"]))
            r["Lambda0"] = fit_lambda0(r["mfp"] * 1e-9, r["alpha"])
            r["kp"] = float(r["kp"])
            yield r


def select(rows):
    """One row per compound, and the number of compounds left out for each reason."""
    groups, left_out = defaultdict(list), defaultdict(int)
    for r in rows:
        groups[r["mp_id"]].append(r)
    kept = []
    for group in groups.values():
        good = [r for r in group
                if max(float(r[k] or "inf") for k in ("fc2_error", "fc3_error"))
                < MAX_FORCE_CONSTANT_ERROR]
        if not good:
            left_out["force constants"] += 1
        elif any(max(v) > MAX_REPEAT_RATIO * min(v)
                 for v in ([r["kp"] for r in good], [r["Lambda0"] for r in good])):
            left_out["repeats disagree"] += 1
        else:
            # The tighter relaxation, and the last one listed if there are several.
            best = [r for r in good if r["relax_type"] == "strict"] or good
            kept.append(best[-1])
    return sorted(kept, key=lambda r: int(r["mp_id"].split("-")[1])), dict(left_out)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("source")
    path = parser.parse_args().source
    with open(path, "rb") as f:
        if hashlib.sha256(f.read()).hexdigest() != SOURCE_SHA256:
            raise SystemExit("This is not the file version that the shipped tables were built from.")
    rows = list(read(path))
    mfp = rows[0]["mfp"]
    assert all(np.array_equal(r["mfp"], mfp) for r in rows)
    kept, left_out = select(rows)
    print(f"{len(rows)} rows, {len({r['mp_id'] for r in rows})} compounds, {len(kept)} kept")
    print("left out:", left_out)

    with open(DATA_DIR / "phonix_300K.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["mp_id", "formula", "space_group", "n_atoms", "cell_volume_A3", "kappa_W_mK",
                    "kappa_coherence_W_mK", "Lambda0_nm", "fit_rms", "below_1nm",
                    "Lambda0_over_estimate"])
        for r in kept:
            n, volume = int(r["natoms_prim"]), float(r["volume"])
            rms = np.sqrt(np.mean((logistic(mfp * 1e-9, r["Lambda0"]) - r["alpha"]) ** 2))
            estimate = lambda0_estimate(r["kp"], volume * 1e-30, n)
            w.writerow([r["mp_id"], reduced(r["formula"]), r["spg_number"], n, f"{volume:.5g}",
                        f"{r['kp']:.5g}", f"{float(r['kc']):.4g}", f"{r['Lambda0'] * 1e9:.5g}",
                        f"{rms:.4f}", f"{r['alpha'][0]:.4f}", f"{r['Lambda0'] / estimate:.3g}"])
    np.savez_compressed(DATA_DIR / "phonix_curves_300K.npz", mfp_nm=mfp,
                        mp_id=np.array([int(r["mp_id"].split("-")[1]) for r in kept]),
                        alpha=np.array([r["alpha"] for r in kept]).round(5).astype("f4"))


if __name__ == "__main__":
    main()
