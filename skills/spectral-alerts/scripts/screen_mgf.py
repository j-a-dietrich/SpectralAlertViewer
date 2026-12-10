"""Screen an MGF file against spectral alerts with numpy only (fallback when the
spectral_alerts package (pip: SpectralAlertViewer) cannot be installed). Same rule as the package: all
alert fragments and losses must be present after rounding both sides to 2 decimals.

usage: python screen_mgf.py sample.mgf --alerts spectral_alerts.json [--tol 0.0] > matches.csv
"""
import argparse
import csv
import json
import sys

import numpy as np


def read_mgf(path):
    spec = None
    for line in open(path, encoding="utf-8", errors="replace"):
        line = line.strip()
        if line == "BEGIN IONS":
            spec = {"meta": {}, "peaks": []}
        elif line == "END IONS":
            yield spec
            spec = None
        elif spec is None or not line:
            continue
        elif "=" in line:
            k, v = line.split("=", 1)
            spec["meta"][k.upper()] = v
        else:
            p = line.split()
            spec["peaks"].append((float(p[0]), float(p[1]) if len(p) > 1 else 1.0))


def values(xs):
    a = np.array(xs if isinstance(xs, list) else [xs], dtype=float)
    return np.round(a[~np.isnan(a)], 2)


def contained(need, have, tol):
    return all(np.any(np.abs(have - x) <= tol + 1e-9) for x in need)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("spectra", help="MGF file")
    ap.add_argument("--alerts", default="spectral_alerts.json")
    ap.add_argument("--tol", type=float, default=0.0, help="0 = repository behaviour")
    args = ap.parse_args()

    alerts = json.load(open(args.alerts, encoding="utf-8"))["ms2"]
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["spectrum", "title", "precursor_mz", "alert", "motif_id", "score",
                  "substructure_smiles", "fragments", "losses", "min_rel_intensity"])
    n = no_precursor = 0
    for i, s in enumerate(read_mgf(args.spectra)):
        n += 1
        meta = s["meta"]
        prec = float((meta.get("PRECURSOR_MZ") or meta.get("PEPMASS") or "0").split()[0])
        no_precursor += not prec
        if not s["peaks"]:
            continue
        mz, inten = np.array(s["peaks"], dtype=float).T
        frags = np.round(mz, 2)
        losses = prec - mz
        losses = np.round(losses[(losses >= 0) & (losses <= prec)], 2) if prec else np.array([])
        for a in alerts:
            f, l = values(a["frag_mz"]), values(a["loss_mz"])
            if contained(f, frags, args.tol) and contained(l, losses, args.tol):
                rel = [inten[np.abs(frags - x) <= args.tol + 1e-9].max() / max(inten.max(), 1e-12) for x in f]
                out.writerow([i, meta.get("COMPOUND_NAME") or meta.get("TITLE", ""), prec or "",
                              a["scientific_name"], a["motif_id"], a.get("matching_score"),
                              a["short_annotation"], " ".join(map(str, f)), " ".join(map(str, l)),
                              f"{min(rel, default=0):.3f}"])
    print(f"screened {n} spectra; {no_precursor} without precursor m/z", file=sys.stderr)


if __name__ == "__main__":
    main()
