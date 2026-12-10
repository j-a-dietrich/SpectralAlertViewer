"""
Screening of MS/MS spectra against spectral alerts (subset matching), without any UI.

Matching rule: an alert matches a spectrum if ALL alert fragments and ALL alert
losses are present in the spectrum, after rounding both sides to `decimals`
(default 2) and allowing `frag_tol` / `loss_tol` (default 0). Intensities are
not used. Spectrum losses are computed by matchms from the precursor m/z.

    from matchms.importing import load_from_mgf
    from SpectralAlertViewer import load_alerts, screen_spectra

    alerts = load_alerts("spectral_alerts.json")
    spectra = list(load_from_mgf("sample.mgf"))
    hits = screen_spectra(alerts, spectra)          # one row per (spectrum, alert) hit
"""
import warnings
from concurrent.futures import ProcessPoolExecutor
from functools import partial

import numpy as np
import pandas as pd

from .matching_utils import all_within_tolerance, find_matches

DECIMALS = 2


def rounded_mz(fragments, decimals=DECIMALS):
    """Rounded m/z array of a matchms Fragments object (empty array if there is none)."""
    if fragments is None:
        return np.array([], dtype=np.float64)
    return np.round(np.asarray(fragments.mz, dtype=np.float64), decimals)


def subset_match(alert, spectrum, decimals=DECIMALS, frag_tol=0.0, loss_tol=0.0):
    """True if all fragments and all losses of `alert` are found in `spectrum`."""
    return (
        all_within_tolerance(rounded_mz(alert.peaks, decimals), rounded_mz(spectrum.peaks, decimals), frag_tol)
        and all_within_tolerance(rounded_mz(alert.losses, decimals), rounded_mz(spectrum.losses, decimals), loss_tol)
    )


def run_matching(alerts, spectra, n_workers=1, frag_tol=0.0, loss_tol=0.0, decimals=DECIMALS, on_fallback=None):
    """
    Returns a list of (spectrum_index, alert_index) pairs, using several processes if
    n_workers > 1 and there are enough spectra for it to pay off.
    """
    alert_arrays = [(rounded_mz(a.peaks, decimals), rounded_mz(a.losses, decimals)) for a in alerts]
    jobs = [(i, rounded_mz(s.peaks, decimals), rounded_mz(s.losses, decimals)) for i, s in enumerate(spectra)]

    worker = partial(find_matches, alerts=alert_arrays, frag_tol=frag_tol, loss_tol=loss_tol)

    if n_workers > 1 and len(jobs) >= 200:
        chunk_size = max(1, -(-len(jobs) // (n_workers * 4)))  # several chunks per worker
        chunks = [jobs[k:k + chunk_size] for k in range(0, len(jobs), chunk_size)]
        try:
            with ProcessPoolExecutor(max_workers=n_workers) as pool:
                results = list(pool.map(worker, chunks))  # order is preserved
            return [hit for chunk_hits in results for hit in chunk_hits]
        except Exception as e:  # e.g. multiprocessing not available in this environment
            message = f"Multi-core screening failed ({e}); falling back to a single core."
            (on_fallback or warnings.warn)(message)

    return worker(jobs)


def alert_smiles(alert):
    """SMILES of the substructure an alert stands for (None if unknown)."""
    smiles = alert.get("short_annotation")
    if smiles:
        return smiles
    auto = alert.get("auto_annotation")
    if isinstance(auto, (list, tuple)) and auto:
        return auto[0]
    return None


def extract_retention_time(spectrum):
    """Retention time in minutes; NaN if unknown."""
    rt = spectrum.get("retention_time")
    if rt:
        return rt / 60.0
    try:
        return spectrum.get("scan_start_time")[0]
    except (TypeError, IndexError):
        return np.nan


HIT_COLUMNS = [
    "spectrum_index", "feature_id", "precursor_mz", "retention_time",
    "alert_index", "alert_id", "alert_name", "alert_smiles", "certainty",
]


def screen_spectra(alerts, spectra, n_workers=1, frag_tol=0.0, loss_tol=0.0,
                   decimals=DECIMALS, annotate=True, on_fallback=None):
    """
    Screen spectra against spectral alerts.

    Returns a DataFrame with one row per (spectrum, alert) hit, ordered by spectrum.
    `certainty` is the alert's library-level `matching_score`, not a per-spectrum
    probability. With annotate=True the spectra get the PINTS prioritization fields
    (category_of_prioritization, prioritized_feature, prioritization_certainty,
    reason_prioritized); unmatched spectra are marked as not prioritized.
    """
    spectra = list(spectra)
    hits = run_matching(alerts, spectra, n_workers, frag_tol, loss_tol, decimals, on_fallback)

    hits_by_spectrum = {}
    for spec_idx, alert_idx in hits:
        hits_by_spectrum.setdefault(spec_idx, []).append(alert_idx)

    rows = []
    for spec_idx in sorted(hits_by_spectrum):
        spectrum = spectra[spec_idx]
        rt = extract_retention_time(spectrum)
        for alert_idx in hits_by_spectrum[spec_idx]:
            alert = alerts[alert_idx]
            rows.append({
                "spectrum_index": spec_idx,
                "feature_id": spectrum.get("feature_id"),
                "precursor_mz": spectrum.get("precursor_mz"),
                "retention_time": rt,
                "alert_index": alert_idx,
                "alert_id": alert.get("motif_id", alert.get("id")),
                "alert_name": alert.get("scientific_name"),
                "alert_smiles": alert_smiles(alert),
                "certainty": alert.get("matching_score"),
            })

    if annotate:
        annotate_spectra(spectra, alerts, hits_by_spectrum)

    return pd.DataFrame(rows, columns=HIT_COLUMNS)


def annotate_spectra(spectra, alerts, hits_by_spectrum):
    """Write the PINTS prioritization fields into the spectrum metadata."""
    for spec_idx, spectrum in enumerate(spectra):
        spectrum.set("category_of_prioritization", "fragmentation-based")
        alert_idxs = hits_by_spectrum.get(spec_idx)
        if not alert_idxs:
            spectrum.set("prioritized_feature", False)
            spectrum.set("prioritization_certainty", None)
            spectrum.set("reason_prioritized", None)
            continue
        first = alerts[alert_idxs[0]]
        spectrum.set("prioritized_feature", True)
        spectrum.set("prioritization_certainty", first.get("matching_score"))
        spectrum.set("reason_prioritized", ",".join(
            str(alerts[a].get("motif_id", alerts[a].get("id"))) for a in alert_idxs
        ))
