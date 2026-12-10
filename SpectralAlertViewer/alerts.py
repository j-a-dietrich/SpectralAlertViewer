"""
Spectral alerts: MS/MS patterns (fragments + neutral losses) linked to a substructure.

Reads and writes the MotifDB JSON format used by MS2LDA 2.0 (`load_motifDB` /
`store_motifDB`), so `spectral_alerts.json` and EvoSub exports stay compatible
with MS2LDA, without depending on it.
"""
import json
import math

import numpy as np
from matchms import Fragments

# Columns MS2LDA's `motifDB2motifs` reads; written with a default so that files saved
# here can be loaded with MS2LDA as well.
MOTIFDB_FIELDS = (
    "charge", "ms2accuracy", "short_annotation", "annotation", "auto_annotation",
    "motif_id", "motifset", "analysis_massspectrometer", "collision_energy",
    "other_information", "scientific_name", "sample_type", "massive_id", "taxon_id",
    "analysis_ionizationsource", "analysis_chromatographyandphase",
    "analysis_polarity", "paper_url", "property",
)
_ARRAY_KEYS = ("frag_mz", "frag_intens", "loss_mz", "loss_intens")
_INTERNAL_KEYS = ("scan", "ms1scan")


def _is_missing(value):
    return value is None or (isinstance(value, float) and math.isnan(value))


def _fragments(mz, intensities):
    mz = np.asarray(mz, dtype=np.float64).reshape(-1)
    if intensities is None:
        intensities = np.ones(len(mz))
    intensities = np.asarray(intensities, dtype=np.float64).reshape(-1)
    order = np.argsort(mz)
    return Fragments(mz=mz[order], intensities=intensities[order])


class SpectralAlert:
    """
    A spectral alert: fragment m/z values, neutral-loss m/z values and metadata.

    Behaves like a matchms spectrum for screening (`.peaks`, `.losses`, `.get`,
    `.set`, `.metadata`); unlike a matchms Spectrum the losses are stored, not
    computed from a precursor m/z. MS2LDA `Mass2Motif` objects can be used
    interchangeably with this class everywhere in SpectralAlertViewer.
    """

    def __init__(self, frag_mz, loss_mz=(), frag_intensities=None, loss_intensities=None, metadata=None):
        self.peaks = _fragments(frag_mz, frag_intensities)
        self.losses = _fragments(loss_mz, loss_intensities)
        self._metadata = dict(metadata or {})

    def get(self, key, default=None):
        return self._metadata.get(key, default)

    def set(self, key, value):
        self._metadata[key] = value
        return self

    @property
    def metadata(self):
        return dict(self._metadata)

    def __repr__(self):
        frags = ", ".join(f"{x:.2f}" for x in self.peaks.mz)
        losses = ", ".join(f"{x:.2f}" for x in self.losses.mz)
        return f"SpectralAlert({self.get('scientific_name')!r}, frags=[{frags}], losses=[{losses}])"


def alert_from_motif(motif, name, smiles=None, motif_id=None, **metadata):
    """
    Build a SpectralAlert from an EvoSub motif (tokens such as "frag@121.07" and
    "loss@46.01"). `name` is the alert name, `smiles` the substructure it stands for.
    """
    frags = sorted(float(token.split("@", 1)[1]) for token in motif if token.startswith("frag@"))
    losses = sorted(float(token.split("@", 1)[1]) for token in motif if token.startswith("loss@"))
    meta = {
        "id": motif_id if motif_id is not None else name,
        "motif_id": motif_id if motif_id is not None else name,
        "charge": 1,
        "ms2accuracy": 0.005,
        "scientific_name": name,
        "annotation": name,
        "short_annotation": smiles,
        "motifset": "EvoSub SpecAlerts",
        "property": "spectral alerts",
    }
    meta.update(metadata)
    return SpectralAlert(frags, losses, metadata=meta)


def load_alerts(path):
    """Load spectral alerts from a MotifDB JSON file (e.g. spectral_alerts.json)."""
    with open(path, "r", encoding="utf-8") as fh:
        motif_db = json.load(fh)

    alerts = []
    for record in motif_db["ms2"]:
        arrays = {}
        for key in _ARRAY_KEYS:
            values = record.get(key, [])
            if not isinstance(values, list):
                values = [values]
            arrays[key] = [v for v in values if not _is_missing(v)]

        metadata = {
            key: (None if _is_missing(value) else value)
            for key, value in record.items()
            if key not in _ARRAY_KEYS and key not in _INTERNAL_KEYS
        }
        metadata.setdefault("id", metadata.get("motif_id"))

        alerts.append(SpectralAlert(
            arrays["frag_mz"], arrays["loss_mz"],
            frag_intensities=arrays["frag_intens"] or None,
            loss_intensities=arrays["loss_intens"] or None,
            metadata=metadata,
        ))
    return alerts


def save_alerts(alerts, path):
    """Save spectral alerts (SpectralAlert or MS2LDA Mass2Motif objects) as MotifDB JSON."""
    records = []
    for scan, alert in enumerate(alerts):
        frag_mz = [float(x) for x in alert.peaks.mz]
        frag_int = [float(x) for x in alert.peaks.intensities]
        losses = alert.losses
        loss_mz = [float(x) for x in losses.mz] if losses is not None else []
        loss_int = [float(x) for x in losses.intensities] if losses is not None else []
        nan_f, nan_l = [math.nan] * len(frag_mz), [math.nan] * len(loss_mz)

        record = {
            "scan": scan,
            "frag_mz": frag_mz + nan_l,
            "frag_intens": frag_int + nan_l,
            "loss_mz": nan_f + loss_mz,
            "loss_intens": nan_f + loss_int,
        }
        metadata = dict(alert.metadata)
        for key in MOTIFDB_FIELDS:
            record[key] = metadata.get(key)
        record["motif_id"] = metadata.get("motif_id", metadata.get("id"))
        record["charge"] = int(metadata.get("charge") or 1)
        record["ms2accuracy"] = float(metadata.get("ms2accuracy") or 0.005)
        record["ms1scan"] = 0
        for key, value in metadata.items():  # extra fields, e.g. matching_score
            if key not in record and key not in ("id", "peak_comments"):
                record[key] = value
        records.append(record)

    motif_db = {"ms1": [{"scan": 0, "ms1scan": 0}], "ms2": records}
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(motif_db, fh, default=_json_default)
    return path


def _json_default(value):
    if isinstance(value, np.generic):
        return value.item()
    if isinstance(value, np.ndarray):
        return value.tolist()
    raise TypeError(f"Cannot store {type(value).__name__} in an alert file")
