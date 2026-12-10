"""spectral_alerts (distributed as SpectralAlertViewer): screen MS/MS spectra against spectral alerts.

The screening functions have no UI dependency; the Streamlit viewer lives in
`spectral_alerts/app.py` (run it with `streamlit run`).
"""
from .alerts import SpectralAlert, alert_from_motif, load_alerts, save_alerts
from .screening import run_matching, screen_spectra, subset_match

__all__ = [
    "SpectralAlert",
    "alert_from_motif",
    "load_alerts",
    "save_alerts",
    "run_matching",
    "screen_spectra",
    "subset_match",
]
