---
name: spectral-alerts
description: Screen MS/MS (MS2) spectra against Spectral Alerts, fragmentation patterns linked to pesticide and contaminant substructures, with the spectral_alerts Python package (pip name SpectralAlertViewer). Use whenever the user has MS/MS spectra or a peak list (pasted m/z values, MGF, mzML, matchms JSON, Thermo RAW) and pesticides, agrochemicals, residues, food or environmental contaminants, or nontarget/suspect screening are of interest, even if they don't mention "Spectral Alerts", e.g. "does this fragmentation pattern look like a pesticide?". Also use to screen a dataset for any MS/MS pattern (for example one mined with EvoSub). Not for MS1-only data.
---

# Spectral Alerts screening

Source: https://github.com/j-a-dietrich/SpectralAlertViewer (Apache-2.0). The 49 alerts in `spectral_alerts.json` were mined with MS2LDA 2.0. Each is a small set of fragment m/z values, sometimes with neutral losses, linked to a substructure.

A hit is a **prioritization flag for a substructure**. It is not a compound identification, a concentration, or evidence of toxicity.

## What you need

- MS2 fragment m/z values with at least 2 decimals. Unit-resolution data is not suitable.
- The precursor m/z. Without it, alerts that require neutral losses cannot match.
- Positive-mode, singly charged spectra. The alerts are all charge 1+. If the data is negative mode, say the library does not apply.

If precursor or polarity is unknown, ask, or run anyway and state the limitation.

## Setup

Check first whether it is installed (it is in the shared MEDUSA environment):

```bash
python -c "from spectral_alerts import load_alerts"
```

Otherwise:

```bash
git clone https://github.com/j-a-dietrich/SpectralAlertViewer.git
pip install ./SpectralAlertViewer
```

The pip distribution is `SpectralAlertViewer`; the import name is `spectral_alerts`. `pip install -e ./SpectralAlertViewer` works too.

The alerts file is `SpectralAlertViewer/spectral_alerts.json` (in the repository root, next to the package folder).

## Run

```python
from matchms.importing import load_from_mgf      # load_from_mzml / load_from_json for other formats
from spectral_alerts import load_alerts, screen_spectra, subset_match

alerts = load_alerts("SpectralAlertViewer/spectral_alerts.json")
spectra = list(load_from_mgf("sample.mgf"))

hits = screen_spectra(alerts, spectra)            # pandas DataFrame, one row per (spectrum, alert) hit
hits.to_csv("matches.csv", index=False)
```

`hits` columns: `spectrum_index` (list position), `feature_id`, `precursor_mz`, `retention_time` (minutes), `alert_index`, `alert_id`, `alert_name`, `alert_smiles`, `certainty`. `screen_spectra` also writes PINTS prioritization fields into each spectrum's metadata (`prioritized_feature`, `prioritization_certainty`, `reason_prioritized`); export them with `matchms.exporting.save_as_json`. For many spectra pass `n_workers=4`, inside an `if __name__ == "__main__":` block on Windows.

`subset_match(alert, spectrum)` tests a single pair. Each alert has `.peaks.mz` (fragments), `.losses.mz`, and metadata via `.get("scientific_name")`, `.get("short_annotation")` (substructure SMILES) and `.get("matching_score")`.

### Other inputs

- **Pasted peak list:** write it to an MGF file, using the values exactly as given. Never invent intensities or a precursor; if intensities are missing use 1 and say so.

  ```
  BEGIN IONS
  PEPMASS=<precursor m/z>
  CHARGE=1
  <m/z> <intensity>
  END IONS
  ```
- **Thermo RAW:** convert to mzML first with [ThermoRawFileParser](https://github.com/compomics/ThermoRawFileParser).
- **Own patterns** (e.g. from EvoSub): build them with `alert_from_motif(motif, name, smiles)` or `SpectralAlert(frag_mz, loss_mz, metadata=...)`, and store them with `save_alerts(alerts, "my_alerts.json")` (same format, readable by MS2LDA).
- **Interactive viewer** (only if the user wants a GUI): `streamlit run SpectralAlertViewer/spectral_alerts/app.py`, then upload `spectral_alerts.json` and the spectra.
- **No Python packages available:** `scripts/screen_mgf.py` in this skill folder applies the same rule to an MGF file with only numpy: `python scripts/screen_mgf.py sample.mgf --alerts spectral_alerts.json > matches.csv`.

## Matching rule

An alert matches only if **all** its fragments **and all** its losses are present, after rounding both sides to 2 decimals. Intensities are not used.

- Keep the default tolerance of 0. Rounding can split nearly identical masses (e.g. 99.0049 and 99.0051). If a near miss matters, rerun with `screen_spectra(..., frag_tol=0.01, loss_tol=0.01)` and label the extra hits as relaxed matches.
- No noise filter is applied. If a hit rests on very weak peaks (below about 1 % of the base peak, a rule of thumb), say it may be noise.

## Reporting results

For each hit give the alert name, substructure SMILES, matched fragments and losses, and the score. For large files, summarize counts per alert and show the top spectra.

- `matching_score` (column `certainty`) is the library's per-alert value. It is not a probability for this particular spectrum. Flag low-scoring alerts as weak.
- Alert names are substructure classes. Several (e.g. cephalosporins, chlorobenzene) occur in non-pesticides too.
- To propose candidate compounds, use the precursor mass and say that confirmation needs a reference standard or library match (see the `sublibmatching` skill).
- The JSON also has assay-like fields (`nr_ahr`, `sr_p53`, etc.). The repository does not define them, so do not report them as toxicity findings.
- **No match does not mean no pesticide.** Coverage is limited to the substructures in the library, and a single collision energy may not produce every required fragment.
