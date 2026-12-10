"""
Spectral Alerts Viewer (Streamlit UI).

Run with:   streamlit run SpectralAlertViewer/spectral_alerts.py

The screening itself lives in SpectralAlertViewer/screening.py and can be used
without this UI (`from SpectralAlertViewer import load_alerts, screen_spectra`).
"""
import base64
import glob
import os
import shutil
import subprocess
import sys
import tempfile
from io import BytesIO

import numpy as np
import pandas as pd
import streamlit as st
from matplotlib.figure import Figure
from matchms.exporting import save_as_json
from matchms.importing import load_from_json, load_from_mgf, load_from_mzml
from rdkit import Chem
from rdkit.Chem import Draw

try:
    from SpectralAlertViewer.alerts import load_alerts
    from SpectralAlertViewer.screening import alert_smiles, screen_spectra
except ImportError:  # package not installed: import it from the repository folder
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    from SpectralAlertViewer.alerts import load_alerts
    from SpectralAlertViewer.screening import alert_smiles, screen_spectra

FRAG_TOL = 0.0   # m/z tolerance for fragments (after rounding to 2 decimals)
LOSS_TOL = 0.0   # m/z tolerance for neutral losses

st.set_page_config(page_title="Spectral Alerts", layout="wide")
st.title("🧪 Spectral Alerts Viewer")

# ----------------------------------------------------------------------------
# Sidebar: uploads and settings
# ----------------------------------------------------------------------------
st.sidebar.header("Upload Files")
uploaded_alerts = st.sidebar.file_uploader("Upload Spectral Alerts", type=["json"])
uploaded_spectra = st.sidebar.file_uploader(
    "Upload Sample Spectra", type=["mgf", "mzml", "json", "raw"], accept_multiple_files=True
)

st.sidebar.header("Settings")
max_cpu = os.cpu_count() or 1
n_workers = st.sidebar.number_input(
    f"CPU cores for screening (1-{max_cpu})", min_value=1, max_value=max_cpu, value=max_cpu
)
make_plots = st.sidebar.checkbox(
    "Draw spectrum plots (slower with many matches)", value=True
)


# ----------------------------------------------------------------------------
# Loading
# ----------------------------------------------------------------------------

def convert_thermo_raw_to_mzml(uploaded_file):
    """Convert an uploaded Thermo RAW file to mzML and load its spectra."""

    parser = os.environ.get(
        "THERMO_RAW_FILE_PARSER",
        shutil.which("ThermoRawFileParser") or "",
    )

    if not parser:
        raise RuntimeError(
            "ThermoRawFileParser was not found. Install it and set "
            "THERMO_RAW_FILE_PARSER to its executable path."
        )

    with tempfile.TemporaryDirectory() as tmpdir:
        raw_path = os.path.join(tmpdir, "input.raw")

        with open(raw_path, "wb") as raw_file:
            raw_file.write(uploaded_file.getvalue())

        command = [
            parser,
            f"-i={raw_path}",
            f"-o={tmpdir}",
            "-f=1",  # mzML output
            "-m=2",  # no separate metadata file
            "-l=3",  # warnings only
        ]

        result = subprocess.run(
            command,
            capture_output=True,
            text=True,
            timeout=3600,
            check=False,
        )

        if result.returncode != 0:
            raise RuntimeError(
                "ThermoRawFileParser conversion failed: "
                + (result.stderr or result.stdout or "Unknown error")
            )

        mzml_files = glob.glob(os.path.join(tmpdir, "*.mzML"))

        if not mzml_files:
            raise RuntimeError(
                "Conversion completed, but no mzML output file was found."
            )

        # Load the spectra before the temporary directory is removed.
        spectra = load_from_mzml(mzml_files[0])

        return list(spectra)

@st.cache_data(show_spinner="Processing alerts...")
def process_alerts(file):
    with tempfile.NamedTemporaryFile(delete=False, suffix=".json") as tmp:
        tmp.write(file.read())
        tmp.flush()
        path = tmp.name
    return load_alerts(path)


def process_spectra(files):
    spectra = []
    for f in (files if isinstance(files, list) else [files]):
        ext = f.name.lower().split(".")[-1]

        if ext == "raw":
            specs = convert_thermo_raw_to_mzml(f)
        elif ext == "json":
            specs = load_from_json(BytesIO(f.read()))
        elif ext == "mgf":
            with tempfile.NamedTemporaryFile(delete=False, suffix=".mgf") as tmp:
                tmp.write(f.read())
                tmp.flush()
                path = tmp.name
            specs = load_from_mgf(path)
        elif ext == "mzml":
            specs = load_from_mzml(BytesIO(f.read()))
        else:
            continue

        spectra.extend(specs)
    return spectra


# ----------------------------------------------------------------------------
# Helpers for images
# ----------------------------------------------------------------------------
def png_to_data_uri(png_bytes):
    """st.dataframe can show images given as 'data:image/png;base64,...' strings."""
    return "data:image/png;base64," + base64.b64encode(png_bytes).decode("utf-8")


def mol_to_data_uri(smiles, size=(150, 150)):
    mol = Chem.MolFromSmiles(smiles) if smiles else None
    if mol is None:
        return None
    buffered = BytesIO()
    Draw.MolToImage(mol, size=size).save(buffered, format="PNG")
    return png_to_data_uri(buffered.getvalue())


def spectrum_match_uri(sample, alert, tol=FRAG_TOL):
    """
    Mirror plot: sample spectrum on top (red = fragment also in the alert, grey = other),
    alert spectrum at the bottom (blue).
    """
    s_mz, s_int = sample.peaks.mz, sample.peaks.intensities
    a_mz, a_int = alert.peaks.mz, alert.peaks.intensities

    if len(a_mz):
        diffs = np.abs(np.round(s_mz, 2)[:, None] - np.round(a_mz, 2)[None, :])
        matched = (diffs <= tol).any(axis=1)
    else:
        matched = np.zeros(len(s_mz), dtype=bool)

    s_norm = s_int / max(s_int.max(), 1e-12) if len(s_int) else s_int
    a_norm = a_int / max(a_int.max(), 1e-12) if len(a_int) else a_int

    # Figure (not pyplot) so no global state / memory leaks
    fig = Figure(figsize=(3.4, 1.7), dpi=80)
    ax = fig.subplots()
    ax.vlines(s_mz[~matched], 0, s_norm[~matched], color="black", linewidth=1)
    ax.vlines(s_mz[matched], 0, s_norm[matched], color="red", linewidth=1.5)
    #ax.vlines(a_mz, 0, -a_norm, color="steelblue", linewidth=1.5) # makes a mirror plot
    ax.axhline(0, color="black", linewidth=0.5)
    ax.set_yticks([])
    ax.tick_params(axis="x", labelsize=7)
    ax.set_xlabel("m/z", fontsize=7, labelpad=1)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    fig.tight_layout(pad=0.3)

    buf = BytesIO()
    fig.savefig(buf, format="png")
    return png_to_data_uri(buf.getvalue())


# ----------------------------------------------------------------------------
# Screening (logic in SpectralAlertViewer/screening.py)
# ----------------------------------------------------------------------------
def screen(query_spectra, ref_spectra, n_workers, make_plots):
    hits = screen_spectra(
        query_spectra, ref_spectra, n_workers=n_workers,
        frag_tol=FRAG_TOL, loss_tol=LOSS_TOL, annotate=True, on_fallback=st.warning,
    )

    # Pure data (goes into the csv) and images (display only) are kept apart
    table = pd.DataFrame({
        "Sample spec ID": hits["spectrum_index"],
        "Sample Precursor": hits["precursor_mz"],
        "Retention Time": hits["retention_time"],
        "Certainty": hits["certainty"],
        "Alert Name": hits["alert_name"],
    })

    structures = [mol_to_data_uri(alert_smiles(a)) for a in query_spectra]  # once per alert
    image_df = pd.DataFrame([
        {
            "Alert Structure": structures[a],
            "Spectrum Match": spectrum_match_uri(ref_spectra[s], query_spectra[a]) if make_plots else None,
        }
        for s, a in zip(hits["spectrum_index"], hits["alert_index"])
    ], columns=["Alert Structure", "Spectrum Match"])

    with tempfile.TemporaryDirectory() as tmpdir:
        path = os.path.join(tmpdir, "prioritized.json")
        save_as_json(ref_spectra, path)
        with open(path) as fh:
            json_data = fh.read()

    return {"table": table, "images": image_df, "json": json_data}


# ----------------------------------------------------------------------------
# Main
# ----------------------------------------------------------------------------
if uploaded_alerts and uploaded_spectra:
    # Streamlit re-runs this whole script on every widget interaction. The expensive part is
    # therefore stored in session_state and only recomputed when the inputs change.
    run_key = (
        uploaded_alerts.name, uploaded_alerts.size,
        tuple((f.name, f.size) for f in uploaded_spectra),
        make_plots,
    )
    if st.session_state.get("run_key") != run_key:
        with st.spinner(f"Loading and screening (using up to {n_workers} core(s))..."):
            query_spectra = process_alerts(uploaded_alerts)
            ref_spectra = process_spectra(uploaded_spectra)
            st.session_state["results"] = screen(query_spectra, ref_spectra, n_workers, make_plots)
            st.session_state["run_key"] = run_key

    res = st.session_state["results"]
    table, images = res["table"], res["images"]

    st.subheader("📊 Matches Found")

    if table.empty:
        st.info("No matches found.")
    else:
        st.markdown("### 🔍 Filter Results")
        search = st.text_input("Alert Name contains", "")  # instant now: nothing is recomputed

        full = table.join(images)  # same index -> aligned row by row
        if search:
            full = full[full["Alert Name"].str.contains(search, case=False, na=False, regex=False)]

        # Click a column header to sort. The magnifier icon in the table toolbar searches all columns.
        st.dataframe(
            full,
            hide_index=True,
            use_container_width=True,
            row_height=110,
            column_config={
                "Alert Structure": st.column_config.ImageColumn("Alert Structure"),
                "Spectrum Match": st.column_config.ImageColumn(
                    "Spectrum Match", help="Top: sample (red = fragments found in the alert). Bottom: alert (blue)."
                ),
                "Sample Precursor": st.column_config.NumberColumn(format="%.4f"),
                "Retention Time": st.column_config.NumberColumn(format="%.2f"),
            },
        )

        # csv: only the data columns, no images (all matches, independent of the filter)
        st.download_button(
            "⬇️ Download csv table",
            table.to_csv(index=False).encode("utf-8"),
            "spectral_matches.csv",
            "text/csv",
        )

    st.download_button(
        "🔽 Download JSON (PINTS24 format)",
        res["json"],
        "prioritized_results_pints24.json",
        "application/json",
    )

else:
    st.info("Please upload spectral alerts and sample data to begin with nontarget screening.")
