import os
import subprocess
import shutil
import sys

import pandas as pd
import re

DATA_FOLDER = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


def _run_cmdline(cmdline):
    try:
        result = subprocess.run(
            cmdline, shell=True, check=True, capture_output=True, text=True,
        )
        # Native-library and platform warnings are diagnostics, not CLI output.
        # Keep them visible without baking local paths into the snapshot.
        if result.stderr:
            print(result.stderr, file=sys.stderr)
        return result.stdout
    except subprocess.CalledProcessError as error:
        print(error.stdout or "", error.stderr or "", file=sys.stderr)
        raise


def _run_convertsage(temp_folder, regtest):
    os.chdir(temp_folder)

    # Copy test files to temp directory
    shutil.copy(os.path.join(DATA_FOLDER, "results.sage.tsv"), temp_folder)
    shutil.copy(os.path.join(DATA_FOLDER, "matched_fragments.sage.tsv"), temp_folder)

    cmdline = (
        "easypqp convertsage --sage_psm results.sage.tsv "
        "--sage_fragments matched_fragments.sage.tsv"
    )

    out = _run_cmdline(cmdline)
    # Strip leading timestamps of the form 'YYYY-MM-DD HH:MM:SS - ' and
    # filter out pyopenms environment warnings which are non-deterministic
    cleaned_lines = []
    for line in out.splitlines():
        line = re.sub(r"^\d{4}-\d{2}-\d{2} \d{2}:\d{2}:\d{2} - ", "", line)
        # Remove pyopenms/openms data-path warnings which leak local site-packages paths
        if re.search(r"pyopenms", line, flags=re.IGNORECASE) or re.search(
            r"OPENMS_DATA_PATH", line
        ):
            continue
        # Remove pandas/bottleneck version warnings which are environment-specific
        if re.search(
            r"Pandas requires version", line, flags=re.IGNORECASE
        ) or re.search(r"bottleneck", line, flags=re.IGNORECASE):
            continue
        # Remove any raw warnings.warn(...) lines that may appear in some envs
        if "warnings.warn" in line:
            continue
        cleaned_lines.append(line)
    cleaned = "\n".join(cleaned_lines)
    print(cleaned, file=regtest)

    # Expect parquet output files for run 'LQSRPAAPPAPGPGQLTLR' by default
    run_stem = "LQSRPAAPPAPGPGQLTLR"
    psms_parquet = f"{run_stem}.psms.parquet"
    peaks_parquet = f"{run_stem}.peaks.parquet"

    assert os.path.exists(psms_parquet), f"Missing expected output {psms_parquet}"
    assert os.path.exists(peaks_parquet), f"Missing expected output {peaks_parquet}"

    # Verify parquet tables load and contain expected columns
    psms = pd.read_parquet(psms_parquet)
    peaks = pd.read_parquet(peaks_parquet)

    assert not psms.empty, "PSM parquet table is empty"
    assert not peaks.empty, "Peak parquet table is empty"

    # Basic schema checks
    assert "run_id" in psms.columns
    assert "scan_id" in psms.columns
    assert "run_id" in peaks.columns
    assert "product_mz" in peaks.columns or "fragment" in peaks.columns


def test_convertsage(tmpdir, regtest):
    _run_convertsage(tmpdir.strpath, regtest)


def test_convertsage_pickle_compatibility(tmpdir):
    """--format pickle still writes the legacy .psmpkl/.peakpkl files."""
    temp_folder = tmpdir.strpath
    os.chdir(temp_folder)
    shutil.copy(os.path.join(DATA_FOLDER, "results.sage.tsv"), temp_folder)
    shutil.copy(os.path.join(DATA_FOLDER, "matched_fragments.sage.tsv"), temp_folder)

    _run_cmdline(
        "easypqp convertsage --sage_psm results.sage.tsv "
        "--sage_fragments matched_fragments.sage.tsv --format pickle"
    )

    run_stem = "LQSRPAAPPAPGPGQLTLR"
    psmpkl = f"{run_stem}.psmpkl"
    peakpkl = f"{run_stem}.peakpkl"
    assert os.path.exists(psmpkl), f"Missing expected output {psmpkl}"
    assert os.path.exists(peakpkl), f"Missing expected output {peakpkl}"
    assert not pd.read_pickle(psmpkl).empty
    assert not pd.read_pickle(peakpkl).empty
