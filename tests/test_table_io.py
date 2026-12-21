import os
import subprocess

import pandas as pd
import pytest

from easypqp.util import (
    classify_table_file,
    read_table,
    resolve_table_paths,
    table_base_name,
    table_filename,
    write_table,
)

DATA_FOLDER = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


@pytest.mark.parametrize(
    "path,kind",
    [
        ("run.psmpkl", "psm"),
        ("run.peakpkl", "peak"),
        ("run.psms.parquet", "psm"),
        ("run.psm.parquet", "psm"),
        ("run.peaks.parquet", "peak"),
        ("run.peak.parquet", "peak"),
        ("dir/run.psms.pq", "psm"),
        ("dir/run.peaks.pq", "peak"),
        ("something.psmpkl.other", "psm"),
        ("something.else", None),
    ],
)
def test_classify_table_file(path, kind):
    assert classify_table_file(path) == kind


@pytest.mark.parametrize(
    "path,base",
    [
        ("run.psmpkl", "run"),
        ("run.peakpkl", "run"),
        ("run.psms.parquet", "run"),
        ("run.psm.parquet", "run"),
        ("run.peaks.parquet", "run"),
        ("dir/run.peak.parquet", "run"),
        ("run.peaks.pq", "run"),
    ],
)
def test_table_base_name(path, base):
    assert table_base_name(path) == base


def test_resolve_table_paths_default_and_legacy():
    assert resolve_table_paths("run", None, None) == (
        "run.psms.parquet",
        "run.peaks.parquet",
        "parquet",
    )
    assert resolve_table_paths("run", None, None, "pickle") == (
        "run.psmpkl",
        "run.peakpkl",
        "pickle",
    )
    # Explicit legacy paths imply pickle even without --format.
    assert resolve_table_paths("run", "run.psmpkl", None) == (
        "run.psmpkl",
        "run.peakpkl",
        "pickle",
    )
    assert table_filename("run", "psm", "pickle") == "run.psmpkl"
    assert table_filename("run", "peak", "parquet") == "run.peaks.parquet"


def test_parquet_pickle_roundtrip(tmpdir):
    frame = pd.DataFrame(
        {
            "int_col": [1, 2, 3],
            "float_col": [0.5, 1.5, 2.5],
            "str_col": ["a", "b", "c"],
            "bool_col": [True, False, True],
        },
        index=[10, 11, 12],
    )
    pickle_path = tmpdir.join("table.psmpkl").strpath
    parquet_path = tmpdir.join("table.psms.parquet").strpath
    write_table(frame, pickle_path, default_format="parquet")
    assert os.path.exists(pickle_path)
    write_table(frame, parquet_path, default_format="pickle")
    assert os.path.exists(parquet_path)
    pd.testing.assert_frame_equal(read_table(pickle_path), frame)
    pd.testing.assert_frame_equal(read_table(parquet_path), frame)


def test_library_accepts_parquet_inputs(tmpdir):
    """Library reads .psms.parquet/.peaks.parquet natively."""
    os.chdir(tmpdir.strpath)
    psms = pd.read_pickle(os.path.join(DATA_FOLDER, "HepG2_rep1_small.psmpkl"))
    peaks = pd.read_pickle(os.path.join(DATA_FOLDER, "HepG2_rep1_small.peakpkl"))
    psms.to_parquet("HepG2_rep1_small.psms.parquet")
    peaks.to_parquet("HepG2_rep1_small.peaks.parquet")

    outfile = "parquet_input.tsv"
    subprocess.check_call(
        [
            "easypqp",
            "library",
            "--out",
            outfile,
            "--nofdr",
            "--perform_rt_calibration",
            "False",
            "--diannpqp",
            "HepG2_rep1_small.psms.parquet",
            "HepG2_rep1_small.peaks.parquet",
        ]
    )
    df = pd.read_csv(outfile, sep="\t")
    assert not df.empty
    assert {"PrecursorMz", "ProductMz", "FragmentType"}.issubset(df.columns)
