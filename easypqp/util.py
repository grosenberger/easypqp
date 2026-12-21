from datetime import datetime
import json
import os
import tempfile
from typing import Union
import click
import pandas as pd


def timestamped_echo(message):
    timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    click.echo(f"{timestamp} - {message}")


def create_json_config(as_bytes: bool = False) -> Union[str, bytes]:
    """
    Create a JSON configuration file for EasyPQP In-silico library generation.
    """
    config = {
        "version": "0.1.5",
        "database": {
            "enzyme": {
                "missed_cleavages": 1,
                "min_len": None,
                "max_len": None,
                "cleave_at": "KR",
                "restrict": "P",
                "c_terminal": None,
                "semi_enzymatic": None,
            },
            "peptide_min_mass": 500.0,
            "peptide_max_mass": 5000.0,
            "static_mods": {"C": 57.0215},
            "variable_mods": {},
            "max_variable_mods": 2,
            "decoy_tag": "rev_",
            "generate_decoys": True,
            "fasta": "",
        },
        "insilico_settings": {
            "precursor_charge": [2, 4],
            "max_fragment_charge": 1,
            "min_transitions": 6,
            "max_transitions": 6,
            "fragmentation_model": "cid",
            "allowed_fragment_types": ["b", "y"],
            "rt_scale": 100.0,
            "unimod_annotation": True,
            "max_delta_unimod": 0.02,
            "enable_unannotated": True,
            "unimod_xml_path": None,
        },
        "dl_feature_generators": {
            "device": "cpu",
            "fine_tune_config": {
                "fine_tune": False,
                "train_data_path": "",
                "batch_size": 256,
                "epochs": 3,
                "learning_rate": 0.001,
                "save_model": True,
            },
            "instrument": "timsTOF",
            "nce": 20.0,
            "batch_size": 64,
        },
        "peptide_chunking": 0,
        "output_file": "./easypqp_insilico_library.tsv",
        "write_report": True,
        "parquet_output": False,
    }

    json_str = json.dumps(config, indent=2)

    if as_bytes:
        return json_str.encode("utf-8")
    else:
        with tempfile.NamedTemporaryFile("w+", suffix=".json", delete=False) as tmp:
            tmp.write(json_str)
            tmp.flush()
            return tmp.name


# ---------------------------------------------------------------------------
# Intermediate PSM/peak table I/O
#
# EasyPQP's convert commands used to exchange their intermediate PSM and peak
# tables exclusively as Python pickles (``.psmpkl`` / ``.peakpkl``).  Pickle
# deserialization can execute arbitrary code, so it is unsuitable for data
# exchange on shared or public infrastructure (issue #167).  The tables are
# now also written and read as Parquet (via pandas/pyarrow), which preserves
# the dtypes and index of these tables exactly.  Pickle remains supported for
# compatibility with existing pipelines and files.
# ---------------------------------------------------------------------------

PARQUET_EXTENSIONS = (".parquet", ".pq")
PICKLE_EXTENSIONS = (".pkl", ".pickle")

#: Recognised suffixes of Parquet intermediate tables, per table kind.
PARQUET_TABLE_SUFFIXES = {
    "psm": (".psms.parquet", ".psm.parquet", ".psmparquet"),
    "peak": (".peaks.parquet", ".peak.parquet", ".peakparquet"),
}
#: Recognised suffixes of pickle intermediate tables, per table kind.
PICKLE_TABLE_SUFFIXES = {
    "psm": (".psmpkl",),
    "peak": (".peakpkl",),
}


def infer_table_format(path, default=None):
    """Return ``"parquet"`` or ``"pickle"`` from a filename, else ``default``."""
    lower = str(path).lower()
    if lower.endswith(PARQUET_EXTENSIONS):
        return "parquet"
    if lower.endswith(PICKLE_EXTENSIONS) or "pkl" in os.path.basename(lower):
        return "pickle"
    return default


def table_filename(run_id, kind, file_format="parquet"):
    """Build the default intermediate filename for a run and table kind."""
    if kind not in ("psm", "peak"):
        raise ValueError(f"Unknown table kind: {kind}")
    if file_format == "pickle":
        return f"{run_id}.{kind}pkl"
    if file_format == "parquet":
        return f"{run_id}.{kind}s.parquet"
    raise ValueError(f"Unknown table format: {file_format}")


def resolve_table_paths(run_id, psmsfile, peaksfile, file_format=None):
    """Resolve output paths and format for a convert command.

    Explicit ``--psms`` / ``--peaks`` paths keep their format as inferred from
    the extension (so ``--psms run.psmpkl`` still writes a pickle); if a path
    has no recognised extension, or is omitted, ``file_format`` is used.  When
    no format is given, Parquet is the default unless an explicit path asks for
    pickle.
    """
    if file_format is None:
        for path in (psmsfile, peaksfile):
            inferred = infer_table_format(path) if path is not None else None
            if inferred is not None:
                file_format = inferred
                break
        if file_format is None:
            file_format = "parquet"
    if psmsfile is None:
        psmsfile = table_filename(run_id, "psm", file_format)
    if peaksfile is None:
        peaksfile = table_filename(run_id, "peak", file_format)
    return psmsfile, peaksfile, file_format


def read_table(path):
    """Read a PSM/peak intermediate table from Parquet or pickle."""
    if infer_table_format(path) == "parquet":
        return pd.read_parquet(path)
    return pd.read_pickle(path)


def write_table(df, path, default_format="parquet"):
    """Write a PSM/peak intermediate table as Parquet or pickle.

    The format follows the path extension; ``default_format`` is used only for
    paths without a recognised extension.  Both formats preserve the index.
    """
    if infer_table_format(path, default_format) == "parquet":
        df.to_parquet(path)
    else:
        df.to_pickle(path)


def classify_table_file(path):
    """Return ``"psm"``, ``"peak"`` or ``None`` for an intermediate filename."""
    name = os.path.basename(str(path)).lower()
    # Normalise the .pq alias so suffix matching below can stay simple.
    normalised = name[:-3] + ".parquet" if name.endswith(".pq") else name
    for kind in ("psm", "peak"):
        if normalised.endswith(PARQUET_TABLE_SUFFIXES[kind]):
            return kind
    for kind in ("psm", "peak"):
        if normalised.endswith(PICKLE_TABLE_SUFFIXES[kind]):
            return kind
    # Legacy rule: the table kind is tagged anywhere in the filename.
    if "psmpkl" in normalised:
        return "psm"
    if "peakpkl" in normalised:
        return "peak"
    return None


def table_base_name(path):
    """Derive the run base name from an intermediate PSM/peak filename."""
    name = os.path.basename(str(path))
    lower = name.lower()
    normalised = name[:-3] + ".parquet" if lower.endswith(".pq") else name
    normalised_lower = normalised.lower()
    for kind in ("psm", "peak"):
        for suffix in PARQUET_TABLE_SUFFIXES[kind] + PICKLE_TABLE_SUFFIXES[kind]:
            if normalised_lower.endswith(suffix):
                return normalised[: -len(suffix)]
    return os.path.splitext(normalised)[0]
