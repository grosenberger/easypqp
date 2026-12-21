# Changelog

All notable changes to this project will be documented in this file.

## [Unreleased]

### Security and compatibility

- Use Parquet (`.psms.parquet` / `.peaks.parquet`) instead of pickle for the
  intermediate PSM and peak tables written by `convert`, `convertpsm`, and
  `convertsage` and read by `library` (issue #167). Parquet preserves the
  tables' dtypes and index while avoiding pickle code execution on read.
- Keep the legacy `.psmpkl` / `.peakpkl` format available via `--format pickle`
  or explicit pickle output paths, and let `library` read both formats,
  including mixed inputs.

## [0.1.63] - 2026-12-15

### Security and compatibility

- Refresh the Python 3.11 Linux dependency lock, including patched pypdf,
  Pillow, Arrow, Biopython and lxml; enforce security floors in package metadata.
- Update PyProphet and the scientific stack while retaining pandas 2.x
  compatibility and the pyOpenMS <3.6 API guard. Use native peptide strings
  rather than requiring the deprecated OpenMS String wrapper.
- Update the pinned Docker login action.
- Make regression comparisons portable across platforms: ignore SQLite fetch
  order and insignificant float serialization differences, and keep diagnostics
  out of the Sage stdout snapshot. Scientific reference data is unchanged.
- Document that pickle intermediate files must come from trusted sources;
  the Parquet interchange migration remains tracked in issue #167.

### Releases

- Replace independent GitHub/PyPI publication with a single tag-driven workflow:
  validate and test distributions, upload with PyPI Trusted Publishing, verify
  filenames and SHA256 hashes, then publish GitHub with the same files attached.
- Recover partial uploads by checking existing file hashes and uploading only
  missing files. Keep GitHub as a draft until PyPI verification succeeds.
- Explicitly invoke Docker publishing after release synchronization and pass
  the validated version into container builds.

## [0.1.61] - 2026-10-22

### 🐛 Bug Fixes

- *(convert)* Load idXML with pyopenms 3.5 PeptideIdentificationList

### 💼 Other

- *(deps)* Move to numpy 2 and cap pyopenms below 3.6

### ⚙️ Miscellaneous Tasks

- Update CHANGELOG.md

## [0.1.60] - 2026-10-12

### 🚀 Features

- *(library)* Support --no-proteotypic to keep peptides shared between proteins

### 🐛 Bug Fixes

- *(library)* Set Proteotypic to 1 for single-protein peptides in --diannpqp output

### ⚙️ Miscellaneous Tasks

- Update CHANGELOG.md

## [0.1.59] - 2026-03-25

### 🐛 Bug Fixes

- Update default instrument to 'timsTOF' in CLI options and JSON config
- Update CLI options to allow overriding config values for decoy generation and other parameters
- Update rust dependency version to 0.1.8 in pyproject.toml
- Enhance insilico library setup by copying pretrained models and updating configuration paths
- Fix insilico library setup by handling data directory copying and updating config paths for absolute references
- Simplify insilico library setup by removing unnecessary model configuration handling
- Update insilico library command to use absolute paths for config and improve model handling
- Update rust dependency version to 0.1.9 in pyproject.toml
- Update config to disable decoy generation and adjust precursor charge

### 🧪 Testing

- *(insilico)* Update regression baseline for CI environment (Python 3.10)

### ⚙️ Miscellaneous Tasks

- Update CHANGELOG.md

## [0.1.58] - 2026-03-04

### ⚙️ Miscellaneous Tasks

- Update CHANGELOG.md

## [0.1.57] - 2026-03-02

### ⚙️ Miscellaneous Tasks

- Update CHANGELOG.md

## [0.1.56] - 2026-02-20

### 🐛 Bug Fixes

- Update UniMod version in configuration and improve in-silico library generation options
- Update unique precursor calculation and improve output stability in insilico library tests
- Enhance unique precursor calculation and improve output stability in insilico library tests

### ⚙️ Miscellaneous Tasks

- Update CHANGELOG.md

## [0.1.55] - 2026-01-25

### 🚀 Features

- Add decoy tag prefixing for ProteinId and UniprotId in insilico_library
- Enhance insilico_library output file handling with effective resolution from config

### 🐛 Bug Fixes

- Update pythonpublish workflow to use latest actions and improve build process
- Update pythonpublish workflow to recommend using PyPI API token for authentication
- Enhance pythonpublish workflow to support manual tag input and improve repository checkout steps
- Update license format in pyproject.toml
- Filter additional environment-specific warnings in test_convertsage

### ⚙️ Miscellaneous Tasks

- Update CHANGELOG.md

## [0.1.54] - 2025-12-12

### 🚀 Features

- Add Sage PSM and fragment parsers for EasyPQP conversion
- Add Sage input options for library generation
- Enhance SagePSMParser with protein token parsing and unique accessions handling
- Add max delta mass option for UniMod annotation in library generation
- Implement table reading function for TSV and Parquet files in SagePSMParser
- Add mz precision option to SagePSMParser and conversion function
- Add convertsage cli command
- Add DataFrame parsing methods for Sage PSM and fragment data to support streaming
- Add streaming options to convertsage for improved performance with large inputs
- Enhance convert_sage_streaming for improved memory efficiency and processing speed
- Update streaming threshold to 2GB
- Add EasyPQP In-Silico Library Generation command
- Add EasyPQP In-Silico Library Generation command
- Enhance insilico_library options with RT scaling, report generation, Parquet output, and threading support
- Add insilico library generation test and configuration files
- Add matched_fragments and results data files for testing
- Implement optional in-silico library generation with rust backend support
- Add CI workflow for testing across multiple Python versions
- Add concurrency configuration to CI workflow for improved efficiency

### 🐛 Bug Fixes

- Correct documentation for output columns in SagePSMParser
- Handle import for transform_pi0_lambda across PyProphet versions
- Precursor mz calculcation
- Enhance _basename_wo_ext to handle common compression extensions
- Improve logging messages for streaming conversion in convert_sage
- Add missing easypqp_rs dependency in pyproject.toml
- Remove timestamps from convertsage output for deterministic testing
- Enhance output cleaning in _run_convertsage for deterministic testing
- Pyprophet import error
- Update version to 0.1.54 in pyproject.toml
- Update changelog workflow to allow any tag and improve version input description

### 💼 Other

- Parameter transformation function for Click options

### 📚 Documentation

- Update README to reflect support for Sage
- Update README with CLI commands for easypqp
- Add doc for _get_first_existing function to retrieve existing DataFrame columns with optional casting
- Update README to include in-silico library generation command and details
- Add information about standalone portable rust binary in README
- Update README to clarify installation of optional features and in-silico library generation

### 🧪 Testing

- Add test for convertsage functionality with output validation

### ⚙️ Miscellaneous Tasks

- Add requirements.txt for dependency management
- Add changelog generation workflow and update CONTRIBUTING guidelines
- Update pyproject.toml to clarify optional dependencies and remove redundant entries
- Update Dockerfile to use Python 3.11-slim

<!-- generated by git-cliff -->
