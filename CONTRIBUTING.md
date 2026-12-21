## Commit Message Convention

We follow [Conventional Commits](https://www.conventionalcommits.org/):

```
<type>(<scope>): <description>

[optional body]

[optional footer(s)]
```

### Types:
- `feat`: New feature
- `fix`: Bug fix
- `docs`: Documentation changes
- `style`: Code style changes (formatting, etc.)
- `refactor`: Code refactoring
- `perf`: Performance improvements
- `test`: Adding or updating tests
- `chore`: Maintenance tasks

### Examples:
```bash
git commit -m "feat: add support for DuckDB backend"
git commit -m "fix: resolve memory leak in scoring module"
git commit -m "docs: update installation instructions"
git commit -m "chore: update dependencies to latest versions"
```

### Breaking Changes:
```bash
git commit -m "feat!: remove deprecated API endpoints

BREAKING CHANGE: The /v1/score endpoint has been removed.
Use /v2/score instead."
```

## Dependencies and security checks

Use Python 3.11–3.13. Install the package and test tools in a virtual environment:

```bash
python -m pip install ".[all]" pytest pytest-regtest packaging
pytest -q
```

`pyproject.toml` declares supported dependencies and security minimums.
`requirements.txt` locks all extras for the Python 3.11 Linux release environment
(glibc 2.34 or newer); it is not a cross-platform or cross-Python lock file.
PyOpenMS remains below 3.6: its nanobind migration changes enum values and
TSV/decoy API signatures. Do not lift the cap without porting and testing those
commands. Pandas stays on 2.x; current PyProphet pins pandas 2.2.3.
On platforms without PyProphet/XGBoost wheels, installing `[pyprophet]` or `[all]`
also requires their native build toolchains.
To refresh it using [uv](https://docs.astral.sh/uv/):

```bash
uv pip compile pyproject.toml --all-extras --python-version 3.11 \
  --python-platform x86_64-manylinux_2_34 --upgrade -o requirements.txt
python -m pip install pip-audit
pip-audit --strict --no-deps --disable-pip -r requirements.txt
```

Test dependency updates before committing the regenerated lock. CI tests
fresh resolutions on supported Python versions, audits the lock weekly, and
builds both distributions. Dependabot checks Python packages and pinned GitHub
Actions weekly. A clean dependency audit does not replace checking GitHub's
Dependabot, code-scanning, and secret-scanning alerts.

## Releasing to PyPI

Versions come from Git tags through `setuptools-scm`; do not maintain a separate
version in `pyproject.toml`. Source distributions retain their version when
rebuilt without Git. GitHub's automatically generated source archives are not
the supported source distributions; use the `.tar.gz` published on PyPI.

### One-time setup: Trusted Publishing

The release workflow uses PyPI's short-lived GitHub OIDC credentials, not an
account password or a stored API token. Before the first release:

1. In the [PyPI project's Publishing settings](https://pypi.org/manage/project/easypqp/settings/publishing/),
   add a **Trusted Publisher**:
   - Owner: `grosenberger`
   - Repository: `easypqp`
   - Workflow: `pythonpublish.yml`
   - Environment: `pypi`
2. Create the GitHub Actions environment `pypi`. Restrict deployments to version
   tags (for example, tag patterns `0.*` and `v0.*`) and configure required
   reviewers as appropriate. Add a repository tag ruleset to restrict creation,
   updates and deletion of release tags to maintainers.
3. After a successful Trusted Publishing upload, remove the obsolete
   `PYPI_USERNAME` / `PYPI_PASSWORD` repository secrets and revoke the old PyPI
   token. The new workflow never reads these secrets. Attestations are enabled.

Docker publishing still requires `DOCKER_USERNAME` and `DOCKER_PASSWORD`
(use a scoped Docker Hub access token, not an account password).

### Release procedure

1. Wait for CI to pass on the commit being released. Review `CHANGELOG.md`
   and include any desired updates in that commit; automation no longer
   pushes changelog commits directly onto `master`/`main`.
2. Push a new canonical version tag, e.g. `0.1.63` or `v0.1.63`. Do not move
   existing tags or use both spellings for the same version. Push one release
   at a time; GitHub concurrency only retains one pending run.
3. **Release to PyPI and GitHub** audits the lock, builds the exact tag on
   Python 3.11, validates wheel/sdist versions and the packaged UniMod database,
   tests the installed wheel outside the source checkout, and stores the
   distributions for 30 days. It then creates a draft with generated notes.
   Review/edit the notes while approving the `pypi` deployment if required.
   Do not publish the draft manually.
4. The publishing job uploads the validated files using Trusted Publishing,
   waits for PyPI's version API, and verifies every filename and SHA256 hash.
   Only then does the next job attach the **same** wheel/sdist to GitHub and
   publish the draft. Prereleases are inferred from the version, not a checkbox.
5. Docker is explicitly called after the GitHub release succeeds; it does not
   depend on an event emitted by `GITHUB_TOKEN`. Images use the validated
   commit and package version. Prereleases do not update Docker's `latest` tag.

Two services cannot be updated atomically. A PyPI failure leaves GitHub as a
draft; a GitHub failure after upload temporarily leaves PyPI ahead. The workflow
supports safe recovery rather than pretending publication is a transaction.

### Failed or partially completed releases

- Inspect the failure, then use **Re-run failed jobs** on the original run.
  This reuses the original distributions rather than rebuilding them. Already
  uploaded PyPI files are accepted only if their SHA256 hashes match; only
  missing files are uploaded. This also recovers a partially successful PyPI
  upload without `skip-existing` masking conflicts.
- If PyPI verification timed out, retry the failed jobs after PyPI is healthy.
  GitHub stays a draft until all expected files are visible and match.
- If the GitHub job failed, retry it; the PyPI upload is not repeated. Draft
  assets can be reattached before publication. If Docker failed, retry only
  Docker; it does not roll back the Python/GitHub release.
- Manual dispatch requires an explicit existing tag containing this workflow.
  Also select that tag in **Use workflow from** so the tag-only `pypi`
  environment allows deployment. A full new run rebuilds archives, so it may
  correctly reject different bytes for an already uploaded version. Recover
  with the original run/artifacts, not a moved tag or a replacement upload.
- If original artifacts have expired or an uploaded file conflicts, stop and
  investigate. PyPI files cannot be overwritten; normally a new version is
  required. Never delete/recreate releases just to bypass a hash mismatch.

### Catching up after the PyPI account recovery

GitHub releases `0.1.61` and `0.1.62` were published while PyPI uploads failed.
Release a new version containing these updates (next version: `0.1.63`) through
the unified workflow to bring the current releases back into sync. This does
not backfill the historical missing PyPI versions or modify their tags.
Historical backfills require a separate review of their original artifacts.

## Input file trust

Intermediate PSM and peak tables are exchanged as Parquet by default
(`.psms.parquet`, `.peaks.parquet`), which does not execute code on read. The
legacy `.psmpkl`, `.peakpkl`, and `.alignment_pkl` pickle formats remain
supported for compatibility (`--format pickle` or explicit pickle output paths),
but only load them from trusted sources: Python pickle deserialization can
execute arbitrary code, so pickles are not suitable for user uploads or
exchanges on shared/public infrastructure (see
[issue #167](https://github.com/grosenberger/easypqp/issues/167)).
