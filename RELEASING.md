# Releasing ProleTRact

The PyPI package includes the built web app, so every release builds the frontend first.

## One-time setup: PyPI trusted publishing

On pypi.org, open project **proletract** → *Settings* → *Publishing* → *Add a new publisher* → GitHub:

| Field | Value |
|---|---|
| Owner | `Lionward` |
| Repository | `ProleTRact` |
| Workflow | `publish.yml` |
| Environment | `pypi` |

For dry runs, do the same on test.pypi.org with environment `testpypi`. Then create the environments `pypi` and `testpypi` in the GitHub repository settings (*Settings* → *Environments*). Optionally, require a reviewer for `pypi`.

## Each release

1. Set the version in `proletract/__init__.py` (`__version__`). The package version is read from it.
2. In `CHANGELOG.md`, move the entries from `[Unreleased]` to `## [X.Y.Z] - YYYY-MM-DD`, and write `release-notes/vX.Y.Z.md`.
3. Run the tests: `pytest -q` (backend) and `cd proletract/frontend && CI=true npx react-scripts test --watchAll=false`.
4. Optional dry run: in GitHub *Actions* → *publish* → *Run workflow*. This builds the app and the package, tests the wheel on Python 3.10–3.14, and uploads to TestPyPI. Check it with `pip install -i https://test.pypi.org/simple/ --extra-index-url https://pypi.org/simple proletract==X.Y.Z`.
5. Merge to `main`, then tag and push:
   ```bash
   git tag -a vX.Y.Z -m "ProleTRact X.Y.Z"
   git push origin vX.Y.Z
   ```
   The workflow checks that the tag matches `__version__`, builds, tests and publishes to PyPI.
6. Create the GitHub release from the tag, with `release-notes/vX.Y.Z.md` as the description and the files from the workflow's `dist` artifact attached.

## Manual build and upload (without GitHub Actions)

```bash
cd proletract/frontend && npm ci --legacy-peer-deps && GENERATE_SOURCEMAP=false CI=false npm run build && cd ../..
python -m pip install --upgrade build twine
rm -rf dist build && python -m build
twine check dist/*
twine upload --repository testpypi dist/*   # optional dry run
twine upload dist/*                         # needs a PyPI API token (user __token__)
```

Check a built wheel before uploading: install it into a fresh virtual environment, run `proletract --version`, then `proletract` (the app should open on port 8502 without Node.js).
