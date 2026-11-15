# Contributing

Thank you for considering a contribution.

## Ground rules (scientific)
1. **No fabricated or hand-entered results.** Every reported number must be produced by code from a manifest-registered file.
2. **Pre-register before analysing.** Any change to an analysis that has produced results needs a dated entry in the amendment log of `docs/final_research_protocol.md`, committed *before* the changed analysis is run. Mark post hoc changes as *post hoc*.
3. **No leakage.** Discovery code must not read replication (CTRP) or clinical (GEO) data. Do not modify the locked signatures. Re-locking requires an amendment.
4. **Synthetic data only in tests.** Label it `SYNTHETIC` and never write it under `data/`.
5. **Do not commit raw data** or any file under restricted terms (e.g. GDSC).

## Development
```bash
uv sync --extra dev --extra workflow    # Python 3.11 + locked versions (uv.lock)
uv run pre-commit install               # lint and whitespace checks before every commit
uv run ruff check .
uv run pytest -v
```
Without uv: `python3.11 -m venv .venv && .venv/bin/pip install -e ".[dev,workflow]"`.
- Use type hints and docstrings. Log, don't print, inside the package.
- Add a test for every bug fix and for new statistical code, ideally against a reference implementation or a planted synthetic signal.
- Figures go through `visualization.save_figure`, which saves PNG and PDF with a provenance footer.

## Pull requests
Describe what changed, which outputs change, and whether the protocol needed an amendment. CI (`.github/workflows/ci.yml`, Python 3.11 and 3.12) must pass.
