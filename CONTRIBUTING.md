# Working on AlphaQChip

- `main` stays green. Work on a branch and open a pull request; the CI check
  (`make check`: ruff, mypy, pytest) must pass before merging.
- Run `make check` locally before pushing (about 30 s on a laptop).
- Never commit secrets, run outputs or environments. API keys belong in the
  shell environment or the macOS Keychain (`docs/databases.md`); `results/`,
  `scratch/`, `.venv/` and `.env` are git-ignored.
- Every number from the shipped configs is TOY / NOT EXPERIMENTAL DATA. Keep
  the provenance and toy-taint rules (`docs/physics_contracts.md`); replacing
  a toy value needs a source (`source_type: literature` + `reference`).
- A new physics model comes with a test against a known result (limit,
  analytic case or published value).
- Status and next steps: `docs/roadmap.md`.
