# Working on hicstuff

The instructions for coding agents, here and nowhere else (CONVENTIONS.md
§ 21): Copilot and Claude Code read this file. Do not add a `CLAUDE.md`, which
would switch Claude Code off reading it; a personal one holding the line
`@AGENTS.md` is ignored by git.

hicstuff generates and handles Hi-C data: from reads to pairs and contact
matrices (`hicstuff pipeline`), and the commands that work on them. Read
[README.md](README.md) and the [documentation](https://koszullab.github.io/hicstuff/)
first; the project's conventions are
[koszullab/.github's CONVENTIONS.md](https://github.com/koszullab/.github/blob/main/CONVENTIONS.md).

## Commands

```bash
uv sync                                         # the environment
uv run pytest                                   # the tests, with coverage
uv run ruff check . && uv run ruff format .     # lint and format
uv run ty check src                             # types
uv run pre-commit install                       # the hooks
uv run --only-group docs zensical serve         # the documentation, at http://localhost:8000
uv run bump-my-version bump minor               # a release (docs/contributing.md)
```

The tests that need bowtie2, bwa, minimap2, samtools or bgzip skip without
them; on Debian or Ubuntu, `sudo apt-get install bowtie2 bwa minimap2
samtools tabix` runs them all (CI does).

## Layout

```text
src/hicstuff/                the package: cli.py, the command line; pipeline.py, hicstuff pipeline;
                             io.py, digest.py, filter.py, distance_law.py, stats.py, …
src/hicstuff/report.py       hicstuff report: the report of a run, its numbers; templates/report.html.j2, its page
src/hicstuff/_report/        chromokit's report kit: never edited (chromokit sync replaces it)
tests/                       pytest; synthetic.py builds synthetic libraries for the tests
test_data/                   the test data: its name and its files' paths stay (others fetch them)
docs/                        the site's pages; docs/cli.md is the command line's reference
```

## Rules

- **A pull request is reviewed as a whole, and tested at its head**: the
  maintainer squash-merges it. A review says how the whole change affects the
  package: its behaviour, outputs, command line, Python API and docs. This
  applies to the brief given to an independent reviewer too.
- **A change a user can notice carries its changelog entry**, under
  `## Unreleased` in `docs/changelog.md`.
- **Every commit is a Conventional Commit:** `type(scope): summary`, and a body
  that says why.
- **Coverage stays at 80 %**, overall and on the lines a pull request changes:
  `uv run diff-cover coverage.xml --compare-branch=origin/master --fail-under=80`.
- **The command line is tested in-process**, with click's `CliRunner`; a
  subprocess is for third-party programs only (the aligners, samtools).
- **Diagnostics go through logging** (`logging.getLogger("hicstuff")`),
  never `print`.
- **Nothing a user calls is renamed** (commands, options, output files,
  modules): an alias is added instead, as `--matfmt` is `--matrix`'s.
- **The pipeline's log is interface** (CONVENTIONS.md § 11): its name,
  `<prefix>.hicstuff_<date>.log`, its header's keys, and the lines
  `hicstuff stats` reads change only with a changelog entry. Only
  `hicstuff pipeline` writes a log file; the other commands log to stderr.
- **The report is interface** (CONVENTIONS.md § 12, § 18): its files' names,
  the keys and units of `report.txt`, and its MultiQC id and columns, under
  `hicstuff.report.FORMAT_VERSION`, which a key, a column or a unit that
  changes or goes raises. `docs/formats.md` documents every key. The report
  reads what a run wrote, and never runs it again.
- **A dependency's floor** in `pyproject.toml` is the oldest version CI's
  `bounds` job passes with, and its comment says why.
- **chromokit's files are never edited**: `overrides/`,
  `docs/stylesheets/chromokit.css`, `docs/javascripts/chromokit.js` and
  `src/hicstuff/_report/`, which `chromokit.json` lists and `npx
  github:js2264/chromokit check` verifies. The template's files take their
  changes from `uvx copier update`.

## Procedures

- **Adding a command:** its code, its tests (in-process), its section in
  `docs/cli.md` (`tests/test_docs.py` fails without it), its place in
  `COMMAND_GROUPS` in `cli.py`, and its changelog entry.
- **Reviewing a pull request:** as a whole, against these rules; run the tests
  at its head, with the aligners installed.
- **The report's reference:** `test_data/run/` holds what a run left in its
  directory, and its `report.txt`, which `tests/test_report.py` compares with
  what `hicstuff report` writes; that module's docstring says how to write
  them again, after a change to the report made on purpose.
- **The test data:** `test_data/` holds small files (none over 5 MB, which
  pre-commit enforces). The tests compare outputs with them byte for byte, so
  `.gitattributes` marks them binary.
