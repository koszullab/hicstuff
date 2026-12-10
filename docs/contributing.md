# Contributing

Bug reports, fixes, features and corrections to these pages are all welcome,
on [GitHub](https://github.com/koszullab/hicstuff). hicstuff follows the
project's [conventions](https://github.com/koszullab/.github/blob/main/CONVENTIONS.md).

## Setting up

The environment is [uv](https://docs.astral.sh/uv/)'s; `uv.lock` pins every
dependency and is committed.

```bash
git clone https://github.com/koszullab/hicstuff.git
cd hicstuff
uv sync                       # the environment: hicstuff, editable, and the dev group
uv run pre-commit install     # the hooks: ruff and the file checks, on every commit
```

`uv run hicstuff --version` then runs the version in the repository.

## Testing

```bash
uv run pytest                                   # the tests, with coverage
uv run ruff check . && uv run ruff format .     # lint and format (line length 100)
uv run ty check src                             # types
```

- Tests that need a program that is not installed (bowtie2, bwa, minimap2,
  samtools, bgzip) are skipped. CI installs them on Linux:
  `sudo apt-get install bowtie2 bwa minimap2 samtools tabix`.
- The command line is tested in-process, with click's `CliRunner`; a
  subprocess is for third-party programs only.
- A known bug is an `xfail` test naming its issue in `reason=`.
- Coverage stays at 80 %, overall and on the lines a pull request changes.
  Before pushing:

    ```bash
    uv run pytest
    uv run diff-cover coverage.xml --compare-branch=origin/master --fail-under=80
    ```

- CI's `bounds` job tests the oldest versions the dependencies allow, on
  Python 3.10, and the newest, on the newest Python. A dependency's floor in
  `pyproject.toml` is the oldest version that job passes with, and its
  comment says why.

## Documenting

This site is built from the Markdown files of `docs/` by
[zensical](https://zensical.org), in [chromokit](https://github.com/js2264/chromokit)'s
look, and published by GitHub Pages at <https://koszullab.github.io/hicstuff/>.

```bash
uv run --only-group docs zensical serve     # http://localhost:8000
```

- **Pages** are the Markdown files of `docs/`; `nav` in `zensical.toml` lists
  them in order. A new page goes in both.
- **The CLI reference**, `docs/cli.md`, is written by hand.
  `tests/test_docs.py` fails when it misses a command or an option, or
  documents one that does not exist.
- **The Python API reference** is written from the docstrings, which follow
  the [numpydoc standard](https://numpydoc.readthedocs.io/en/latest/format.html):
  each page of `docs/api/` holds `::: hicstuff.<module>` directives, which
  [mkdocstrings](https://mkdocstrings.github.io) expands.
- **Diagrams** are [Mermaid](https://mermaid.js.org) code blocks.
- **The look:** chromokit's files (`overrides/`, `docs/stylesheets/chromokit.css`,
  `docs/javascripts/chromokit.js`, and the report kit,
  `src/hicstuff/_report/`, listed in `chromokit.json`) are never edited;
  hicstuff's own styles go in `docs/stylesheets/site.css`.

    ```bash
    npx github:js2264/chromokit sync     # a newer chromokit
    npx github:js2264/chromokit check    # nothing of chromokit's edited
    ```

Every pull request builds the site, strictly, and checks chromokit's files;
every push to `master` deploys it
([docs.yml](https://github.com/koszullab/hicstuff/blob/master/.github/workflows/docs.yml)).

## Changing things

- **Every commit is a [Conventional Commit](https://www.conventionalcommits.org/en/v1.0.0/):**
  `type(scope): summary`, and a body that says why. The types are `feat`,
  `fix`, `perf`, `docs`, `test`, `refactor`, `build`, `ci` and `chore`; a
  breaking change adds `!` (`feat(cli)!: …`) and a `BREAKING CHANGE:`
  footer.
- **A change a user can notice** gets its entry under `## Unreleased` in
  `docs/changelog.md`, ending with a link to its pull request, in its
  section: *Breaking changes*, *Added*, *Changed*, *Deprecated*, *Removed*,
  *Fixed*, *Performance* or *Security*. CI fails a pull request that
  changes `src/` without an entry, unless it is labelled `no-changelog`.
- **A pull request is reviewed as a whole, tested at its head, and
  squash-merged.**
- **Nothing a user calls is renamed:** commands, options, output files,
  modules. An alias is added instead.

## Releasing

From an up-to-date `master` with green CI, the release's only test: it does
not run CI on the tag again, as macOS runners are sometimes too scarce for
it to finish.

```bash
uv run bump-my-version bump minor     # or patch, or major
git push --follow-tags
```

bump-my-version sets the version (`pyproject.toml` and `uv.lock`,
`zensical.toml`'s `release`, the version this site shows, and
`CITATION.cff`), turns `## Unreleased` into the version's section, commits
`chore(release): vX.Y.Z` and tags `vX.Y.Z`. Preview it with
`uv run bump-my-version bump minor --dry-run -vv`.

The tag starts [release.yml](https://github.com/koszullab/hicstuff/blob/master/.github/workflows/release.yml):
the sdist and the wheel built and checked (the tag is `v`
and the wheel's version, the changelog has its section, the wheel installs
and runs); PyPI, by trusted publishing; the GitHub release, its notes the
changelog's section; and the image, `ghcr.io/koszullab/hicstuff`, built
from the released wheel, tested, then pushed. The push of the release
commit to `master` deploys this site, with the new version in its header.
Bioconda's bot picks up the release; when runtime dependencies changed, the
recipe's are updated in bioconda-recipes the same day.

A release can have candidates first, to try what it changes from PyPI or as
an image before everyone gets it:

```bash
uv run bump-my-version bump --new-version X.Y.Zrc1   # the first candidate for X.Y.Z
git push --follow-tags
```

`uv run bump-my-version bump pre_n` makes the next candidate (X.Y.Zrc2), and
`uv run bump-my-version bump pre_l` the release (X.Y.Z), each pushed the same
way. A candidate sets the version everywhere a release does, but leaves
`## Unreleased` to the release, which is the section `release.yml` checks for
it. PyPI has it, and pip and uv install it only when asked
(`pip install --pre hicstuff`, or `hicstuff==X.Y.Zrc1`); its image is tagged
with its version, never `latest`. It makes no GitHub release: Zenodo
archives every published one, pre-releases too, for good.

The project's template (chromokit's) brings its changes with `uvx copier update`.
