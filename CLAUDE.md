# fastatacular — Claude Code Guide

## Project Overview

fastatacular is a small, pure-Python (no runtime dependencies, Python >= 3.12) library
for reading and writing FASTA sequence files. It parses UniProt-style description keys
(`OS=`, `OX=`, `GN=`, `PE=`, `SV=`), pipe-delimited identifiers
(`sp|P12345|EX_HUMAN`, `gi|12345|ref|NP_000001.1|`) and bare accessions of NCBI, Ensembl
and UniRef headers (`NP_000549.1`, `ENSP00000322421.5`, `UniRef90_P69905`) into typed
fields on a frozen `SequenceEntry` dataclass, and writes entries back out with
round-trip-exact headers.

Place in the tacular-omics graph: tier 0, no sibling dependencies, and no core package
currently depends on it. Its API shape deliberately mirrors the sibling
[`pefftacular`](https://github.com/tacular-omics/pefftacular) (PEFF, PSI Extended
FASTA): `read_*`, a lazy `*Reader` context manager, `write_*`, a `*ParseError` with
`line`/`context`. Keep the two consistent when changing either.

## Commands

```bash
just install          # uv sync
just test             # uv run pytest tests (fast: 30 Hypothesis examples, ~15 s)
just test-all         # HYPOTHESIS_PROFILE=ci, what CI runs (~30 s)
just test-v           # pytest -v
just test-file FILE   # pytest one file, verbose
just cov              # pytest with term-missing coverage
just test-cov         # coverage XML + junit.xml (what CI uploads to Codecov)
just lint             # uv run ruff check src
just format           # ruff isort fix + ruff format, src only
just ty               # uv run ty check src
just check            # lint + ty + test
just build            # uv build
just clean            # remove caches / .pyc
just check-version    # python scripts/release_version.py check
```

CI (`.github/workflows/ci.yml`) is stricter than `just lint`/`just format`: it runs
`ruff check src tests`, `ruff format --check src tests`, `ty check src`,
`scripts/release_version.py check`, then pytest on 3.12-3.14 (Linux) plus macOS and
Windows, a lowest-direct-deps run, and a built-wheel import. Test jobs set
`HYPOTHESIS_PROFILE=ci` (100 examples; profiles in `tests/conftest.py`, `thorough` = 2000). Before pushing, run:

```bash
uv run ruff check src tests && uv run ruff format --check src tests && uv run ty check src && uv run pytest tests
```

## Architecture

```
src/fastatacular/
  __init__.py   # public re-exports + __version__ (the version source, see Releasing)
  _models.py    # SequenceEntry: frozen, slotted dataclass, one per FASTA record
  _parser.py    # header regexes, _parse_header_line, _iter_entries (the streaming core),
                # FastaReader (context manager) and read_fasta (eager list)
  _writer.py    # _build_header_line (raw_header if it still matches the fields, else rebuild), write_fasta
  _index.py     # FastaIndex: mmap scan for '\n>' -> {identifier or accession: byte span}; samtools .fai write/load
  _dedupe.py    # exact-sequence deduplication and duplicate identifier groups; reuses _index's duplicate policy
  _records.py   # to_records / RECORD_KEYS: flat dicts for data frames (no pandas/polars dependency)
  decoys.py     # public module: decoy methods, MarkovModel, train/load; data/markov/*.json.gz models
  errors.py     # FastaError(ValueError) base; FastaParseError (.line/.context/.hint); FastaWriteError (.index/.hint)
tests/
  test_basic.py      # version smoke test
  test_reader.py     # header parsing, comments, blank lines, error cases
  test_writer.py     # wrapping, header rebuild, write errors
  test_roundtrip.py  # read -> write -> read equality
scripts/release_version.py   # version sync/check used by just set-version / check-version and CI
```

Data flow (read): text lines -> `_iter_entries` skips blank lines and `;` comments ->
`>` line goes to `_parse_header_line` (identifier = text up to the first whitespace,
or the first pipe field when `_RCSB_ID` matches;
`_UNIPROT_ID` / `_PIPE_ID` regexes fill `prefix`/`accession`/`entry_name`, else
`_bare_accession` fills `accession` from an NCBI/Ensembl/UniRef accession shape;
`_KV_PATTERN` pulls `KEY=value` pairs; `_read_database_conventions` then reads that
database's own description fields) -> all whitespace is removed from sequence lines and they are joined ->
`_build_entry` makes a `SequenceEntry` (the sequence may be `""`).

Data flow (write): `_prepare_entry` validates every entry and builds its header first (nothing is
written if any fails) -> header is
`raw_header` verbatim if non-empty and it still parses to the entry's fields, else rebuilt as
`identifier [pname|description] OS= OX= GN= PE= SV= extra...` -> sequence wrapped at
`line_width` (default 60, `<= 0` means one line).

## Public API

Exported from `fastatacular` (`__all__`):

- `read_fasta(source, *, compression="infer")` -> `list[SequenceEntry]`: read a whole file (path or handle).
- `FastaReader(source)`: lazy iterator; must be used as `with FastaReader(p) as r: for e in r: ...`.
- `write_fasta(entries, dest, *, line_width=60, compression="infer")`: write entries to a path or handle.
- `Compression`: `Literal["infer", "gzip", "bz2", "xz"] | None`, the `compression=` keyword of every
  reader/writer (`_compression.py`); must stay identical to pefftacular's.
- `SequenceEntry`: frozen dataclass (`identifier`, `sequence`, `prefix`, `accession`,
  `entry_name`, `description`, `pname`, `gname`, `os_name`, `ncbi_tax_id`, `pe`, `sv`,
  `extra`, `raw_header`).
- `FastaError`: `ValueError` subclass, base of both errors below.
- `FastaParseError`: `FastaError` subclass; `.line` (1-based), `.context`, `.hint`;
  message is prefixed `Line N: `.
- `FastaWriteError`: `FastaError` subclass for unwritable entries; `.index` (0-based
  entry position) and `.hint`; message is prefixed `Entry N: `.
- Decoys (`fastatacular.decoys`, re-exported): `make_decoys`, `make_decoy_sequence`,
  `write_decoy_fasta`, `is_decoy`, `MarkovModel`, `train_markov_model`,
  `load_markov_model`, `DecoyError` (`FastaError` subclass). Guide: `docs/decoys.md`.
- `FastaIndex(path, key="identifier"|"accession", duplicates="error"|"first")`
  (Mapping; missing key -> `FastaKeyError`), `.from_fai()`, `.write_fai()`, `.locate()`,
  `.identifier()`. Regular uncompressed files only (compressed, FIFO, pipe ->
  `FastaError`). `duplicates="first"` logs one warning via `fastatacular._index`.
- `dedupe_sequences(entries, *, duplicates="first"|"error")`: lazy exact-sequence
  deduplication, case-sensitive, retaining the first entry unchanged. Reuses
  `Duplicates` / `_check_duplicates` from `_index.py`; invalid options fail at call
  time. `"first"` logs one dropped-count warning via `fastatacular._dedupe` after
  exhaustion; `"error"` raises `FastaError` at the first repeated sequence.
  `duplicate_groups(entries)` consumes the input once and maps first identifiers to
  lists of later identifiers with the same sequence, omitting unique sequences.
- `to_records(source)` / `FastaReader.to_records()` / `SequenceEntry.to_record()`: flat
  dicts with the keys of `RECORD_KEYS` (a stable contract: add keys only at a major).
  `from_records(records)` is the inverse; with `raw_header` it changes only the edited
  columns in that header (`_records.py`).
  `tests/test_records.py` covers both, including pandas and polars data frames
  (those tests skip when the library is not installed).
- `__version__`.

## Conventions

- Docstrings: short Google style; type hints carry the types. Model fields are
  documented in the `SequenceEntry` class docstring.
- Typing: full annotations, `from __future__ import annotations` in `_parser.py` and
  `_writer.py`; `ty check src` must pass. Ruff rules E, W, F, I, B, UP; line length 120.
- Errors: parsing raises `FastaParseError` with `line=` and `context=`; writing raises
  `FastaWriteError`. Non-integer `OX`/`PE`/`SV` values do not raise, they fall into
  `extra`. Logging is limited to the duplicate-count summaries from
  `FastaIndex(duplicates="first")` and `dedupe_sequences(duplicates="first")`.
- Private modules are underscore-prefixed; add new public names to `__init__.__all__`.
- Tests: plain pytest functions in `tests/test_<area>.py`, `tmp_path` for files,
  `io.StringIO` for in-memory input.

## Gotchas

- **A `str` argument is always a file path.** `read_fasta(">x\nA\n")` raises
  `FileNotFoundError`; wrap FASTA text in `io.StringIO`.
- **`raw_header` is written only while it matches.** The writer re-parses
  `raw_header`; if that gives the entry's current fields it is written verbatim
  (byte-exact round trip), otherwise the header is rebuilt, so
  `dataclasses.replace(entry, gname="X")` writes `GN=X`. A hand-built `raw_header`
  that disagrees with the fields is ignored. `prefix`/`accession`/`entry_name` are not
  compared (`_HEADER_FIELDS`): a decoy with a custom prefix keeps the target's accession
  although its header would re-parse differently.
- **Header rebuild from `description`.** When `raw_header` is empty and `pname` is
  `None`, the writer uses the name text of `description` (before its first `KEY=`),
  then the structured fields and `extra`; `KEY=value` pairs in `description` are only
  written if no structured field or `extra` key covers them.
- **Identifier ends at the first whitespace** (space or tab), like UniProt, BLAST,
  Biopython and samtools. One exception: a current RCSB PDB entity header, whose
  second field is `Chain X` or `Chains X, Y`
  (`>1MBA_1|Chain A|MYOGLOBIN|Aplysia limacina`). Whitespace would cut inside
  `Chain A`, so `_RCSB_ID` takes the first pipe field as the identifier and the
  accession, and the rest of the line as the description. `_build_header_line`
  rejoins that name with `|`, not a space, or the rebuilt header would read back
  with no accession. The older `pdb|1MBA|A Chain A` form is not touched: its second
  field is the entry, so it still gives the `1MBA_A` accession.
- **Bare accessions are recognized by shape, and only then are the database's own
  description fields read** (`_bare_accession` -> `kind` -> `_read_database_conventions`).
  `ncbi` (RefSeq protein or versioned GenPept) takes `os_name` from the defline's trailing
  `[...]`, and leaves it in `pname` too, because `pname` is the description before its
  first `KEY=` whatever the database; a bracket holding `=` is an NCBI qualifier, not an
  organism. `ensembl` takes `gname` from `gene_symbol:` and `pname` from `description:`,
  which Ensembl's dumper fills from `$gene->description` (`gene:`/`transcript:` are ids,
  which no field takes, so `_writer._ensembl_run` writes them back from `description` on a rebuild; a header with no `description:` keeps the general `pname` rule).
  `uniref` keeps `Tax=`/`TaxID=` in `extra` beside `n=`/`RepID=`: they are the cluster's
  lowest common taxon, not this sequence's organism. An explicit `OS=`/`OX=`/`GN=`
  always wins, and a key it leaves unused stays in `extra`. Nothing is guessed from free
  text, so a first word of any other shape has no accession and no fields read from its
  description. Adding a shape changes what existing files parse to: the reference cases in
  `tests/reference/header_reference.json` and the templates in
  `tests/test_properties.py` (`templated_headers`, and the `plain` filter in
  `identifiers`) must be updated with it.
- **All whitespace is removed from sequence lines** (`A C D` -> `ACD`). Case and `*`
  are kept.
- `description` is the full text after the identifier *including* `KEY=value` pairs;
  `pname` is the part before the first key (or all of it when there are no keys).
- `accession` is the *second* pipe field (`sp|P12345|...` -> `P12345`); `entry_name`
  is only set for exactly three-field `db|ACC|NAME` ids.
- `SequenceEntry` is frozen but not hashable (`extra` is a `dict`; `__hash__ = None` explicitly).
- `FastaReader` is single-pass: a second iteration continues where the first stopped (empty after a full pass).
- `FastaReader` errors are raised lazily, at the bad entry during iteration, not on
  open. Calling `iter()` outside `with` raises `RuntimeError`.
- **Two readers.** Paths go through `_iter_path_entries` (1 MiB `read()` chunks split at
  `\n>`, whole records); text handles go through the line-by-line `_iter_entries`. They
  must give identical results (`tests/test_fast_paths.py` checks this); change both
  together. `_split_kv` must match `_KV_PATTERN` (same test file).
- Paths may be gzip/bzip2/xz (magic bytes only; the path is opened once and
  peeked, so FIFOs work; `bz2`/`lzma` are imported lazily because some Pythons lack them). Decode errors and corrupt
  compressed streams become `FastaParseError` chained to the original error.
- `#` lines before the first header (PEFF file header) are skipped; later `#` lines are sequence data.
- An entry with no sequence lines (including the last one in the file) has sequence
  `""`; `write_fasta` writes it as the header line alone. Leading whitespace is ignored
  before checking for `>`, `;` and `#`, so an indented header is a header. `;` comment lines and blank or whitespace-only lines are skipped anywhere; a leading UTF-8 BOM is ignored.
- **Decoy reproducibility is a contract.** Each decoy's `random.Random` is seeded from
  `blake2b(sequence, key=seed)`; changing the draw order changes every user's decoys, so
  treat it like a format change (CHANGELOG entry, tests in `tests/test_decoys.py`).
  `debruijn` labels come from the whole database, so `make_decoys` materializes entries
  for it. The shipped Markov models are rebuilt with `scripts/train_markov_models.py`
  (update `data/markov/NOTICE.md`); `scripts/decoy_quality.py` gives the docs table.
- **FastaIndex** parses a fetched entry with `_iter_entries`, so it follows the reader's
  rules. Its `.fai` output is checked byte for byte against samtools (pysam) on the human
  proteome; keep `_fai_row` in step with samtools' line-length rules.
- `just lint`/`just format` cover `src` only, but CI also checks `tests`.

## Releasing

Only the tacular-omics overseer bumps versions or publishes. See `just --list`
(`set-version`, `sync-version`, `check-version`) and the workspace CLAUDE.md release
checklist. Version source: `__version__` in `src/fastatacular/__init__.py`
(`[tool.hatch.version]`), mirrored in `CITATION.cff` by `scripts/release_version.py`.
Changelog: `CHANGELOG.md` (`## [X.Y.Z] (YYYY-MM-DD)`, newest first, `[Unreleased]` on
top). Publishing is `publish.yml` on a GitHub release (PyPI trusted publishing); Zenodo
archives each release (`.zenodo.json`).

## Workspace note

This repo is also developed inside the tacular-omics uv workspace
(`~/Repos/tacular-omics/packages/fastatacular`); there `uv run` uses the shared
`.venv` and root `uv.lock`, not this repo's `uv.lock`. See the workspace CLAUDE.md.
