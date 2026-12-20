# Changelog

All notable changes to this project will be documented in this file.

## [Unreleased]

## [1.5.2] (2026-12-19)

### Fixed

- A UniRef header's `Tax=` and `TaxID=` were read into `os_name` and `ncbi_tax_id`, the
  fields documented as the organism and its NCBI taxonomy id. UniProt defines them as
  "the scientific name of the lowest common taxon shared by all UniRef cluster members"
  and "the NCBI taxonomy identifier of the lowest common taxon shared by all UniRef
  cluster members" (https://www.uniprot.org/help/fasta-headers), which is a clade, not
  the organism of the sequence the entry carries: for `UniRef50_Q9K794` the header says
  `TaxID=86665` while the sequence it holds is the representative member's, whose own
  `organismTaxId` is `272558`. Both fields now stay in `extra` as `Tax` and `TaxID`,
  beside `n` and `RepID`, and `os_name`/`ncbi_tax_id` are `None` unless the header
  carries an explicit `OS=`/`OX=`. A rebuilt UniRef header therefore writes `Tax=` and
  `TaxID=` again instead of converting them to `OS=`/`OX=`, so it reproduces the original
  header, and an entry with `extra={"Tax": ...}` is now writable where it used to raise
  `FastaWriteError`. Anyone who read `os_name` or `ncbi_tax_id` from a UniRef file since
  1.4.0 must read `extra["Tax"]` / `extra["TaxID"]` instead; no alias was left behind.
- A UniProt Pan-Proteome header (`>pp<taxid>|<UPI> … OX= OS=OrganismName ; db|ACC|NAME
  ProteinName GN= PE= SV=`) read its `OS=` value to the end of the line, so `os_name`
  came back as `Escherichia coli (strain K12) ; sp|P71242|WCAK_ECOLI Colanic acid
  biosynthesis protein WcaK` instead of `Escherichia coli (strain K12)`. UniProt's
  `pan_proteomes/README_pp_fasta` states that the presence of the trailing UniProtKB
  annotation block "is also indicated by the semicolon ';' character", so the organism
  name ends there. `GN=`, `PE=` and `SV=` from the block still fill `gname`, `pe` and
  `sv`: the README defines them as the gene name, protein-existence level and sequence
  version of the entry whose sequence this is. Only headers whose identifier is a
  pan-proteome identifier are affected; every other header parses as before. Anyone who
  read `os_name` from a pan-proteome file now gets the organism alone, which is a change
  in output for those files. Still not read, for these headers: the block's
  `EntryAccession`, `EntryName` and `ProteinName`, and so `pname` remains the general
  "text before the first `KEY=`" rule — for a pan-proteome header that is the
  ProteinFrequency, ProteomeIdentifier and SourceIdentifier tokens, not the protein
  name the README defines inside the block.
- An Ensembl `pep` header's `description:` field was not read, so `pname` was the whole
  `key:value` run — `pep scaffold:GRCh38:HG2290_PATCH:6058:6610:1 gene:ENSG00000282172.1
  transcript:… gene_symbol:IGKV5-2 description:immunoglobulin kappa variable 5-2
  [Source:HGNC Symbol;Acc:HGNC:5835]` instead of the protein name alone (#65). `pname` is
  now the `description:` value, which `rest.ensembl.org/lookup/id/ENSG00000282172` returns
  verbatim as that gene's `description`. Ensembl's dumper writes that field from
  `$gene->description` (`DumpFile.pm`, `_create_display_id`), so it is a **gene**
  description, `[Source:...;Acc:...]` suffix included, and putting it in `pname` is this
  package's reading of the only name text a `pep` header carries, not Ensembl's wording.
  `description` still holds the whole line, and the location and the gene and transcript
  ids are still read into no field.
  **Not covered:** a `pep` header with no `description:` field (214 of the 382,428 headers
  of the current human `pep.all` release — ordinary entries whose gene has no description,
  not the separate ab initio file) keeps the general
  rule, so its `pname` is still the `key:value` run. Ensembl's documented `pep` fields
  hold no name, so the faithful value there is `None`, but making it `None` also makes
  `write_fasta` raise `FastaWriteError` on any Ensembl entry rebuilt from fields without a
  `raw_header` (the rebuild writes the name as bare text, which the reader would then no
  longer read back as a name), so it needs the writer to emit `description:` as well. That
  is left out of this patch.
  Anyone who read `pname` from an Ensembl `pep` file gets the protein name instead of the
  whole header text from now on.
- Editing any header field of an Ensembl `pep` entry (`dataclasses.replace(entry,
  gname=...)`, `pe=`, `pname=`, ...) rebuilt its header without the location, the gene
  and transcript ids and the biotypes (`scaffold:…`, `gene:ENSG…`, `transcript:ENST…`,
  `gene_biotype:`, `transcript_biotype:`), because no field holds them and, since the
  `description:` change above, `pname` no longer carried them either. 1.5.1 kept them. A
  rebuilt Ensembl header now writes that `key:value` run back from `description`, with
  `gene_symbol:` set from `gname` and `description:` from `pname`; a `gname` holding
  whitespace, which `gene_symbol:` cannot carry, is written as `GN=` instead. A new
  `pname` on a header that had no `description:` field is written as `description:`, so
  it reads back as the name. Unedited entries are still written byte for byte as read.
- An Ensembl header with a `KEY=value` token after `description:` put that token in
  `pname` (`description:hemoglobin alpha 1 GN=OTHER` gave the `pname` `hemoglobin alpha 1
  GN=OTHER`), and the entry then raised `FastaWriteError` after any edit. `description:`
  and `gene_symbol:` are now read from the text before the first `KEY=`, as `pname` is for
  every other header, so `pname` is `hemoglobin alpha 1`.

### Documentation

- Say what happens to a UniParc-proteome header's list fields. UniProt's
  [FASTA headers](https://www.uniprot.org/help/fasta-headers) help says "Lists are allowed
  in several fields to represent paraloguous genes that encode the same sequence. List
  elements are separated by the pipe symbol `'|'`", and fastatacular keeps each such value
  as the one string the header holds: `GN=CALM1|CALM2|CALM3` gives the `gname`
  `"CALM1|CALM2|CALM3"`, and `AC=`, `SS=` and `PC=` stay whole in `extra`. The README
  field table, the per-format notes, `llms-full.txt` and the `SequenceEntry` and
  `_parse_header_line` docstrings now state this and show the one-line split. No
  behaviour or API change.

### Tests

- Check the error messages and hints for nine more invalid records and header edits in `from_records` (#88, by @hunkyukang).

## [1.5.1] (2026-11-16)

### Fixed

- `from_records` wrote `>ID|Chain ...` for a record **without** `raw_header` whose
  description merely begins with `Chain ` or `Chains `. 1.5.0 turned
  `{"identifier": "1MBA_A", "description": "Chain A, MYOGLOBIN"}` into
  `>1MBA_A|Chain A, MYOGLOBIN` and read `1MBA_A` back as an `accession`, where 1.4.1 wrote
  `>1MBA_A Chain A, MYOGLOBIN` with no accession; `P1` with `Chains of command` and a bare
  NCBI accession with `Chain A, ...` were affected the same way. The pipe delimiter of an
  RCSB PDB entity header is now written only when it is the only way to read the record's
  own `accession` column back: that column holds the whole identifier, and the identifier
  is not already a bare NCBI, Ensembl or UniRef accession. A record whose identifier is a
  bare accession therefore keeps the space too, so `{"identifier": "NP_111111.1",
  "accession": "NP_111111.1", "description": "Chain A, ..."}` now writes
  `>NP_111111.1 Chain A, ...` instead of 1.5.0's pipe. Records that carry `raw_header` and
  the entity round trip of `to_records` without it are unchanged: over every case in
  `tests/reference/header_reference.json`, `from_records` plus `write_fasta` now writes
  byte-identical output to 1.4.1 wherever 1.4.1 wrote a header at all.

## [1.5.0] (2026-11-16)

### Added

- `dedupe_sequences` keeps the first entry for each exact, case-sensitive sequence,
  preserving entries and headers. `duplicates="error"` rejects a repeated sequence;
  the default `"first"` logs one summary of dropped entries. `duplicate_groups`
  separately reports the dropped identifiers under the first identifier (#67).

### Changed

- `write_fasta` checks identifiers and sequences for whitespace with one precompiled regex
  instead of a per-character Python loop: about 1.9x faster for 100,000 entries of
  300 residues, with the same errors for the same characters (#62).

### Fixed

- Preserve the pipe after the identifier when `from_records` edits an RCSB PDB entity description (#66).
- `from_records` accepts records without `raw_header` where the identifier is a bare accession (NCBI, UniRef, Ensembl, RCSB entity) and the `accession` column matches the identifier, rather than raising a conflict error (#59).
- `from_records` given a pandas or polars `DataFrame` now raises `FastaWriteError` with a hint naming the conversion (`df.to_dict("records")` or `df.iter_rows(named=True)`) instead of complaining that a column name is not a mapping. Error messages quote at most a short excerpt of a bad value (#64).

### Documentation

- Add README examples for pandas and polars records and conversion back to entries.
- Show how to use `FastaIndex.locate()` for binary reads and `identifier()` to
  retrieve a full identifier from an accession-keyed index.

## [1.4.1] (2026-11-06)

### Fixed

- `FastaIndex` could not find an entry whose header is a current RCSB PDB entity header
  (`>1MBA_1|Chain A|MYOGLOBIN|Aplysia limacina (6502)`). 1.4.0 made the parser read its
  identifier as the first pipe field, but the index kept splitting at the first
  whitespace, which falls inside `Chain A`, so it keyed the entry under `1MBA_1|Chain`
  with `key="identifier"` and under `Chain` with `key="accession"`: `index["1MBA_1"]`
  raised `FastaKeyError` for an entry that is in the file, the stored key raised
  `FastaError` instead (the entry it read back had a different identifier), and every
  single-chain entity in a file collided under the one key `Chain`. The index now takes
  the identifier from the same rule as the parser, so a key is always a
  `SequenceEntry.identifier`, in `FastaIndex`, `from_fai` and the `.fai` name column.
  The older `pdb|1MBA|A Chain A` and `gi|229552|pdb|1MBA|A` forms are unchanged. A `.fai`
  that `samtools faidx` wrote for RCSB entity headers names them by the truncated first
  word and is now read as not belonging to the file; rewrite it with `write_fai()`.
  Checked across every header style in `tests/reference/header_reference.json`: the RCSB
  entity header was the only one where the index and the parser disagreed.

## [1.4.0] (2026-10-28)

### Added

- Identifiers that are a bare accession now fill `accession`, and the fields their database
  writes in the description are read into the same typed fields as UniProt's keys
  ([#37](https://github.com/tacular-omics/fastatacular/issues/37)):
  - NCBI RefSeq protein and versioned GenPept deflines
    (`>NP_000549.1 hemoglobin subunit alpha [Homo sapiens]`): `accession`, and `os_name`
    from the trailing `[...]`. An NCBI `[key=value]` qualifier is not an organism, the
    brackets stay in `pname` as well, and a defline carries no taxonomy id.
  - Ensembl `pep` headers (`>ENSP00000322421.5 pep ... gene_symbol:HBA1`): `accession`, and
    `gname` from `gene_symbol:`. `gene:` and `transcript:` hold Ensembl ids, which no field
    takes, and stay in `description` only.
  - UniRef cluster headers
    (`>UniRef90_P69905 Hemoglobin subunit alpha n=12 Tax=Primates TaxID=9443 RepID=HBA_HUMAN`):
    `accession`, `os_name` from `Tax=` and `ncbi_tax_id` from `TaxID=`, which no longer
    appear in `extra`. The cluster size (`n=`) and the representative member (`RepID=`)
    stay in `extra`.

  Only what each format defines is parsed: an explicit `OS=`, `OX=` or `GN=` wins, a decoy
  or contaminant tag keeps the target's accession (`DECOY_NP_000549.1`), and any other
  first word is still an identifier with no accession and no fields read from its
  description. `raw_header` is written back byte for byte as before; a rebuilt header
  writes these fields as `OS=`, `OX=` and `GN=`.

  `FastaIndex(key="accession")` keys entries by the same accession, so in a target-decoy
  file a tagged decoy of a bare accession now shares its target's key, as it already did
  for pipe-delimited identifiers (`duplicates="first"`, or the default
  `key="identifier"`, keeps both).

### Fixed

- Current RCSB PDB entity headers (`>1MBA_1|Chain A|MYOGLOBIN|Aplysia limacina`) gave the
  wrong `identifier` and `accession` (`1MBA_1|Chain` and `Chain`): the identifier was cut
  at the first whitespace, which falls inside `Chain A`, and the pipe rules then read the
  truncated second field as the accession. For a header whose field after the first is
  `Chain X` or `Chains X, Y`, the identifier is now the first pipe field (`1MBA_1`), the
  accession is that same entity id, and the rest of the line is the `description`. The
  older `pdb|1MBA|A Chain A` and `gi|229552|pdb|1MBA|A` forms are unchanged and keep their
  `1MBA_A` accession, and `raw_header` is still written back byte for byte. Rebuilt headers
  rejoin the name with `|` rather than a space, so an edited entry keeps its accession when
  it is read again ([#36](https://github.com/tacular-omics/fastatacular/issues/36)).

## [1.3.1] (2026-10-26)

### Changed

- The README no longer carries the pandas and polars tables section.
- Updated development and test dependencies. No changes to the library.

## [1.3.0] (2026-10-11)

### Added

- `from_records(records)`, the inverse of `to_records`: builds `SequenceEntry` objects from
  flat dicts (e.g. `df.to_dict("records")`) so a data frame can be written back with
  `write_fasta`. A record with `raw_header` is compared with the parse of that header and
  only edited columns change it: unedited records are written byte for byte; an edited
  `identifier` or `description` is used verbatim; an edited `prefix`/`accession`/
  `entry_name` replaces only that token in the original identifier (gi, pdb and 4+ field
  ids keep their other fields); edited `pname`/`OS`/`OX`/`GN`/`PE`/`SV`/`extra` are edited
  in place in the original description (new keys appended, order and spacing kept).
  Records without `raw_header` are built from the columns, with `description` used
  verbatim when set. An identifier and its parts, or a description and the structured
  columns, that were both set and disagree raise `FastaWriteError` with the record index,
  as do bad values. `None`, `""`, NaN and `pandas.NA` count as missing; `9606.0` writes
  `OX=9606`.

### Changed

- A header key that appears more than once (`OS=Human ... OS=Mouse`) keeps its first
  value in `os_name`, `gname`, `extra`, ... (it was the last). `description` and
  `raw_header` still hold the full text.
- Empty sequences are accepted. A header followed by another header or the end of input
  reads as an entry with sequence `""` (`read_fasta`, `FastaReader`, `FastaIndex`,
  `to_records` with length 0) instead of raising `FastaParseError`. `write_fasta` writes
  such an entry as its header line alone, which reads back identically, and
  `FastaIndex.write_fai` gives it a row with length 0. Decoys of an empty target are empty.

### Fixed

- A header line with leading whitespace (`  >b`, `\t>b`) is read as a header, as in
  FastaFrames, instead of being appended to the previous entry's sequence. Leading whitespace
  is ignored before checking for `>`, `;` and a leading `#` (PEFF file header) on every line,
  in `read_fasta`, `FastaReader` and `FastaIndex` (including `from_fai`).
- Documentation: the README, `llms-full.txt` and `CLAUDE.md` described the old behaviour of
  empty sequences (an error) and repeated header keys (last value kept); they now match the
  code, and `from_records` is documented in `llms-full.txt` and `llms.txt`.

## [1.2.0] (2026-10-08)

### Added

- `compression=` keyword on `read_fasta`, `FastaReader`, `write_fasta`, `write_decoy_fasta`
  (output), `train_markov_model` and `FastaIndex`/`FastaIndex.from_fai`, with the public
  type alias `Compression = Literal["infer", "gzip", "bz2", "xz"] | None` (same as
  pefftacular). `"infer"` (default) keeps the old behaviour: magic bytes on read, path
  suffix on write. An explicit format overrides the suffix on write and is enforced on
  read (other input raises `FastaParseError`); `None` means plain text. Binary handles
  are read and written as plain UTF-8, or compressed with an explicit format (a text
  handle then raises `FastaError`); a handle is never closed. gzip output no longer
  stores the file name, so it depends only on the entries. `FastaIndex` still indexes only uncompressed files.
- FASTA Toolkit web app (`site/`, deployed to https://tacular-omics.github.io/fastatacular/ by `.github/workflows/pages.yml`): decoys with every method, decoy QC with peptacular, clean-up and merge, stats, and FASTA/CSV/PEFF export, all in the browser with Pyodide. `scripts/site_smoke.py` tests it headless. Not part of the Python package.

### Fixed

- `write_fasta` and `write_decoy_fasta` write `\n` line endings on every OS; on Windows a
  path or compressed output used to get `\r\n`.
- Decoys: residues and `keep_residues` now match case-insensitively in every method.
  A lowercase target used to come back unchanged from `debruijn` and `markov`, and
  `pseudo_reverse` ignored lowercase `k`/`r`. The decoy is made from the upper-cased
  target and keeps the target's case at each position.
- Legacy NCBI `gi|` identifiers with more than one decoy/contaminant tag
  (`DECOY_CON_gi|4557757|ref|NP_000240.1|`, as `make_decoys` makes from a `CON_gi|...`
  target) gave the GenInfo number as `accession`; tags now stack, so the accession is
  `NP_000240.1` as for a single tag.
- Legacy NCBI `gi|NUMBER|db|ACCESSION|` identifiers (`gi|4557757|ref|NP_000240.1|`) now
  give `accession="NP_000240.1"` instead of the GenInfo number, in `SequenceEntry` and
  `FastaIndex(key="accession")`. The GenInfo number stays in `identifier`.
- Bare NCBI `pdb|ENTRY|CHAIN` identifiers (`pdb|1MBA|A`) now give `accession="1MBA_A"`
  and no `entry_name`, the same as `gi|229552|pdb|1MBA|A`. They used to give accession
  `1MBA` with the chain as `entry_name`, so chains of one entry shared an accession and
  `FastaIndex(key="accession")` raised "Duplicate accession". **The accession of bare pdb
  ids changes** (`1MBA` becomes `1MBA_A`); `pdb|1MBA|` with no chain still gives `1MBA`.
  Decoy/contaminant tags work as for `gi|` (`rev_pdb|1MBA|A` gives `1MBA_A`).
- `gi|NUMBER|db|ACCESSION|NAME` identifiers now keep the fifth field as `entry_name`
  (`gi|1|sp|P12345|NAME_HUMAN` gives `NAME_HUMAN`), as the bare `sp|P12345|NAME_HUMAN`
  form does; it used to be dropped. For `pdb` the fifth field is still the chain in the
  accession.
- `make_decoys` (and `write_decoy_fasta`) with a custom `prefix` changed the decoy's
  accession for pdb and gi ids: `prefix="XXX_"` on `pdb|1MBA|A` gave accession `1MBA`
  and entry name `A` (expected `1MBA_A`), and on `gi|1|ref|NP_1.1|` gave the GenInfo
  number `1`. The decoy entry is now built from the target's parsed fields plus the
  prefix, so it keeps the target's `accession` and `entry_name` for any prefix. The
  written header is unchanged (prefix + target header).
- Reading back a decoy with a custom prefix in front of `gi|`, `pdb|`, `pir||` or `prf||`
  gave the wrong accession (`XXX_gi|1|ref|NP_1.1|` gave `1`, `XXX_pir||S71500` gave
  none). Any prefix ending in a character other than a letter or digit (`XXX_`, `REV__`)
  is now recognised there, as the built-in tags were.
- `write_fasta` writes `raw_header` verbatim whenever it still parses to the entry's
  header text fields; `prefix`, `accession` and `entry_name` no longer force a rebuild
  (the header cannot carry them apart from the identifier). Decoys with a custom prefix
  are written byte for byte.
- NCBI `pir||ENTRY` and `prf||NAME` identifiers (`pir||S71500`, `prf||0601246A`, also
  after `gi|N|` and decoy tags) gave no `accession`. The accession is now the third
  field, `S71500`; the prefix is `pir`/`prf` (or `gi`), with no `entry_name`.
- `write_fasta` (and `write_decoy_fasta`) to a path ending in `.gz`, `.bz2` or `.xz` now
  writes gzip, bzip2 or xz compressed output; it used to write plain text.

### Changed

- The source distribution now contains only the source, tests and the README, changelog, citation and license files: no paper, docs, lockfile or repository tooling.

## [1.1.0] (2026-09-24)

### Added

- `FastaIndex(path, *, key="identifier")`: random access to an uncompressed FASTA file
  by full identifier (the `.fai` name, the default) or by accession (`key="accession"`).
  One pass records each entry's byte range; `index[key]` reads only that entry.
  `write_fai()` and `FastaIndex.from_fai()` save and load a samtools-compatible `.fai`.
  Compressed files, FIFOs and pipes raise `FastaError`; a missing key raises
  `FastaKeyError`. A repeated key raises `FastaError`, or with `duplicates="first"` the
  first entry is kept and later ones skipped (like `samtools faidx`), with one logged
  warning giving the count.
- `FastaKeyError(FastaError, KeyError)`.
- `to_records(source)`, `FastaReader.to_records()` and `SequenceEntry.to_record()`: one
  plain `dict` per entry with stable snake_case keys (`RECORD_KEYS`), ready for
  `pandas.DataFrame(records)` or `polars.DataFrame(records)`. No new dependency.
- Decoy databases (`fastatacular.decoys`, re-exported at the top level): `make_decoys`,
  `make_decoy_sequence`, `write_decoy_fasta`, `is_decoy`, `DecoyError`. Methods
  `reverse`, `pseudo_reverse`, `shuffle`, `debruijn` (repeat-preserving, Moosa et al.
  2020) and `markov`. All take `keep_residues`, `keep_nterm`, `keep_cterm` and are
  reproducible with `seed`. Guide: `docs/decoys.md`.
- Markov models: `MarkovModel`, `train_markov_model`, `load_markov_model`, and order-2
  models for human, mouse, yeast and E. coli trained on UniProtKB/Swiss-Prot release
  2026_03 (CC BY 4.0, see `src/fastatacular/data/markov/NOTICE.md`).
- Compressed input: `read_fasta` and `FastaReader` read gzip, bzip2 and xz files given
  as paths, detected from the magic bytes. Paths are opened once, so pipes and FIFOs work
  (including a writer whose first chunk is shorter than the magic number); `bz2` and
  `lzma` are imported only when needed.
- PEFF files read as plain FASTA: `#` lines before the first `>` header (the PEFF file
  header) are skipped instead of raising "Sequence data appears before any '>' header".

### Performance

- Reading a path is about 1.3-1.5x faster (human reference proteome, 63k entries): whole
  records are split out of 1 MiB chunks instead of handling each line in Python, and
  `KEY=value` pairs are found from each `=` instead of with a lazy regex. Output is
  byte-identical on a 15-file UniProt/NCBI corpus.

### Fixed

- Input that is not valid UTF-8 raises `FastaParseError` (chained to the
  `UnicodeDecodeError`) instead of a bare `UnicodeDecodeError`. A corrupt or truncated
  compressed file raises `FastaParseError` too.

## [1.0.0] (2026-09-23)

First stable release: the public API is now stable and follows semantic versioning.

### Added

- `py.typed` marker in the wheel (`Typing :: Typed`); Python 3.14 classifier; SPDX
  `license = "MIT"` metadata.
- `FastaError(ValueError)`, exported base class of `FastaParseError` and
  `FastaWriteError`; `except FastaError` catches every fastatacular error.
- Errors carry a `hint` (also shown as a traceback note). `FastaWriteError` has an
  `index` (0-based entry position) and its message is prefixed `Entry N: `.

### Changed

- `SequenceEntry` is explicitly unhashable (`__hash__ = None`): its `extra` field is a
  dict. `hash(entry)` still raises `TypeError`, now before looking at the fields, and
  `isinstance(entry, collections.abc.Hashable)` is `False`.
- `FastaReader.__enter__` is typed to return `Self`. Iterating a reader a second time is
  documented as continuing where the first iteration stopped (empty after a full pass).
- Classifier `Development Status :: 5 - Production/Stable`.
- `KEY=value` keys are only recognised at the start of the description or after
  whitespace. `>x Protein(EC=2.7.1) OS=Homo sapiens` now gives
  `pname='Protein(EC=2.7.1)'` (was `None` with `extra={'EC': '2.7.1)'}`), and NCBI
  `[organism=...] [gene=...]` text stays in `pname` instead of becoming `extra` keys.
  A key that starts the description is still a key (`>x pH=7 sensor` gives
  `extra={'pH': '7 sensor'}`). Real UniProt, UniRef, UniParc and NCBI headers parse as before.
- A pipe identifier's `prefix` may be any text without `|` or whitespace (was
  `[A-Za-z0-9]+`), so decoy and contaminant ids such as `Reverse_sp|P1|X_HUMAN`,
  `rev_sp|...`, `DECOY-0-sp|...` and `contam_sp|...` now get `prefix`, `accession` and
  `entry_name` instead of `None`. Other ids with such a prefix (e.g.
  `NW_001494075|IGHJ1-1*03|Bos`) are now split into those fields too.

### Fixed

- `write_fasta` raises `FastaWriteError` (with `index` and `hint`) instead of writing
  a header that reads back differently: free text holding a `KEY=` token
  (`os_name="Homo sapiens GN=FAKE"`, `pname="Protein X=1 like"`), leading/trailing
  whitespace in a written field, an `extra` key that is not one
  `[A-Za-z_][A-Za-z0-9_]*` word (`extra={"bad key": "v"}`) or that a typed field owns
  (`extra={"OS": "Mouse"}`). Unedited parsed entries are written verbatim as before.
- `write_fasta` raises `FastaWriteError` instead of `TypeError` when `line_width` is
  not an int (`None`, `60.0`, `True`).
- `scripts/release_version.py sync --set X.Y.Z` also sets CITATION.cff
  `date-released` to today (adding the field if missing); CITATION.cff now has
  `date-released`.
- `write_fasta` validates every entry before writing, so an unwritable entry no longer
  leaves a partial file: a path `dest` is not created or truncated and nothing is
  written to a handle.
- Editing a parsed entry (`dataclasses.replace(entry, gname="XYZ")`) now writes the
  edit. `raw_header` is written verbatim only while it still parses to the entry's
  fields, so unedited entries still round-trip byte-exact; a `raw_header` that
  disagrees with the fields is ignored and the header is rebuilt.
- Files starting with a UTF-8 byte-order mark, and whitespace-only lines before the
  first header, no longer raise "Sequence data appears before any '>' header".
- Clearing a field on a parsed entry that has no protein name (for example
  `dataclasses.replace(entry, gname=None)` on `>x OS=Homo sapiens GN=A`) now keeps it
  cleared. The writer no longer reads the stale parsed `description` back in; an edited
  `description` is still used.
- `write_fasta` raises `FastaWriteError` instead of writing a corrupt file when a header
  field contains a line break, the identifier or sequence contains whitespace, or a
  wrapped sequence line would start with `>` or `;`.

### Tests

- Headers are checked against UniProt's FASTA header help page examples, real
  UniProtKB headers (fields taken from the entries' JSON records) and NCBI headers
  (`tests/reference/`).
- Hypothesis property tests: write/read round trip, edits surviving a write, byte-exact
  raw headers, BOM/CRLF/blank lines, and typed errors for malformed input.

## [0.1.3] (2026-09-23)

### Fixed

- Writing an entry with an empty `raw_header` and no `pname` no longer repeats the
  `KEY=value` pairs already present in `description`.
- A tab now separates the identifier from the description, as in UniProt, BLAST,
  Biopython and samtools (`>x\tdesc` gives identifier `x`).
- Internal whitespace inside sequence lines is removed, as documented.
- `just lint` and `just format` now cover `tests`, matching CI.

## [0.1.2] (2026-09-23)

### Added

- Releases are archived on Zenodo (`.zenodo.json`); no code changes.

## [0.1.1] (2026-09-23)

* Publish from GitHub Actions with PyPI trusted publishing (`publish.yml`);
  release metadata is checked against the tag.
* Keep `__version__` and `CITATION.cff` in sync with
  `scripts/release_version.py` (`just set-version X.Y.Z`).
* CI tests Python 3.12-3.14 on Linux plus macOS and Windows, the lowest
  direct dependency versions, and the built wheel.
* Standardize citation and package metadata.
* Add `CHANGELOG.md` and `CITATION.cff`; fix the README CI badge.

## [0.1.0] (2026-05-15)

### Added
- Initial release: a pure-Python library for reading and writing FASTA sequence files, with optional parsing of UniProt-style description keys and pipe-delimited identifiers.
