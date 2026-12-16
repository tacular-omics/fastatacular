"""Tests for the FASTA writer."""

from __future__ import annotations

import dataclasses
import io
import time
from pathlib import Path

import pytest

from fastatacular import FastaWriteError, SequenceEntry, read_fasta, write_fasta


def _write_str(entries, **kw) -> str:
    buf = io.StringIO()
    write_fasta(entries, buf, **kw)
    return buf.getvalue()


def test_write_minimal_entry():
    entry = SequenceEntry(identifier="foo", sequence="ACDEFG")
    out = _write_str([entry])
    assert out == ">foo\nACDEFG\n"


def test_write_with_pname_and_keys():
    entry = SequenceEntry(
        identifier="sp|P12345|EX_HUMAN",
        sequence="MKTIIALSYIFCLVFA",
        pname="Example protein",
        os_name="Homo sapiens",
        ncbi_tax_id=9606,
        gname="EXMP",
        pe=1,
        sv=2,
    )
    out = _write_str([entry])
    assert out.startswith(">sp|P12345|EX_HUMAN Example protein OS=Homo sapiens OX=9606 GN=EXMP PE=1 SV=2\n")
    assert "MKTIIALSYIFCLVFA\n" in out


def test_write_wraps_at_line_width():
    entry = SequenceEntry(identifier="x", sequence="A" * 130)
    out = _write_str([entry])
    seq_lines = out.splitlines()[1:]
    assert all(len(line) <= 60 for line in seq_lines)
    assert sum(len(line) for line in seq_lines) == 130


def test_write_custom_line_width():
    entry = SequenceEntry(identifier="x", sequence="ACDEFGHIJK")
    out = _write_str([entry], line_width=4)
    assert out == ">x\nACDE\nFGHI\nJK\n"


def test_write_no_wrap_when_line_width_zero():
    entry = SequenceEntry(identifier="x", sequence="A" * 200)
    out = _write_str([entry], line_width=0)
    assert out == ">x\n" + "A" * 200 + "\n"


def test_raw_header_round_trips_exactly():
    (entry,) = read_fasta(io.StringIO(">sp|P00001|FOO Original header text OS=Mus OX=10090\nAAA\n"))
    out = _write_str([entry])
    assert out.startswith(">sp|P00001|FOO Original header text OS=Mus OX=10090\n")


def test_raw_header_that_disagrees_with_fields_is_ignored():
    entry = SequenceEntry(
        identifier="anything",
        sequence="AAA",
        raw_header="sp|P00001|FOO Original header text OS=Mus OX=10090",
    )
    assert _write_str([entry]) == ">anything\nAAA\n"


def test_write_empty_identifier_raises():
    entry = SequenceEntry(identifier="", sequence="A")
    with pytest.raises(FastaWriteError):
        _write_str([entry])


def test_write_empty_sequence_is_header_only():
    entries = [SequenceEntry(identifier="x", sequence=""), SequenceEntry(identifier="y", sequence="MK")]
    text = _write_str(entries)
    assert text == ">x\n>y\nMK\n"
    assert [e.sequence for e in read_fasta(io.StringIO(text))] == ["", "MK"]
    assert _write_str(entries[:1], line_width=0) == ">x\n"


def test_extra_keys_are_emitted():
    entry = SequenceEntry(
        identifier="x",
        sequence="A",
        pname="name",
        extra={"FOO": "bar"},
    )
    out = _write_str([entry])
    assert out.startswith(">x name FOO=bar\n")


def test_rebuild_from_parsed_description_does_not_duplicate_keys():
    (parsed,) = read_fasta(io.StringIO(">x OS=Homo sapiens GN=A\nA\n"))
    assert parsed.pname is None
    entry = dataclasses.replace(parsed, raw_header="")
    assert _write_str([entry]) == ">x OS=Homo sapiens GN=A\nA\n"


def test_rebuild_from_description_uses_structured_fields_and_keeps_name():
    entry = SequenceEntry(
        identifier="x",
        sequence="A",
        description="Some protein OS=Mus musculus XY=1",
        os_name="Homo sapiens",
        gname="G",
    )
    assert _write_str([entry]) == ">x Some protein OS=Homo sapiens GN=G XY=1\nA\n"


_UNIPROT = ">sp|P12345|EX_HUMAN Example protein OS=Homo sapiens OX=9606 GN=ABC PE=1 SV=2\nACDE\n"


def test_unedited_parsed_entry_writes_raw_header_byte_exact():
    src = ">sp|P12345|EX_HUMAN  Example   protein\tOS=Homo sapiens  GN=ABC \nACDE\n"
    (parsed,) = read_fasta(io.StringIO(src))
    assert _write_str([parsed]) == src


def test_edited_structured_field_wins_over_raw_header():
    (parsed,) = read_fasta(io.StringIO(_UNIPROT))
    edited = dataclasses.replace(parsed, gname="XYZ")
    assert _write_str([edited]).splitlines()[0] == (
        ">sp|P12345|EX_HUMAN Example protein OS=Homo sapiens OX=9606 GN=XYZ PE=1 SV=2"
    )


def test_edited_identifier_wins_over_raw_header():
    (parsed,) = read_fasta(io.StringIO(">x some protein GN=A\nACDE\n"))
    edited = dataclasses.replace(parsed, identifier="DECOY_x")
    assert _write_str([edited]).splitlines()[0] == ">DECOY_x some protein GN=A"


def test_edited_extra_wins_over_raw_header():
    (parsed,) = read_fasta(io.StringIO(">x name FOO=1\nACDE\n"))
    edited = dataclasses.replace(parsed, extra={"FOO": "2"})
    assert _write_str([edited]).splitlines()[0] == ">x name FOO=2"


def test_cleared_field_stays_cleared_when_entry_has_no_name():
    # Found by Hypothesis: with no protein name the rebuild fell back to the
    # parsed (stale) description and re-added the cleared key from it.
    (parsed,) = read_fasta(io.StringIO(">x OS=Homo sapiens GN=A\nACDE\n"))
    assert _write_str([dataclasses.replace(parsed, gname=None)]).splitlines()[0] == ">x OS=Homo sapiens"
    (parsed,) = read_fasta(io.StringIO(">UPI0000000005 status=active\nACDE\n"))
    assert _write_str([dataclasses.replace(parsed, extra={})]).splitlines()[0] == ">UPI0000000005"


def test_cleared_pname_stays_cleared():
    (parsed,) = read_fasta(io.StringIO(">x Old name GN=A\nACDE\n"))
    assert _write_str([dataclasses.replace(parsed, pname=None)]).splitlines()[0] == ">x GN=A"


def test_edited_description_is_still_used_as_fallback():
    (parsed,) = read_fasta(io.StringIO(">x OS=Homo sapiens\nACDE\n"))
    edited = dataclasses.replace(parsed, description="New name OS=Homo sapiens")
    assert _write_str([edited]).splitlines()[0] == ">x New name OS=Homo sapiens"


@pytest.mark.parametrize(
    "change",
    [
        {"pname": "two\nlines"},
        {"os_name": "Homo\rsapiens"},
        {"extra": {"K": "a\nb"}},
        {"identifier": "a\nb"},
        {"identifier": "a b"},
        {"raw_header": "x\ny", "identifier": "x\ny"},
        {"sequence": "AC\n>DE"},
        {"sequence": "AC DE"},
        {"sequence": ">ACDE"},
        {"sequence": ";ACDE"},
    ],
)
def test_values_that_would_corrupt_the_file_raise(change):
    # Found by Hypothesis: a line break in a field was written as-is, so the
    # file read back with a different header or an extra entry.
    entry = dataclasses.replace(SequenceEntry(identifier="x", sequence="ACDE"), **change)
    with pytest.raises(FastaWriteError):
        _write_str([entry])


def test_gt_or_semicolon_inside_a_sequence_line_is_written():
    entry = SequenceEntry(identifier="x", sequence="AC>D;E")
    assert _write_str([entry]) == ">x\nAC>D;E\n"
    with pytest.raises(FastaWriteError):
        _write_str([entry], line_width=2)


@pytest.mark.parametrize(
    "change",
    [
        {"os_name": "Homo sapiens GN=FAKE"},
        {"pname": "Protein X=1 like"},
        {"gname": "A PE=3"},
        {"os_name": " Homo sapiens "},
        {"extra": {"bad key": "v"}},
        {"extra": {"": "v"}},
        {"extra": {"OS": "Mouse"}},
        {"extra": {"PE": "1"}},
        {"extra": {"K": "a OS=Mouse"}},
        {"os_name": "Human", "extra": {"OS": "Mouse"}},
    ],
)
def test_fields_that_would_read_back_differently_raise(change):
    entry = dataclasses.replace(SequenceEntry(identifier="x", sequence="ACDE"), **change)
    with pytest.raises(FastaWriteError) as info:
        _write_str([SequenceEntry(identifier="ok", sequence="A"), entry])
    assert info.value.index == 1
    assert info.value.hint


def test_key_like_text_inside_a_word_is_written():
    entry = SequenceEntry(identifier="x", sequence="ACDE", pname="Protein(EC=2.7.1)", os_name="Homo sapiens")
    out = _write_str([entry])
    assert out.splitlines()[0] == ">x Protein(EC=2.7.1) OS=Homo sapiens"
    (back,) = read_fasta(io.StringIO(out))
    assert (back.pname, back.os_name) == ("Protein(EC=2.7.1)", "Homo sapiens")


def test_description_only_entry_is_still_written():
    entry = SequenceEntry(identifier="x", sequence="ACDE", description="Some protein OS=Homo sapiens")
    assert _write_str([entry]).splitlines()[0] == ">x Some protein OS=Homo sapiens"


@pytest.mark.parametrize("width", [None, 60.0, "60", True])
def test_bad_line_width_raises_write_error(width):
    with pytest.raises(FastaWriteError):
        _write_str([SequenceEntry(identifier="x", sequence="ACDE")], line_width=width)
    with pytest.raises(FastaWriteError):
        _write_str([], line_width=width)


_MAGIC = {".gz": b"\x1f\x8b", ".bz2": b"BZh", ".xz": b"\xfd7zXZ\x00", ".GZ": b"\x1f\x8b"}


@pytest.mark.parametrize("suffix", list(_MAGIC))
def test_compressed_path_round_trip(tmp_path: Path, suffix: str) -> None:
    entries = read_fasta(io.StringIO(">sp|P12345|EX_HUMAN Example OS=Homo sapiens\nMKTIIALSYI\n>b\nPEPTIDE\n"))
    path = tmp_path / f"x.fasta{suffix}"
    write_fasta(entries, path)
    assert path.read_bytes().startswith(_MAGIC[suffix])
    assert read_fasta(path) == entries
    plain = tmp_path / "x.fasta"
    write_fasta(entries, plain)
    assert plain.read_bytes().startswith(b">")


def test_gz_output_is_reproducible(tmp_path: Path) -> None:
    entries = read_fasta(io.StringIO(">sp|P12345|EX_HUMAN Example\nMKTIIALSYI\n>b\nPEPTIDE\n"))
    path = tmp_path / "x.fasta.gz"
    write_fasta(entries, path)
    first = path.read_bytes()
    time.sleep(1.1)  # gzip stores whole seconds; a time-stamped header would now differ
    write_fasta(entries, path)
    assert path.read_bytes() == first
    assert read_fasta(path) == entries


def test_rcsb_entity_header_round_trips_verbatim():
    text = ">1MBA_1|Chain A|MYOGLOBIN|Aplysia limacina\nSLSAAEADLA\n"
    [parsed] = read_fasta(io.StringIO(text))
    assert _write_str([parsed], line_width=0) == text


def test_rcsb_entity_header_rebuild_keeps_the_accession():
    """Rebuilding rejoins the name with '|': a space would read back with no accession."""
    [parsed] = read_fasta(io.StringIO(">1MBA_1|Chain A|MYOGLOBIN|Aplysia limacina\nSLSAAEADLA\n"))
    rebuilt = _write_str([dataclasses.replace(parsed, raw_header="", description=None)], line_width=0)
    assert rebuilt == ">1MBA_1|Chain A|MYOGLOBIN|Aplysia limacina\nSLSAAEADLA\n"
    [again] = read_fasta(io.StringIO(rebuilt))
    assert (again.identifier, again.accession, again.description) == (
        parsed.identifier,
        parsed.accession,
        parsed.description,
    )


def test_rcsb_entity_header_keeps_an_edit():
    [parsed] = read_fasta(io.StringIO(">1MBA_1|Chain A|MYOGLOBIN|Aplysia limacina\nSLSAAEADLA\n"))
    out = _write_str([dataclasses.replace(parsed, gname="MB")], line_width=0)
    assert out.splitlines()[0] == ">1MBA_1|Chain A|MYOGLOBIN|Aplysia limacina GN=MB"
    [again] = read_fasta(io.StringIO(out))
    assert (again.identifier, again.accession, again.gname) == ("1MBA_1", "1MBA_1", "MB")


# --------------------------------------------------- bare accessions (issue #37)

_BARE = [
    ">NP_000549.1 hemoglobin subunit alpha [Homo sapiens]",
    (
        ">ENSP00000322421.5 pep chromosome:GRCh38:16:176680:177522:1 gene:ENSG00000206172.8 "
        "transcript:ENST00000320868.9 gene_biotype:protein_coding gene_symbol:HBA1"
    ),
    ">UniRef90_P69905 Hemoglobin subunit alpha n=12 Tax=Primates TaxID=9443 RepID=HBA_HUMAN",
]


@pytest.mark.parametrize("header", _BARE)
def test_bare_accession_header_round_trips_verbatim(header: str) -> None:
    text = f"{header}\nMVLSPADKTN\n"
    [parsed] = read_fasta(io.StringIO(text))
    assert _write_str([parsed], line_width=0) == text


@pytest.mark.parametrize("header", _BARE)
def test_bare_accession_header_rebuild_keeps_its_fields(header: str) -> None:
    """A rebuilt header writes the fields as UniProt keys and reads back to the same fields."""
    [parsed] = read_fasta(io.StringIO(f"{header}\nMVLSPADKTN\n"))
    rebuilt = _write_str([dataclasses.replace(parsed, raw_header="", description=None)], line_width=0)
    [again] = read_fasta(io.StringIO(rebuilt))
    for name in ("identifier", "accession", "pname", "os_name", "ncbi_tax_id", "gname", "extra"):
        assert getattr(again, name) == getattr(parsed, name), name
    # Stable: rebuilding the rebuilt entry changes nothing more.
    assert _write_str([dataclasses.replace(again, raw_header="", description=None)], line_width=0) == rebuilt


def test_ncbi_defline_rebuild_writes_the_organism_as_a_key():
    """The organism is written as ``OS=``; the brackets stay in ``pname`` as read."""
    [parsed] = read_fasta(io.StringIO(">NP_000549.1 hemoglobin subunit alpha [Homo sapiens]\nMVLS\n"))
    out = _write_str([dataclasses.replace(parsed, gname="HBA1")], line_width=0)
    assert out.splitlines()[0] == (">NP_000549.1 hemoglobin subunit alpha [Homo sapiens] OS=Homo sapiens GN=HBA1")
    [again] = read_fasta(io.StringIO(out))
    assert (again.accession, again.os_name, again.gname) == ("NP_000549.1", "Homo sapiens", "HBA1")


def test_uniref_rebuild_keeps_the_cluster_keys():
    """A rebuilt UniRef header writes ``n=``, ``Tax=``, ``TaxID=`` and ``RepID=`` as themselves."""
    header = ">UniRef90_P69905 Hemoglobin subunit alpha n=12 Tax=Primates TaxID=9443 RepID=HBA_HUMAN"
    [parsed] = read_fasta(io.StringIO(f"{header}\nMVLS\n"))
    rebuilt = _write_str([dataclasses.replace(parsed, raw_header="", description=None)], line_width=0)
    # None of the four is a typed field, so the rebuild is the original header again.
    assert rebuilt.splitlines()[0] == header


def test_uniref_extra_tax_key_round_trips():
    """``extra={"Tax": ...}`` on a UniRef id is written and read back as ``extra``."""
    entry = SequenceEntry(identifier="UniRef90_P69905", sequence="MVLS", extra={"Tax": "Primates"})
    written = _write_str([entry])
    assert written == ">UniRef90_P69905 Tax=Primates\nMVLS\n"
    [back] = read_fasta(io.StringIO(written))
    assert back.extra == {"Tax": "Primates"}
    assert back.os_name is None


def test_old_pdb_pipe_form_rebuild_unchanged():
    """The ``pdb|ENTRY|CHAIN`` form is not rejoined: its identifier must survive a rebuild."""
    [parsed] = read_fasta(io.StringIO(">pdb|1MBA|A Chain A, Myoglobin\nMKLVA\n"))
    rebuilt = _write_str([dataclasses.replace(parsed, raw_header="", description=None)], line_width=0)
    assert rebuilt == ">pdb|1MBA|A Chain A, Myoglobin\nMKLVA\n"
    [again] = read_fasta(io.StringIO(rebuilt))
    assert (again.identifier, again.accession) == ("pdb|1MBA|A", "1MBA_A")


_WHITESPACE = [" ", "\t", "\n", "\r", "\v", "\f", "\x1c", "\xa0", " "]


@pytest.mark.parametrize("ch", _WHITESPACE)
def test_whitespace_in_identifier_raises(ch):
    entry = SequenceEntry(identifier=f"a{ch}b", sequence="ACDE")
    with pytest.raises(FastaWriteError) as info:
        _write_str([entry])
    assert str(info.value) == f"Entry 0: SequenceEntry identifier {entry.identifier!r} contains whitespace"
    assert info.value.hint == "The identifier ends at the first whitespace; put the rest in pname or description"


@pytest.mark.parametrize("ch", _WHITESPACE)
def test_whitespace_in_sequence_raises(ch):
    entry = SequenceEntry(identifier="x", sequence=f"AC{ch}DE")
    with pytest.raises(FastaWriteError) as info:
        _write_str([entry])
    assert str(info.value) == "Entry 0: SequenceEntry 'x' sequence contains whitespace"
    assert info.value.hint == "Pass the residues only; the writer wraps the sequence itself"


def test_empty_sequence_is_written_as_header_only():
    assert _write_str([SequenceEntry(identifier="x", sequence="")]) == ">x\n"


# --------------------------------------------- Ensembl rebuild keeps its key:value run

_IGKV5_2 = Path(__file__).parent / "reference" / "ensembl_pep_igkv5_2.fasta"
_IGKV5_2_RUN = (
    "pep scaffold:GRCh38:HG2290_PATCH:6058:6610:1 gene:ENSG00000282172.1 transcript:ENST00000632585.1 "
    "gene_biotype:IG_V_gene transcript_biotype:IG_V_gene"
)
_IGKV5_2_NAME = "immunoglobulin kappa variable 5-2 [Source:HGNC Symbol;Acc:HGNC:5835]"


@pytest.mark.parametrize(
    ("change", "expected"),
    [
        ({"gname": "EDITED"}, f"{_IGKV5_2_RUN} gene_symbol:EDITED description:{_IGKV5_2_NAME}"),
        ({"pe": 1}, f"{_IGKV5_2_RUN} gene_symbol:IGKV5-2 description:{_IGKV5_2_NAME} PE=1"),
        ({"pname": "New name"}, f"{_IGKV5_2_RUN} gene_symbol:IGKV5-2 description:New name"),
        ({"gname": None}, f"{_IGKV5_2_RUN} description:{_IGKV5_2_NAME}"),
        ({"gname": "TWO WORDS"}, f"{_IGKV5_2_RUN} description:{_IGKV5_2_NAME} GN=TWO WORDS"),
    ],
)
def test_ensembl_rebuild_keeps_the_key_value_run(change, expected):
    """An edited Ensembl entry keeps its location, gene and transcript ids and biotypes.

    No field holds them, so the rebuild takes them from ``description`` and writes
    ``gene_symbol:`` and ``description:`` from ``gname`` and ``pname``.
    """
    (entry,) = read_fasta(_IGKV5_2)
    edited = dataclasses.replace(entry, **change)
    out = _write_str([edited], line_width=0)
    assert out.splitlines()[0] == f">ENSP00000487796.1 {expected}"
    (back,) = read_fasta(io.StringIO(out))
    for name in ("identifier", "accession", "pname", "gname", "pe"):
        assert getattr(back, name) == getattr(edited, name), name


def test_ensembl_rebuild_names_a_header_that_had_no_description_field():
    """A new ``pname`` on a header with no ``description:`` is written as ``description:``."""
    header = (
        ">ENSP00000322421.5 pep chromosome:GRCh38:16:176680:177522:1 gene:ENSG00000206172.8 "
        "transcript:ENST00000320868.9 gene_biotype:protein_coding gene_symbol:HBA1"
    )
    (entry,) = read_fasta(io.StringIO(f"{header}\nMVLS\n"))
    out = _write_str([dataclasses.replace(entry, pname="hemoglobin subunit alpha 1")], line_width=0)
    assert out.splitlines()[0] == f"{header} description:hemoglobin subunit alpha 1"
    (back,) = read_fasta(io.StringIO(out))
    assert (back.pname, back.gname) == ("hemoglobin subunit alpha 1", "HBA1")


def test_ensembl_rebuild_without_description_field_keeps_pname_as_the_run():
    """With no ``description:`` field, ``pname`` is the run itself and is written as it is."""
    header = ">ENSP00000322421.5 pep chromosome:GRCh38:16:176680:177522:1 gene:ENSG00000206172.8 gene_symbol:HBA1"
    (entry,) = read_fasta(io.StringIO(f"{header}\nMVLS\n"))
    out = _write_str([dataclasses.replace(entry, pe=1)], line_width=0)
    assert out.splitlines()[0] == f"{header} GN=HBA1 PE=1"
    (back,) = read_fasta(io.StringIO(out))
    assert (back.pname, back.gname, back.pe) == (entry.pname, "HBA1", 1)


def test_ensembl_rebuild_keeps_key_pairs_of_a_hand_built_description():
    """A ``KEY=value`` pair in a hand-built ``description`` that no field covers is still written."""
    entry = SequenceEntry(
        identifier="ENSP00000322421.5",
        sequence="MVLS",
        description="pep gene_symbol:HBA1 description:hemoglobin alpha 1 SRC=manual",
        pname="hemoglobin alpha 1",
        gname="HBA1",
    )
    out = _write_str([entry], line_width=0)
    assert out.splitlines()[0] == ">ENSP00000322421.5 pep gene_symbol:HBA1 description:hemoglobin alpha 1 SRC=manual"
    (back,) = read_fasta(io.StringIO(out))
    assert (back.pname, back.gname, back.extra) == ("hemoglobin alpha 1", "HBA1", {"SRC": "manual"})
