"""Tests for hpo-term-reader (synthetic fixtures; see examples/)."""
from __future__ import annotations

import importlib.util
import json
import math
import random
import sys
from pathlib import Path

import pytest
from hypothesis import given, settings, strategies as st
from inline_snapshot import snapshot

from clawbio.common import demo_runner

SKILL_DIR = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("hpo_term_reader", SKILL_DIR / "hpo_term_reader.py")
htr = importlib.util.module_from_spec(spec)
sys.modules["hpo_term_reader"] = htr
spec.loader.exec_module(htr)

EX = SKILL_DIR / "examples"


@pytest.fixture(scope="module")
def onto():
    return htr.parse_obo(EX / "synthetic_hp.obo")


@pytest.fixture(scope="module")
def ic_counts(onto):
    return htr.gene_ic(onto, htr.load_gene_annotations(EX / "synthetic_genes_to_phenotype.txt"))


def test_obsolete_resolved_via_replaced_by(onto, ic_counts):
    """Known answer from the fixture's OBO record: HP:9000199 is_obsolete, replaced_by HP:9000101."""
    rows, rej = htr.read_terms([("HP:9000199", "observed")], onto, *ic_counts)
    assert not rej
    assert rows[0]["hpo_id"] == "HP:9000101" and rows[0]["input_id"] == "HP:9000199"


def test_real_structural_category_ids(onto):
    """Source: HPO hp.obo, HP:0003593 'Infantile onset' is under Onset (HP:0003674)."""
    assert htr.category(onto, "HP:0003593") == "onset"
    assert htr.category(onto, "HP:0000006") == "inheritance"
    assert htr.category(onto, "HP:9000102") == "phenotypic_abnormality"


def test_malformed_and_unknown_rejected(onto, ic_counts):
    rows, rej = htr.read_terms([("HP:12", "observed"), ("HP:9999999", "observed")], onto, *ic_counts)
    assert rows == [] and len(rej) == 2


def test_redundant_ancestor_flagged(onto, ic_counts):
    rows, _ = htr.read_terms([("HP:9000101", "observed"), ("HP:9000102", "observed")], onto, *ic_counts)
    by = {r["hpo_id"]: r for r in rows}
    assert by["HP:9000101"]["redundant_with"] == "HP:9000102"
    assert by["HP:9000102"]["redundant_with"] == ""


def test_ic_monotone_down_the_hierarchy(onto, ic_counts):
    """Property: a child term never has lower IC than its parent (true-path propagation)."""
    ic, _ = ic_counts
    for t in onto.terms.values():
        for p in t.parents:
            if ic.get(t.id) is not None and ic.get(p) is not None:
                assert ic[t.id] >= ic[p] - 1e-12


def test_zero_annotation_ic_is_none_not_inf(onto, ic_counts):
    ic, counts = ic_counts
    zero = [t for t in onto.terms if counts.get(t, 0) == 0]
    assert zero and all(ic[t] is None for t in zero)


def test_output_independent_of_input_order(onto, ic_counts):
    """Property: shuffling the input never changes the normalised table."""
    raw = htr.parse_input(EX / "synthetic_proband_hpo.txt")
    base, _ = htr.read_terms(raw, onto, *ic_counts)
    rng = random.Random(7)
    for _ in range(20):
        shuffled = raw[:]
        rng.shuffle(shuffled)
        assert htr.read_terms(shuffled, onto, *ic_counts)[0] == base


def test_demo_end_to_end(tmp_path):
    assert htr.main(["--demo", "--output", str(tmp_path)]) == 0
    for f in ["report.md", "result.json", "tables/hpo_terms.csv",
              "reproducibility/commands.sh", "reproducibility/environment.yml",
              "reproducibility/checksums.sha256"]:
        assert (tmp_path / f).exists(), f
    res = json.loads((tmp_path / "result.json").read_text())
    assert res["summary"]["observed_phenotypic_abnormalities"] == 3  # 9000101 (via obsolete 9000199), 9000102, 9000103
    assert res["summary"]["excluded"] == 1
    assert "It is not a medical device" in (tmp_path / "report.md").read_text()
    assert str(tmp_path) not in (tmp_path / "report.md").read_text()
    assert res["reference_provenance"]["hpo_obo"]["sha256"]
    cmds = (tmp_path / "reproducibility" / "commands.sh").read_text()
    assert "$OUTPUT_DIR" in cmds and "/home/" not in cmds


@given(text=st.text(min_size=0, max_size=25))
@settings(deadline=None)
def test_arbitrary_strings_never_accepted_unless_valid_hpo(text, onto, ic_counts):
    """Property (Hypothesis): only regex-valid, ontology-known IDs enter accepted terms."""
    rows, rej = htr.read_terms([(text, "observed")], onto, *ic_counts)
    known = text in onto.terms or text in onto.alt_index
    if not htr.HPO_ID.match(text) or not known:
        assert rows == [] and len(rej) == 1
    else:
        assert len(rows) == 1


# ── High/medium regressions: alt IDs, duplicates, silent IC loss, audit fields ──

META_OBO = """format-version: 1.2
data-version: test
[Term]
id: HP:0000001
name: All
[Term]
id: HP:0000118
name: Phenotypic abnormality
is_a: HP:0000001
[Term]
id: HP:0000005
name: Mode of inheritance
is_a: HP:0000001
[Term]
id: HP:0000006
name: Autosomal dominant inheritance
is_a: HP:0000005
[Term]
id: HP:9000001
name: SYNTHETIC phenotype
is_a: HP:0000118
"""

G2P_HEADER = "ncbi_gene_id\tgene_symbol\thpo_id\thpo_name\tfrequency\tdisease_id\n"


def test_alt_id_is_not_reported_as_an_obsolete_term(tmp_path):
    obo = tmp_path / "alt.obo"
    obo.write_text(META_OBO + "[Term]\nid: HP:9000002\nname: CURRENT\nis_a: HP:0000118\nalt_id: HP:9000003\n")
    onto = htr.parse_obo(obo)
    rows, rejected = htr.read_terms([("HP:9000003", "observed")], onto, {}, {})
    assert not rejected
    row = rows[0]
    assert row["hpo_id"] == "HP:9000002"
    assert row["matched_via"] == "alt_id"
    assert row["is_obsolete"] is False
    assert row["replaced_by"] == ""
    assert row["input_id"] == "HP:9000003"
    assert row["input_ids"] == "HP:9000003"


def test_obsolete_and_current_duplicate_is_order_independent(onto, ic_counts):
    first = htr.read_terms([("HP:9000199", "observed"), ("HP:9000101", "observed")], onto, *ic_counts)[0]
    second = htr.read_terms([("HP:9000101", "observed"), ("HP:9000199", "observed")], onto, *ic_counts)[0]
    assert first == second
    row = first[0]
    assert row["hpo_id"] == "HP:9000101"
    assert row["is_obsolete"] is True
    assert row["replaced_by"] == "HP:9000101"
    assert row["input_id"] == "HP:9000101"
    assert row["input_ids"] == "HP:9000101;HP:9000199"
    assert row["replaced_from"] == "HP:9000199"
    assert row["matched_via"] == "multiple"


def test_observed_and_excluded_conflict_is_flagged(onto, ic_counts):
    rows, _ = htr.read_terms([("HP:9000101", "observed"), ("HP:9000101", "excluded")], onto, *ic_counts)
    assert {r["status"] for r in rows} == {"observed", "excluded"}
    assert all(r["conflict"] == "observed_and_excluded" for r in rows)


def test_metadata_terms_get_null_ic(tmp_path):
    obo = tmp_path / "meta.obo"
    obo.write_text(META_OBO)
    g2p = tmp_path / "genes.txt"
    g2p.write_text(
        G2P_HEADER
        + "1\tG1\tHP:0000006\tAutosomal dominant inheritance\t-\tD1\n"
        + "2\tG2\tHP:9000001\tSYNTHETIC phenotype\t-\tD2\n"
    )
    onto = htr.parse_obo(obo)
    ic, counts = htr.gene_ic(onto, htr.load_gene_annotations(g2p))
    rows, _ = htr.read_terms([("HP:0000006", "observed")], onto, ic, counts)
    assert rows[0]["category"] == "inheritance"
    assert rows[0]["n_annotated_genes"] == 1
    assert rows[0]["ic"] is None


def test_exact_ic_known_answer(tmp_path):
    """Known answer from the documented Resnik formula: -ln(2/3) for 2 of 3 genes."""
    obo = tmp_path / "two.obo"
    obo.write_text(
        "format-version: 1.2\n"
        "data-version: test\n"
        "[Term]\nid: HP:0000001\nname: All\n"
        "[Term]\nid: HP:0000118\nname: Phenotypic abnormality\nis_a: HP:0000001\n"
        "[Term]\nid: HP:9000001\nname: SYNTHETIC phenotype\nis_a: HP:0000118\n"
    )
    g2p = tmp_path / "genes.txt"
    g2p.write_text(
        G2P_HEADER
        + "1\tG1\tHP:9000001\tSYNTHETIC phenotype\t-\tD1\n"
        + "2\tG2\tHP:9000001\tSYNTHETIC phenotype\t-\tD2\n"
        + "3\tG3\tHP:0000118\tPhenotypic abnormality\t-\tD3\n"
    )
    ic, counts = htr.gene_ic(htr.parse_obo(obo), htr.load_gene_annotations(g2p))
    assert counts["HP:0000118"] == 3
    assert counts["HP:9000001"] == 2
    assert ic["HP:9000001"] == pytest.approx(math.log(3 / 2))


def test_invalid_annotation_header_fails_cleanly(tmp_path, capsys):
    bad = tmp_path / "bad.txt"
    bad.write_text("gene\tterm\nG1\tHP:9000101\n")
    terms = tmp_path / "terms.txt"
    terms.write_text("HP:9000101\n")
    rc = htr.main([
        "--input", str(terms), "--hpo-obo", str(EX / "synthetic_hp.obo"),
        "--gene-annotations", str(bad), "--output", str(tmp_path / "out"),
    ])
    assert rc == 2
    assert "hpo_id" in capsys.readouterr().err


def test_no_phenotype_annotations_fails_cleanly(tmp_path, capsys):
    obo = tmp_path / "meta.obo"
    obo.write_text(META_OBO)
    g2p = tmp_path / "genes.txt"
    g2p.write_text(G2P_HEADER + "1\tG1\tHP:0000006\tAutosomal dominant inheritance\t-\tD1\n")
    terms = tmp_path / "terms.txt"
    terms.write_text("HP:0000006\n")
    rc = htr.main([
        "--input", str(terms), "--hpo-obo", str(obo),
        "--gene-annotations", str(g2p), "--output", str(tmp_path / "out"),
    ])
    assert rc == 2
    assert "HP:0000118" in capsys.readouterr().err


def test_phenopacket_input_parses_excluded(tmp_path):
    packet = tmp_path / "case.json"
    packet.write_text(json.dumps({"phenotypicFeatures": [
        {"type": {"id": "HP:9000101"}, "excluded": False},
        {"type": {"id": "HP:9000201"}, "excluded": True},
    ]}))
    assert htr.parse_input(packet) == [("HP:9000101", "observed"), ("HP:9000201", "excluded")]


def test_csv_input_parses_status(tmp_path):
    table = tmp_path / "terms.csv"
    table.write_text("hpo_id,status\nHP:9000101,observed\nHP:9000201,excluded\n")
    assert htr.parse_input(table) == [("HP:9000101", "observed"), ("HP:9000201", "excluded")]


def test_checksums_cover_the_reproducibility_bundle(tmp_path):
    assert htr.main(["--demo", "--output", str(tmp_path)]) == 0
    text = (tmp_path / "reproducibility" / "checksums.sha256").read_text()
    assert "reproducibility/commands.sh" in text
    assert "reproducibility/environment.yml" in text


@given(ids=st.lists(
    st.sampled_from(["HP:9000101", "HP:9000102", "HP:9000103", "HP:0003593", "HP:9000201", "HP:9000199"]),
    min_size=1, max_size=8,
))
@settings(deadline=None)
def test_read_terms_is_order_independent_hypothesis(ids, onto, ic_counts):
    base, _ = htr.read_terms([(tid, "observed") for tid in ids], onto, *ic_counts)
    reverse, _ = htr.read_terms([(tid, "observed") for tid in reversed(ids)], onto, *ic_counts)
    assert reverse == base


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    assert demo_runner.demo_outputs("hpo-term-reader", tmp_path, float_digits=6) == snapshot({'report.md': """\
# HPO Term Reader Report

**Input**: synthetic_proband_hpo.txt (SYNTHETIC DEMO)  \n\
**HPO release**: synthetic-demo-2026-12-05; annotations sha256:ff62d55842c6  \n\
**Generated**: <TIMESTAMP>

| hpo_id | label | status | category | IC | note |
|---|---|---|---|---|---|
| HP:0003593 | Infantile onset | observed | onset | n/a | metadata, not used for cell-type mapping |
| HP:9000101 | SYNTHETIC seizure | observed | phenotypic_abnormality | 1.407 | resolved from obsolete HP:9000199; ancestor of HP:9000102 |
| HP:9000102 | SYNTHETIC focal seizure | observed | phenotypic_abnormality | 3.199 |  |
| HP:9000103 | SYNTHETIC developmental delay | observed | phenotypic_abnormality | 1.589 |  |
| HP:9000201 | SYNTHETIC cardiomyopathy | excluded | phenotypic_abnormality | 1.589 |  |

## Summary

3 observed phenotypic abnormalities accepted; 1 excluded; 1 alt/obsolete IDs resolved; 0 conflicting term(s); 0 rejected.

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "skill": "hpo-term-reader",
  "version": "0.1.0",
  "generated_utc": "<TIMESTAMP>",
  "demo": true,
  "input": "synthetic_proband_hpo.txt",
  "hpo_version": "synthetic-demo-2026-12-05",
  "gene_annotations_sha256": "ff62d55842c6e69b395fba832ba4070aa986b39e9903f993d4cd0174fe7750e9",
  "gene_annotations_version": "sha256:ff62d55842c6",
  "reference_provenance": {
    "input": {
      "file": "synthetic_proband_hpo.txt",
      "sha256": "c4fc00e776b86925c6c22fca6a738233731dfa3c6a648b038ba2e562c16666ad"
    },
    "hpo_obo": {
      "file": "synthetic_hp.obo",
      "sha256": "6f4a26513a06dfa5ab30dabb72a7f469794daa4cca4a1541b764d18e6b45be33"
    },
    "gene_annotations": {
      "file": "synthetic_genes_to_phenotype.txt",
      "sha256": "ff62d55842c6e69b395fba832ba4070aa986b39e9903f993d4cd0174fe7750e9"
    }
  },
  "summary": {
    "accepted": 5,
    "observed_phenotypic_abnormalities": 3,
    "excluded": 1,
    "replaced_obsolete_or_alt": 1,
    "conflicts": 0,
    "rejected": 0
  },
  "terms": [
    {
      "hpo_id": "HP:0003593",
      "label": "Infantile onset",
      "status": "observed",
      "category": "onset",
      "is_obsolete": false,
      "replaced_by": "",
      "replaced_from": "",
      "input_id": "HP:0003593",
      "input_ids": "HP:0003593",
      "matched_via": "current",
      "redundant_with": "",
      "n_annotated_genes": 0,
      "ic": null,
      "source_version": "synthetic-demo-2026-12-05",
      "conflict": ""
    },
    {
      "hpo_id": "HP:9000101",
      "label": "SYNTHETIC seizure",
      "status": "observed",
      "category": "phenotypic_abnormality",
      "is_obsolete": true,
      "replaced_by": "HP:9000101",
      "replaced_from": "HP:9000199",
      "input_id": "HP:9000199",
      "input_ids": "HP:9000199",
      "matched_via": "obsolete_replaced",
      "redundant_with": "HP:9000102",
      "n_annotated_genes": 12,
      "ic": 1.40691,
      "source_version": "synthetic-demo-2026-12-05",
      "conflict": ""
    },
    {
      "hpo_id": "HP:9000102",
      "label": "SYNTHETIC focal seizure",
      "status": "observed",
      "category": "phenotypic_abnormality",
      "is_obsolete": false,
      "replaced_by": "",
      "replaced_from": "",
      "input_id": "HP:9000102",
      "input_ids": "HP:9000102",
      "matched_via": "current",
      "redundant_with": "",
      "n_annotated_genes": 2,
      "ic": 3.19867,
      "source_version": "synthetic-demo-2026-12-05",
      "conflict": ""
    },
    {
      "hpo_id": "HP:9000103",
      "label": "SYNTHETIC developmental delay",
      "status": "observed",
      "category": "phenotypic_abnormality",
      "is_obsolete": false,
      "replaced_by": "",
      "replaced_from": "",
      "input_id": "HP:9000103",
      "input_ids": "HP:9000103",
      "matched_via": "current",
      "redundant_with": "",
      "n_annotated_genes": 10,
      "ic": 1.58923,
      "source_version": "synthetic-demo-2026-12-05",
      "conflict": ""
    },
    {
      "hpo_id": "HP:9000201",
      "label": "SYNTHETIC cardiomyopathy",
      "status": "excluded",
      "category": "phenotypic_abnormality",
      "is_obsolete": false,
      "replaced_by": "",
      "replaced_from": "",
      "input_id": "HP:9000201",
      "input_ids": "HP:9000201",
      "matched_via": "current",
      "redundant_with": "",
      "n_annotated_genes": 10,
      "ic": 1.58923,
      "source_version": "synthetic-demo-2026-12-05",
      "conflict": ""
    }
  ],
  "rejected": [],
  "disclaimer": "ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."
}\
""", 'tables/hpo_terms.csv': """\
hpo_id,label,status,category,is_obsolete,replaced_by,replaced_from,input_id,input_ids,matched_via,redundant_with,n_annotated_genes,ic,source_version,conflict
HP:0003593,Infantile onset,observed,onset,False,,,HP:0003593,HP:0003593,current,,0,,synthetic-demo-2026-12-05,
HP:9000101,SYNTHETIC seizure,observed,phenotypic_abnormality,True,HP:9000101,HP:9000199,HP:9000199,HP:9000199,obsolete_replaced,HP:9000102,12,1.40691,synthetic-demo-2026-12-05,
HP:9000102,SYNTHETIC focal seizure,observed,phenotypic_abnormality,False,,,HP:9000102,HP:9000102,current,,2,3.19867,synthetic-demo-2026-12-05,
HP:9000103,SYNTHETIC developmental delay,observed,phenotypic_abnormality,False,,,HP:9000103,HP:9000103,current,,10,1.58923,synthetic-demo-2026-12-05,
HP:9000201,SYNTHETIC cardiomyopathy,excluded,phenotypic_abnormality,False,,,HP:9000201,HP:9000201,current,,10,1.58923,synthetic-demo-2026-12-05,
"""})
