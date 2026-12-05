#!/usr/bin/env python3
"""HPO Term Reader: validate and normalise a proband's HPO terms.

Resolves obsolete IDs, attaches labels, separates phenotypic abnormalities from
onset / inheritance / modifier terms, flags redundant ancestor terms, keeps
excluded terms, and computes gene-based Information Content from a pinned HPO
release (hp.obo + genes_to_phenotype.txt).

ClawBio is a research and educational tool. It is not a medical device and does
not provide clinical diagnoses.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
import sys
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parent
REPO_ROOT = SKILL_DIR.parent.parent
EXAMPLES = SKILL_DIR / "examples"

try:  # ClawBio shared helpers (available inside the ClawBio repo)
    from clawbio.common.report import DISCLAIMER, skill_version
    from clawbio.common.reproducibility import (
        ReproCommand,
        ReproPath,
        write_checksums,
        write_environment_yml,
        write_portable_commands_sh,
    )
except ImportError:  # pragma: no cover - standalone fallback
    DISCLAIMER = ("ClawBio is a research and educational tool. It is not a medical device and does "
                  "not provide clinical diagnoses. Consult a healthcare professional before making "
                  "any medical decisions.")
    ReproCommand = ReproPath = write_checksums = write_environment_yml = write_portable_commands_sh = skill_version = None


def _file_prov(path: Path | None) -> dict | None:
    if path is None or not path.exists():
        return None
    return {"file": path.name, "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}


def _version() -> str:
    """Skill version from SKILL.md metadata.version (single source of truth)."""
    if skill_version is not None:
        return skill_version(__file__)
    import re as _re
    m = _re.search(r'version:\s*"([^"]+)"', (Path(__file__).resolve().parent / "SKILL.md").read_text(encoding="utf-8"))
    return m.group(1) if m else "unknown"

HPO_ID = re.compile(r"^HP:\d{7}$")
ROOT_PHENOTYPE = "HP:0000118"   # Phenotypic abnormality
ROOT_INHERITANCE = "HP:0000005"  # Mode of inheritance
ROOT_MODIFIER = "HP:0012823"    # Clinical modifier
ROOT_ONSET = "HP:0003674"       # Onset (under Clinical modifier > Clinical course)


# --------------------------------------------------------------------- ontology
@dataclass
class Term:
    id: str
    name: str = ""
    parents: list[str] = field(default_factory=list)
    is_obsolete: bool = False
    replaced_by: str | None = None
    alt_ids: list[str] = field(default_factory=list)


@dataclass
class Ontology:
    terms: dict[str, Term]
    version: str
    alt_index: dict[str, str]
    _anc: dict[str, frozenset[str]] = field(default_factory=dict)

    def resolve_id(self, tid: str) -> str | None:
        if tid in self.terms:
            return tid
        return self.alt_index.get(tid)

    def ancestors(self, tid: str) -> frozenset[str]:
        """is_a closure including the term itself."""
        if tid in self._anc:
            return self._anc[tid]
        seen: set[str] = set()
        stack = [tid]
        while stack:
            t = stack.pop()
            if t in seen:
                continue
            seen.add(t)
            term = self.terms.get(t)
            if term:
                stack.extend(term.parents)
        res = frozenset(seen)
        self._anc[tid] = res
        return res


def parse_obo(path: Path) -> Ontology:
    terms: dict[str, Term] = {}
    version = "unknown"
    cur: Term | None = None
    in_term = False
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if line.startswith("data-version:") and version == "unknown":
            version = line.split(":", 1)[1].strip()
        if line.startswith("["):
            if cur is not None:
                terms[cur.id] = cur
            in_term = line == "[Term]"
            cur = None
            continue
        if not in_term or not line or ":" not in line:
            continue
        key, val = line.split(":", 1)
        val = val.split(" ! ")[0].strip()
        if key == "id":
            cur = Term(id=val)
        elif cur is None:
            continue
        elif key == "name":
            cur.name = val
        elif key == "is_a":
            cur.parents.append(val.split()[0])
        elif key == "is_obsolete":
            cur.is_obsolete = val.lower() == "true"
        elif key == "replaced_by":
            cur.replaced_by = val.split()[0]
        elif key == "alt_id":
            cur.alt_ids.append(val.split()[0])
    if cur is not None:
        terms[cur.id] = cur
    alt_index = {a: t.id for t in terms.values() for a in t.alt_ids}
    return Ontology(terms=terms, version=version, alt_index=alt_index)


def load_gene_annotations(path: Path) -> dict[str, set[str]]:
    """hpo_id -> set of gene symbols (direct annotations) from genes_to_phenotype.txt."""
    ann: dict[str, set[str]] = {}
    with path.open(encoding="utf-8") as fh:
        reader = csv.DictReader((r for r in fh if not r.startswith("#")), delimiter="\t")
        fields = set(reader.fieldnames or [])
        missing = {"hpo_id", "gene_symbol"} - fields
        if missing:
            raise ValueError(
                f"{path.name} is not a genes_to_phenotype table (missing {', '.join(sorted(missing))})"
            )
        for row in reader:
            hid, sym = row.get("hpo_id", "").strip(), row.get("gene_symbol", "").strip()
            if hid and sym:
                ann.setdefault(hid, set()).add(sym)
    if not ann:
        raise ValueError(f"{path.name} has no gene-to-HPO annotations")
    return ann


def gene_ic(onto: Ontology, ann: dict[str, set[str]]) -> tuple[dict[str, float | None], dict[str, int]]:
    """Gene-based IC with annotations propagated up is_a (true-path rule).

    IC(t) = -ln(n_genes(t) / N), N = genes with >= 1 annotation under Phenotypic abnormality.
    Terms with zero annotated genes get IC = None (never infinity).
    """
    genes_per_term: dict[str, set[str]] = {}
    for hid, genes in ann.items():
        rid = onto.resolve_id(hid)
        if rid is None:
            continue
        for a in onto.ancestors(rid):
            genes_per_term.setdefault(a, set()).update(genes)
    n_total = len(genes_per_term.get(ROOT_PHENOTYPE, set()))
    if n_total == 0:
        raise ValueError(
            "no genes annotated under HP:0000118 (Phenotypic abnormality); check the ontology and gene annotations"
        )
    counts = {t: len(g) for t, g in genes_per_term.items()}
    ic: dict[str, float | None] = {}
    for t in onto.terms:
        n = counts.get(t, 0)
        ic[t] = (-math.log(n / n_total)) if (n > 0 and n_total > 0) else None
    return ic, counts


def category(onto: Ontology, tid: str) -> str:
    anc = onto.ancestors(tid)
    if ROOT_ONSET in anc:
        return "onset"
    if ROOT_INHERITANCE in anc:
        return "inheritance"
    if ROOT_PHENOTYPE in anc:
        return "phenotypic_abnormality"
    if ROOT_MODIFIER in anc:
        return "modifier"
    return "other"


# --------------------------------------------------------------------- input
def parse_input(path: Path) -> list[tuple[str, str]]:
    """Return [(raw_id, status)] with status in {observed, excluded}."""
    suffix = path.suffix.lower()
    out: list[tuple[str, str]] = []
    if suffix == ".json":
        data = json.loads(path.read_text(encoding="utf-8"))
        for feat in data.get("phenotypicFeatures", []):
            tid = (feat.get("type") or {}).get("id", "")
            out.append((tid.strip(), "excluded" if feat.get("excluded") else "observed"))
    elif suffix in {".csv", ".tsv"}:
        delim = "\t" if suffix == ".tsv" else ","
        with path.open(encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter=delim):
                status = (row.get("status") or "observed").strip().lower()
                out.append((row.get("hpo_id", "").strip(), "excluded" if status == "excluded" else "observed"))
    else:
        for raw in path.read_text(encoding="utf-8").splitlines():
            line = raw.split("#", 1)[0].strip()
            if not line:
                continue
            status = "observed"
            if line.startswith("!"):
                status, line = "excluded", line[1:].strip()
            out.append((line, status))
    return out


# --------------------------------------------------------------------- core
def read_terms(raw: list[tuple[str, str]], onto: Ontology, ic: dict, counts: dict) -> tuple[list[dict], list[dict]]:
    """Normalise input terms. Returns (accepted_rows, rejected_rows).

    Inputs resolving to the same (current term, status) are grouped with a
    deterministic primary input: current ID first, then alt ID, then obsolete
    ID. IC is reported only for phenotypic abnormality terms; onset,
    inheritance and modifier terms are metadata and get `ic = null`.
    """
    groups: dict[tuple[str, str], list[dict]] = {}
    rejected: list[dict] = []
    for tid, status in raw:
        if not HPO_ID.match(tid):
            rejected.append({"input": tid, "reason": "malformed HPO ID (expected HP:nnnnnnn)"})
            continue
        source = onto.terms.get(tid)
        if source is None:
            rid = onto.alt_index.get(tid)
            if rid is None:
                rejected.append({"input": tid, "reason": "not found in pinned HPO release"})
                continue
            groups.setdefault((rid, status), []).append(
                {"input_id": tid, "kind": "alt_id", "replaced_by": ""})
            continue
        if source.is_obsolete:
            if not source.replaced_by or source.replaced_by not in onto.terms:
                rejected.append({"input": tid, "reason": "obsolete with no replaced_by"})
                continue
            rid = source.replaced_by
            groups.setdefault((rid, status), []).append(
                {"input_id": tid, "kind": "obsolete", "replaced_by": rid})
            continue
        groups.setdefault((tid, status), []).append(
            {"input_id": tid, "kind": "current", "replaced_by": ""})
    rows: list[dict] = []
    for (rid, status), inputs in groups.items():
        term = onto.terms[rid]
        kinds = {item["kind"] for item in inputs}
        current = sorted(item["input_id"] for item in inputs if item["kind"] == "current")
        alt = sorted(item["input_id"] for item in inputs if item["kind"] == "alt_id")
        obsolete = sorted(item["input_id"] for item in inputs if item["kind"] == "obsolete")
        input_id = (current or alt or obsolete)[0]
        matched_via = ("current" if kinds == {"current"} else
                       "alt_id" if kinds == {"alt_id"} else
                       "obsolete_replaced" if kinds == {"obsolete"} else "multiple")
        cat = category(onto, rid)
        ic_val = ic.get(rid)
        if cat != "phenotypic_abnormality":
            ic_val = None
        rows.append({
            "hpo_id": rid, "label": term.name, "status": status, "category": cat,
            "is_obsolete": "obsolete" in kinds,
            "replaced_by": rid if "obsolete" in kinds else "",
            "replaced_from": ";".join(obsolete),
            "input_id": input_id,
            "input_ids": ";".join(sorted({item["input_id"] for item in inputs})),
            "matched_via": matched_via,
            "redundant_with": "",
            "n_annotated_genes": counts.get(rid, 0),
            "ic": None if ic_val is None else round(ic_val, 6),
            "source_version": onto.version,
            "conflict": "",
        })
    status_rank = {"observed": 0, "excluded": 1}
    rows.sort(key=lambda r: (status_rank.get(r["status"], 2), r["hpo_id"]))
    by_rid_status = {(r["hpo_id"], r["status"]) for r in rows}
    conflicting = {
        r["hpo_id"] for r in rows
        if (r["hpo_id"], "observed") in by_rid_status and (r["hpo_id"], "excluded") in by_rid_status
    }
    for r in rows:
        if r["hpo_id"] in conflicting:
            r["conflict"] = "observed_and_excluded"
    observed = [r["hpo_id"] for r in rows if r["status"] == "observed" and r["category"] == "phenotypic_abnormality"]
    for r in rows:
        if r["status"] != "observed" or r["category"] != "phenotypic_abnormality":
            continue
        children = sorted(o for o in observed if o != r["hpo_id"] and r["hpo_id"] in onto.ancestors(o))
        r["redundant_with"] = ";".join(children)
    return rows, sorted(rejected, key=lambda r: r["input"])


# --------------------------------------------------------------------- outputs
COLUMNS = ["hpo_id", "label", "status", "category", "is_obsolete", "replaced_by", "replaced_from",
           "input_id", "input_ids", "matched_via", "redundant_with", "n_annotated_genes", "ic",
           "source_version", "conflict"]


def write_outputs(out: Path, rows: list[dict], rejected: list[dict], onto: Ontology,
                  input_label: str, repro_args: list, demo: bool, provenance: dict) -> None:
    (out / "tables").mkdir(parents=True, exist_ok=True)
    table = out / "tables" / "hpo_terms.csv"
    with table.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=COLUMNS)
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if r[k] is None else r[k]) for k in COLUMNS})
    ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    n_obs = sum(1 for r in rows if r["status"] == "observed" and r["category"] == "phenotypic_abnormality")
    replaced = sum(1 for r in rows if r["matched_via"] != "current")
    conflicts = len({r["hpo_id"] for r in rows if r["conflict"]})
    ann_sha = (provenance.get("gene_annotations") or {}).get("sha256", "")
    ann_version = f"sha256:{ann_sha[:12]}" if ann_sha else "unknown"
    result = {
        "skill": "hpo-term-reader", "version": _version(), "generated_utc": ts, "demo": demo,
        "input": input_label, "hpo_version": onto.version,
        "gene_annotations_sha256": ann_sha, "gene_annotations_version": ann_version,
        "reference_provenance": provenance,
        "summary": {"accepted": len(rows), "observed_phenotypic_abnormalities": n_obs,
                    "excluded": sum(1 for r in rows if r["status"] == "excluded"),
                    "replaced_obsolete_or_alt": replaced, "conflicts": conflicts,
                    "rejected": len(rejected)},
        "terms": rows, "rejected": rejected, "disclaimer": DISCLAIMER,
    }
    (out / "result.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
    ann_suffix = f"; annotations sha256:{ann_sha[:12]}" if ann_sha else ""
    lines = ["# HPO Term Reader Report", "",
             f"**Input**: {input_label}{' (SYNTHETIC DEMO)' if demo else ''}  ",
             f"**HPO release**: {onto.version}{ann_suffix}  ", f"**Generated**: {ts}", "",
             "| hpo_id | label | status | category | IC | note |", "|---|---|---|---|---|---|"]
    for r in rows:
        notes = []
        if r["is_obsolete"]:
            notes.append(f"resolved from obsolete {r['replaced_from'] or r['input_id']}")
        if r["matched_via"] in ("alt_id", "multiple") and not r["is_obsolete"]:
            notes.append(f"matched via alt_id {r['input_ids']}")
        if r["conflict"]:
            notes.append(f"conflict: {r['conflict']}")
        if r["redundant_with"]:
            notes.append(f"ancestor of {r['redundant_with']}")
        if r["category"] != "phenotypic_abnormality":
            notes.append("metadata, not used for cell-type mapping")
        ic = "n/a" if r["ic"] is None else f"{r['ic']:.3f}"
        lines.append(f"| {r['hpo_id']} | {r['label']} | {r['status']} | {r['category']} | {ic} | {'; '.join(notes)} |")
    if rejected:
        lines += ["", "## Rejected inputs", "", "| input | reason |", "|---|---|"]
        lines += [f"| {r['input']} | {r['reason']} |" for r in rejected]
    lines += ["", "## Summary", "",
              f"{n_obs} observed phenotypic abnormalities accepted; "
              f"{result['summary']['excluded']} excluded; {replaced} alt/obsolete IDs resolved; "
              f"{conflicts} conflicting term(s); {len(rejected)} rejected.", "", f"*{DISCLAIMER}*", ""]
    (out / "report.md").write_text("\n".join(lines), encoding="utf-8")
    _write_repro(out, repro_args, [table, out / "result.json", out / "report.md"])


def _write_repro(out: Path, repro_args: list, files: list[Path]) -> None:
    repro = out / "reproducibility"
    repro.mkdir(parents=True, exist_ok=True)
    if write_portable_commands_sh is not None:
        commands = write_portable_commands_sh(
            out,
            ReproCommand(
                script_path=Path("skills/hpo-term-reader/hpo_term_reader.py"),
                args=repro_args,
                comment="Replay this ClawBio hpo-term-reader run",
            ),
            repo_root=REPO_ROOT,
        )
        environment = write_environment_yml(out, "clawbio-hpo-term-reader", [])
        write_checksums([*files, commands, environment], out, anchor=out)
    else:  # pragma: no cover
        (repro / "commands.sh").write_text("#!/usr/bin/env bash\n# standalone fallback\n", encoding="utf-8")
        (repro / "environment.yml").write_text("name: clawbio-hpo-term-reader\ndependencies:\n  - python>=3.12\n", encoding="utf-8")
        (repro / "checksums.sha256").write_text(
            "".join(f"{hashlib.sha256(f.read_bytes()).hexdigest()}  {f.relative_to(out)}\n" for f in files),
            encoding="utf-8")


# --------------------------------------------------------------------- CLI
def run(input_path: Path, obo: Path, g2p: Path, out: Path, repro_args: list, demo: bool) -> dict:
    onto = parse_obo(obo)
    ic, counts = gene_ic(onto, load_gene_annotations(g2p))
    rows, rejected = read_terms(parse_input(input_path), onto, ic, counts)
    out.mkdir(parents=True, exist_ok=True)
    provenance = {"input": _file_prov(input_path), "hpo_obo": _file_prov(obo), "gene_annotations": _file_prov(g2p)}
    write_outputs(out, rows, rejected, onto, input_path.name, repro_args, demo, provenance)
    return {"rows": rows, "rejected": rejected}


def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    p = argparse.ArgumentParser(description="Validate and normalise HPO terms (ClawBio).")
    p.add_argument("--input", type=Path, help="HPO list (.txt), table (.csv/.tsv) or Phenopacket (.json)")
    p.add_argument("--hpo-obo", type=Path, help="Pinned hp.obo")
    p.add_argument("--gene-annotations", type=Path, help="Pinned genes_to_phenotype.txt")
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--demo", action="store_true", help="Run on bundled SYNTHETIC data")
    a = p.parse_args(argv)
    if a.demo:
        a.input = EXAMPLES / "synthetic_proband_hpo.txt"
        a.hpo_obo = EXAMPLES / "synthetic_hp.obo"
        a.gene_annotations = EXAMPLES / "synthetic_genes_to_phenotype.txt"
    if not (a.input and a.hpo_obo and a.gene_annotations):
        p.error("--input, --hpo-obo and --gene-annotations are required (or use --demo)")
    if ReproPath is not None:
        if a.demo:
            repro_args = ["--demo", "--output", ReproPath(a.output, anchor="output_dir")]
        else:
            repro_args = ["--input", ReproPath(a.input, anchor="auto"), "--hpo-obo", ReproPath(a.hpo_obo, anchor="auto"),
                          "--gene-annotations", ReproPath(a.gene_annotations, anchor="auto"),
                          "--output", ReproPath(a.output, anchor="output_dir")]
    else:  # pragma: no cover
        repro_args = argv
    try:
        res = run(a.input, a.hpo_obo, a.gene_annotations, a.output, repro_args, a.demo)
    except (OSError, ValueError) as exc:
        print(f"hpo-term-reader: {exc}", file=sys.stderr)
        return 2
    print(f"hpo-term-reader: {len(res['rows'])} accepted, {len(res['rejected'])} rejected -> {a.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
