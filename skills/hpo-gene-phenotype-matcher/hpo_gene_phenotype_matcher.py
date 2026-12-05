#!/usr/bin/env python3
"""HPO Gene-Phenotype Matcher: phenotype similarity and mode-of-inheritance consistency.

For each candidate gene, scores how well the HPO phenotypes of its known diseases
(OMIM / Orphanet / DECIPHER, as annotated in HPO's phenotype.hpoa) match the
proband's HPO terms (Resnik best-match average, proband -> disease, maximised over
the gene's diseases), converts the score to a genome-wide percentile, and checks
the variant's genotype class against the diseases' modes of inheritance.

Only HPO release files are used; no OMIM-licensed files are read or bundled.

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

try:
    from clawbio.common.report import DISCLAIMER, skill_version
    from clawbio.common.reproducibility import (
        ReproCommand,
        ReproPath,
        write_checksums,
        write_environment_yml,
        write_portable_commands_sh,
    )
except ImportError:  # pragma: no cover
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

ROOT_PHENOTYPE = "HP:0000118"
MOI_ROOTS = {"AD": "HP:0000006", "AR": "HP:0000007", "XL": "HP:0001417"}
POINTS = {"percentile_strong": 99.0, "points_strong": 2.0,
          "percentile_moderate": 90.0, "points_moderate": 1.0}  # experimental defaults
HPO_ID = re.compile(r"^HP:\d{7}$")


# --------------------------------------------------------------------- ontology (minimal OBO)
@dataclass
class MatcherOntology:
    names: dict[str, str]
    parents: dict[str, list[str]]
    replaced_by: dict[str, str]
    alt: dict[str, str]
    version: str
    _anc: dict[str, frozenset[str]] = field(default_factory=dict)

    def resolve(self, tid: str) -> str | None:
        tid = self.alt.get(tid, tid)
        tid = self.replaced_by.get(tid, tid)
        return tid if tid in self.names else None

    def ancestors(self, tid: str) -> frozenset[str]:
        if tid not in self._anc:
            seen: set[str] = set()
            stack = [tid]
            while stack:
                t = stack.pop()
                if t not in seen:
                    seen.add(t)
                    stack.extend(self.parents.get(t, []))
            self._anc[tid] = frozenset(seen)
        return self._anc[tid]


def parse_obo_matcher(path: Path) -> MatcherOntology:
    names: dict[str, str] = {}
    parents: dict[str, list[str]] = {}
    replaced: dict[str, str] = {}
    alt: dict[str, str] = {}
    version, cur, in_term = "unknown", None, False
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if line.startswith("data-version:") and version == "unknown":
            version = line.split(":", 1)[1].strip()
        if line.startswith("["):
            in_term, cur = line == "[Term]", None
            continue
        if not in_term or ":" not in line:
            continue
        key, val = line.split(":", 1)
        val = val.split(" ! ")[0].strip()
        if key == "id":
            cur = val
            names[cur] = ""
            parents[cur] = []
        elif cur is None:
            continue
        elif key == "name":
            names[cur] = val
        elif key == "is_a":
            parents[cur].append(val.split()[0])
        elif key == "replaced_by":
            replaced[cur] = val.split()[0]
        elif key == "alt_id":
            alt[val.split()[0]] = cur
    return MatcherOntology(names, parents, replaced, alt, version)


# --------------------------------------------------------------------- annotations
@dataclass
class Annotations:
    disease_terms: dict[str, set[str]]
    disease_moi: dict[str, set[str]]
    disease_name: dict[str, str]
    gene_diseases: dict[str, set[str]]
    gene_id_symbol: dict[str, str] = field(default_factory=dict)


def normalise_gene_id(value: str) -> str:
    """Normalise NCBI/Ensembl gene IDs for joining candidate gene_id values."""
    value = (value or "").strip()
    for prefix in ("NCBIGene:", "GeneID:"):
        if value.lower().startswith(prefix.lower()):
            value = value[len(prefix):]
            break
    if value.upper().startswith("ENSG") and "." in value:
        return value.split(".", 1)[0].upper()
    return value


def load_annotations(hpoa: Path, g2d: Path, onto: MatcherOntology) -> Annotations:
    dterms: dict[str, set[str]] = {}
    dmoi: dict[str, set[str]] = {}
    dname: dict[str, str] = {}
    with hpoa.open(encoding="utf-8") as fh:
        reader = csv.DictReader((r for r in fh if not r.startswith("#")), delimiter="\t")
        fields = set(reader.fieldnames or [])
        missing = {"database_id", "hpo_id", "aspect"} - fields
        if missing:
            raise ValueError(
                f"{hpoa.name} is not a phenotype.hpoa table (missing {', '.join(sorted(missing))})"
            )
        for row in reader:
            if (row.get("qualifier") or "").strip().upper() == "NOT":
                continue
            d = (row.get("database_id") or "").strip()
            t = (row.get("hpo_id") or "").strip()
            aspect = (row.get("aspect") or "").strip()
            if not d or not t:
                continue
            rt = onto.resolve(t)
            if rt is None:
                continue
            dname.setdefault(d, (row.get("disease_name") or "").strip())
            if aspect == "P" and ROOT_PHENOTYPE in onto.ancestors(rt):
                dterms.setdefault(d, set()).add(rt)
            elif aspect == "I":
                anc = onto.ancestors(rt)
                for label, root in MOI_ROOTS.items():
                    if root in anc:
                        dmoi.setdefault(d, set()).add(label)
    if not dterms:
        raise ValueError(f"{hpoa.name} has no disease phenotype annotations")
    gd: dict[str, set[str]] = {}
    gid_map: dict[str, str] = {}
    with g2d.open(encoding="utf-8") as fh:
        reader = csv.DictReader((r for r in fh if not r.startswith("#")), delimiter="\t")
        fields = set(reader.fieldnames or [])
        missing = {"gene_symbol", "disease_id"} - fields
        if missing:
            raise ValueError(
                f"{g2d.name} is not a genes_to_disease table (missing {', '.join(sorted(missing))})"
            )
        for row in reader:
            sym = (row.get("gene_symbol") or "").strip()
            d = (row.get("disease_id") or "").strip()
            gid = normalise_gene_id(row.get("ncbi_gene_id") or "")
            if gid and sym:
                gid_map.setdefault(gid, sym)
            if sym and d in dterms:
                gd.setdefault(sym, set()).add(d)
    if not gd:
        raise ValueError(f"{g2d.name} has no gene-to-disease links to annotated diseases")
    return Annotations(dterms, dmoi, dname, gd, gid_map)


# --------------------------------------------------------------------- similarity
class Similarity:
    """Resnik best-match average (proband -> disease) with disease-frequency IC."""

    def __init__(self, onto: MatcherOntology, ann: Annotations):
        self.onto, self.ann = onto, ann
        self.closure: dict[str, frozenset[str]] = {}
        counts: dict[str, int] = {}
        for d, terms in ann.disease_terms.items():
            clo = frozenset().union(*(onto.ancestors(t) for t in terms))
            self.closure[d] = clo
            for a in clo:
                counts[a] = counts.get(a, 0) + 1
        n = len(ann.disease_terms)
        self.ic = {a: -math.log(c / n) for a, c in counts.items()} if n else {}

    def term_disease(self, t: str, d: str) -> float:
        common = self.onto.ancestors(t) & self.closure[d]
        return max((self.ic.get(a, 0.0) for a in common), default=0.0)

    def bma(self, proband: list[str], d: str) -> float:
        return sum(self.term_disease(t, d) for t in proband) / len(proband) if proband else 0.0

    def gene_score(self, proband: list[str], gene: str, masked: set[str]) -> tuple[float, str | None]:
        if gene in masked:
            return 0.0, None
        best, best_d = -1.0, None
        for d in sorted(self.ann.gene_diseases.get(gene, ())):
            s = self.bma(proband, d)
            if s > best:
                best, best_d = s, d
        return (best, best_d) if best_d else (0.0, None)

    def matched_pairs(self, proband: list[str], d: str) -> list[dict]:
        pairs = []
        for t in proband:
            best = (0.0, "", "")
            for u in sorted(self.ann.disease_terms[d]):
                common = self.onto.ancestors(t) & self.onto.ancestors(u)
                mica = max(common, key=lambda a: (self.ic.get(a, 0.0), a), default="")
                s = self.ic.get(mica, 0.0) if mica else 0.0
                if s > best[0]:
                    best = (s, u, mica)
            pairs.append({"proband_term": t, "disease_term": best[1], "mica": best[2], "ic": round(best[0], 4)})
        return pairs


def percentile(value: float, population: list[float]) -> float:
    """Mid-rank percentile of value within population (0-100)."""
    if not population:
        return 0.0
    below = sum(1 for v in population if v < value)
    equal = sum(1 for v in population if v == value)
    return 100.0 * (below + 0.5 * equal) / len(population)


def points_for(pct: float) -> float:
    if pct >= POINTS["percentile_strong"]:
        return POINTS["points_strong"]
    if pct >= POINTS["percentile_moderate"]:
        return POINTS["points_moderate"]
    return 0.0


def moi_consistency(inheritance: str, mois: set[str]) -> str:
    inh = (inheritance or "unknown").strip().lower()
    if inh == "unknown" or not mois:
        return "UNKNOWN"
    if inh == "de_novo" or inh == "inherited_het":
        return "CONSISTENT" if mois & {"AD", "XL"} else "INCONSISTENT"
    if inh in {"biallelic_hom", "compound_het"}:
        return "CONSISTENT" if "AR" in mois else "INCONSISTENT"
    if inh == "hemizygous":
        return "CONSISTENT" if "XL" in mois else "INCONSISTENT"
    return "UNKNOWN"


# --------------------------------------------------------------------- inputs
def load_proband(path: Path, onto: MatcherOntology) -> list[str]:
    """Observed phenotypic-abnormality terms from hpo_terms.csv (hpo-term-reader) or a .txt list."""
    raw: list[tuple[str, str, str]] = []
    if path.suffix.lower() == ".csv":
        with path.open(encoding="utf-8") as fh:
            reader = csv.DictReader(fh)
            fields = set(reader.fieldnames or [])
            if "hpo_id" not in fields:
                raise ValueError(f"{path.name} has no hpo_id column")
            for row in reader:
                raw.append(((row.get("hpo_id") or "").strip(), (row.get("status") or "observed").strip(),
                            (row.get("category") or "").strip()))
    else:
        for line in path.read_text(encoding="utf-8").splitlines():
            line = line.split("#", 1)[0].strip()
            if line:
                raw.append((line.lstrip("!").strip(),
                            "excluded" if line.startswith("!") else "observed", ""))
    out = set()
    for tid, status, cat in raw:
        rt = onto.resolve(tid) if HPO_ID.match(tid) else None
        if status != "observed" or rt is None:
            continue
        if cat:
            if cat != "phenotypic_abnormality":
                continue
        elif ROOT_PHENOTYPE not in onto.ancestors(rt):
            continue
        out.add(rt)
    return sorted(out)


def term_table_versions(path: Path) -> set[str]:
    """Return the HPO release versions recorded by hpo-term-reader, if present."""
    if path.suffix.lower() != ".csv":
        return set()
    versions: set[str] = set()
    with path.open(encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        if not reader.fieldnames or "source_version" not in reader.fieldnames:
            return set()
        for row in reader:
            value = (row.get("source_version") or "").strip()
            if value:
                versions.add(value)
    return versions


def load_candidates(path: Path) -> list[dict]:
    with path.open(encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        fields = set(reader.fieldnames or [])
        if "variant_id" not in fields:
            raise ValueError(f"{path.name} has no variant_id column")
        rows = [dict(r) for r in reader]
    if not rows:
        raise ValueError(f"{path.name} has no candidates")
    return rows


def resolve_candidate_gene(candidate: dict, ann: Annotations) -> tuple[str, str]:
    """Resolve a candidate to a canonical gene key using gene_id first, then symbol."""
    sym = (candidate.get("gene_symbol") or "").strip()
    gid = normalise_gene_id(candidate.get("gene_id") or "")
    if gid and gid in ann.gene_id_symbol:
        canonical = ann.gene_id_symbol[gid]
        return canonical, "gene_id"
    if sym:
        return sym, "gene_symbol"
    return gid or (candidate.get("variant_id") or "").strip(), "unmatched"


# --------------------------------------------------------------------- core
def match(proband: list[str], candidates: list[dict], onto: MatcherOntology, ann: Annotations,
          masked: set[str], case_id: str, source_version: str, retrieved: str,
          source_files: str = "phenotype.hpoa; genes_to_disease.txt") -> dict:
    sim = Similarity(onto, ann)
    population = [sim.gene_score(proband, g, set())[0]
                  for g in sorted(ann.gene_diseases) if g not in masked]
    resolved = [(c, *resolve_candidate_gene(c, ann)) for c in candidates]
    genes: dict[str, dict] = {}
    for key in sorted({key for _, key, _source in resolved}):
        score, best_d = sim.gene_score(proband, key, masked)
        if key in masked:
            status = "GENE_MASKED"
        elif best_d is None:
            status = "NO_DISEASE_ANNOTATION"
        else:
            status = "OK"
        pct = percentile(score, population) if status == "OK" else None
        mois = set() if key in masked else set().union(*(ann.disease_moi.get(d, set()) for d in ann.gene_diseases.get(key, ())))
        genes[key] = {
            "gene_symbol": key, "similarity": round(score, 4), "percentile": None if pct is None else round(pct, 2),
            "points_P": points_for(pct) if pct is not None else 0.0, "status": status,
            "best_disease": best_d or "", "best_disease_name": ann.disease_name.get(best_d, "") if best_d else "",
            "n_diseases": 0 if key in masked else len(ann.gene_diseases.get(key, ())),
            "disease_moi": ";".join(sorted(mois)),
            "matched_pairs": sim.matched_pairs(proband, best_d) if best_d else [],
        }
    moi_rows, evidence = [], []
    for c, key, _source in sorted(resolved, key=lambda item: item[0].get("variant_id", "")):
        g = genes[key]
        mois = set(filter(None, g["disease_moi"].split(";")))
        moi_rows.append({"variant_id": c["variant_id"], "gene_symbol": key,
                         "inheritance": c.get("inheritance", "unknown") or "unknown",
                         "disease_moi": g["disease_moi"], "moi_status": moi_consistency(c.get("inheritance", ""), mois)})
        evidence.append({
            "case_id": case_id, "variant_id": c["variant_id"], "block": "P", "field": "hpo_similarity_percentile",
            "raw_value": "" if g["percentile"] is None else g["percentile"],
            "rule": (f"percentile>={POINTS['percentile_strong']:g}:+{POINTS['points_strong']:g}; "
                     f">={POINTS['percentile_moderate']:g}:+{POINTS['points_moderate']:g}; else 0"),
            "points": g["points_P"], "status": g["status"],
            "source": f"HPO annotations (best disease {g['best_disease'] or 'none'})",
            "source_version": source_version, "query_or_file": source_files,
            "retrieved_at": retrieved})
    return {"genes": genes, "moi": moi_rows, "evidence": evidence, "n_population": len(population),
            "case_id": case_id, "masked_genes": sorted(masked)}


# --------------------------------------------------------------------- outputs
EVIDENCE_COLS = ["case_id", "variant_id", "block", "field", "raw_value", "rule", "points", "status",
                 "source", "source_version", "query_or_file", "retrieved_at"]


def _csv(path: Path, rows: list[dict], cols: list[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if r.get(k) is None else r.get(k)) for k in cols})


def write_outputs(out: Path, res: dict, proband: list[str], onto: MatcherOntology, version: str,
                  repro_args: list, demo: bool, input_label: str, provenance: dict,
                  hpoa_version: str) -> None:
    tables = out / "tables"
    tables.mkdir(parents=True, exist_ok=True)
    gene_cols = ["gene_symbol", "similarity", "percentile", "points_P", "status", "best_disease",
                 "best_disease_name", "n_diseases", "disease_moi", "matched_pairs"]
    gene_rows = []
    for g in res["genes"].values():
        row = dict(g)
        row["matched_pairs"] = ";".join(
            f"{p['proband_term']}->{p['disease_term']}({p['mica']},{p['ic']})"
            for p in g["matched_pairs"] if p["ic"] > 0 and p["disease_term"]
        )
        gene_rows.append(row)
    files = [tables / "gene_phenotype_match.csv", tables / "moi_consistency.csv", tables / "evidence_rows.csv"]
    _csv(files[0], gene_rows, gene_cols)
    _csv(files[1], res["moi"], ["variant_id", "gene_symbol", "inheritance", "disease_moi", "moi_status"])
    _csv(files[2], res["evidence"], EVIDENCE_COLS)
    ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    result = {"skill": "hpo-gene-phenotype-matcher", "version": _version(), "generated_utc": ts, "demo": demo,
              "input": input_label, "hpo_version": version, "hpoa_version": hpoa_version,
              "case_id": res["case_id"], "masked_genes": res["masked_genes"],
              "reference_provenance": provenance,
              "proband_terms": proband, "null_population_genes": res["n_population"], "thresholds": POINTS,
              "genes": res["genes"], "moi": res["moi"], "disclaimer": DISCLAIMER}
    (out / "result.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
    lines = ["# HPO Gene-Phenotype Matcher Report", "",
             f"**Input**: {input_label}{' (SYNTHETIC DEMO)' if demo else ''}  ",
             f"**HPO annotations**: {version} (phenotype.hpoa {hpoa_version})  ",
             f"**Proband terms**: {', '.join(f'{t} ({onto.names.get(t, '')})' for t in proband)}  ",
             f"**Null population**: {res['n_population']} genes with annotated diseases  ", "",
             "| gene | best disease | similarity | percentile | points_P | disease MOI | status |",
             "|---|---|---|---|---|---|---|"]
    for g in res["genes"].values():
        pct = "-" if g["percentile"] is None else f"{g['percentile']:.1f}"
        lines.append(f"| {g['gene_symbol']} | {g['best_disease'] or '-'} | {g['similarity']:.3f} | {pct} | "
                     f"{g['points_P']:+g} | {g['disease_moi'] or '-'} | {g['status']} |")
    lines += ["", "## Inheritance consistency", "", "| variant | gene | genotype | disease MOI | status |", "|---|---|---|---|---|"]
    lines += [f"| {m['variant_id']} | {m['gene_symbol']} | {m['inheritance']} | {m['disease_moi'] or '-'} | {m['moi_status']} |"
              for m in res["moi"]]
    lines += ["", "## Top matched phenotype pairs", ""]
    for g in res["genes"].values():
        matches = [p for p in g["matched_pairs"] if p["ic"] > 0 and p["disease_term"]]
        if matches:
            top = max(matches, key=lambda p: p["ic"])
            lines.append(f"- **{g['gene_symbol']}**: proband `{top['proband_term']}` ({onto.names.get(top['proband_term'], '')}) "
                         f"matches disease term `{top['disease_term']}` ({onto.names.get(top['disease_term'], '')}); "
                         f"MICA `{top['mica']}` ({onto.names.get(top['mica'], '')}), IC {top['ic']}")
    lines += ["", "Genes without annotated diseases score 0 (not negative): they may be undescribed disease genes.",
              "Points thresholds are experimental defaults.", "", f"*{DISCLAIMER}*", ""]
    (out / "report.md").write_text("\n".join(lines), encoding="utf-8")
    files += [out / "result.json", out / "report.md"]
    repro = out / "reproducibility"
    repro.mkdir(exist_ok=True)
    if write_portable_commands_sh is not None:
        commands = write_portable_commands_sh(
            out,
            ReproCommand(
                script_path=Path("skills/hpo-gene-phenotype-matcher/hpo_gene_phenotype_matcher.py"),
                args=repro_args,
                comment="Replay this ClawBio hpo-gene-phenotype-matcher run",
            ),
            repo_root=REPO_ROOT,
        )
        environment = write_environment_yml(out, "clawbio-hpo-gene-phenotype-matcher", [])
        write_checksums([*files, commands, environment], out, anchor=out)


# --------------------------------------------------------------------- CLI
def hpoa_release(path: Path) -> str:
    """Read the #version comment from a phenotype.hpoa file."""
    with path.open(encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#version:"):
                return line.split(":", 1)[1].strip()
            if not line.startswith("#"):
                break
    return "unknown"


def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    p = argparse.ArgumentParser(description="HPO gene-phenotype matching + MOI consistency (ClawBio).")
    p.add_argument("--input", type=Path, help="hpo_terms.csv from hpo-term-reader, or a .txt HPO list")
    p.add_argument("--candidates", type=Path)
    p.add_argument("--hpo-obo", type=Path)
    p.add_argument("--phenotype-hpoa", type=Path)
    p.add_argument("--genes-to-disease", type=Path)
    p.add_argument("--hpo-snapshot", type=Path, help="Directory with hp.obo, phenotype.hpoa, genes_to_disease.txt")
    p.add_argument("--mask-genes", default="", help="Comma-separated gene symbols to treat as unannotated")
    p.add_argument("--case-id", default="CASE")
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--demo", action="store_true")
    a = p.parse_args(argv)
    if a.demo:
        a.input, a.candidates = EXAMPLES / "synthetic_proband_hpo.txt", EXAMPLES / "synthetic_candidates.csv"
        a.hpo_obo, a.phenotype_hpoa = EXAMPLES / "synthetic_hp.obo", EXAMPLES / "synthetic_phenotype.hpoa"
        a.genes_to_disease, a.case_id = EXAMPLES / "synthetic_genes_to_disease.txt", "SYNTHETIC_CASE_01"
    if a.hpo_snapshot:
        a.hpo_obo = a.hpo_obo or a.hpo_snapshot / "hp.obo"
        a.phenotype_hpoa = a.phenotype_hpoa or a.hpo_snapshot / "phenotype.hpoa"
        a.genes_to_disease = a.genes_to_disease or a.hpo_snapshot / "genes_to_disease.txt"
    if not all([a.input, a.candidates, a.hpo_obo, a.phenotype_hpoa, a.genes_to_disease]):
        p.error("need --input, --candidates and HPO files (--hpo-snapshot or individual paths), or --demo")
    try:
        onto = parse_obo_matcher(a.hpo_obo)
        version = onto.version
        if a.hpo_snapshot and (a.hpo_snapshot / "RELEASE").exists():
            version = (a.hpo_snapshot / "RELEASE").read_text().strip()
        table_versions = term_table_versions(a.input)
        if table_versions and table_versions != {onto.version}:
            p.error(
                f"hpo_terms.csv was produced with HPO release {sorted(table_versions)}, "
                f"but --hpo-obo is {onto.version!r}; use the same release"
            )
        ann = load_annotations(a.phenotype_hpoa, a.genes_to_disease, onto)
        proband = load_proband(a.input, onto)
        masked = {g.strip() for g in a.mask_genes.split(",") if g.strip()}
        retrieved = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        hpoa_version = hpoa_release(a.phenotype_hpoa)
        res = match(proband, load_candidates(a.candidates), onto, ann, masked, a.case_id, version, retrieved,
                    source_files=f"{a.phenotype_hpoa.name}; {a.genes_to_disease.name}")
    except (OSError, ValueError) as exc:
        print(f"hpo-gene-phenotype-matcher: {exc}", file=sys.stderr)
        return 2
    a.output.mkdir(parents=True, exist_ok=True)
    provenance = {
        "input": _file_prov(a.input),
        "candidates": _file_prov(a.candidates),
        "hpo_obo": _file_prov(a.hpo_obo),
        "phenotype_hpoa": _file_prov(a.phenotype_hpoa),
        "genes_to_disease": _file_prov(a.genes_to_disease),
    }
    if ReproPath is not None:
        if a.demo:
            repro_args = ["--demo", "--output", ReproPath(a.output, anchor="output_dir")]
            if a.mask_genes:
                repro_args += ["--mask-genes", a.mask_genes]
        else:
            repro_args = ["--input", ReproPath(a.input, anchor="auto"),
                          "--candidates", ReproPath(a.candidates, anchor="auto"),
                          "--hpo-obo", ReproPath(a.hpo_obo, anchor="auto"),
                          "--phenotype-hpoa", ReproPath(a.phenotype_hpoa, anchor="auto"),
                          "--genes-to-disease", ReproPath(a.genes_to_disease, anchor="auto"),
                          "--case-id", a.case_id,
                          "--output", ReproPath(a.output, anchor="output_dir")]
            if a.mask_genes:
                repro_args += ["--mask-genes", a.mask_genes]
    else:  # pragma: no cover
        repro_args = argv
    write_outputs(a.output, res, proband, onto, version, repro_args, a.demo, a.input.name, provenance,
                  hpoa_version=hpoa_version)
    print(f"hpo-gene-phenotype-matcher: {len(res['genes'])} genes scored -> {a.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
