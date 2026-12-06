#!/usr/bin/env python3
"""Cell-Type Variant Weighter: block-T evidence for candidate variants.

Scores how specifically each candidate's gene is expressed in the cell types that
hpo-celltype-mapper linked to the proband's phenotypes (IC-weighted mean EWCE
specificity), ranks that score against every expressed gene in the same atlas
(percentile), and converts it into bounded points with explicit statuses.

ClawBio is a research and educational tool. It is not a medical device and does
not provide clinical diagnoses.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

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

DEFAULTS = {"percentile_strong": 95.0, "points_strong": 2.0, "percentile_moderate": 80.0,
            "points_moderate": 1.0, "concentration": 0.5, "points_unrelated": -1.0}  # experimental
EVIDENCE_COLS = ["case_id", "variant_id", "block", "field", "raw_value", "rule", "points", "status",
                 "source", "source_version", "query_or_file", "retrieved_at", "hpo_ids", "cell_types", "q_values"]


class WeighterAtlas:
    def __init__(self, path: Path, min_expr: float = 1.0):
        vals: dict[str, dict[str, float]] = {}
        gene_ids: dict[str, str] = {}
        with path.open(encoding="utf-8") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            fields = reader.fieldnames or []
            col = next((c for c in ("nTPM", "nCPM", "TPM", "value") if c in fields), None)
            if col is None:
                raise ValueError(f"no expression column in {path.name}")
            for row in reader:
                sym, ct = (row.get("Gene name") or "").strip(), (row.get("Cell type") or "").strip()
                gid = normalise_gene_id(row.get("Gene") or "")
                try:
                    v = float(row.get(col) or "")
                except (TypeError, ValueError):
                    continue
                if sym and ct:
                    d = vals.setdefault(sym, {})
                    d[ct] = d.get(ct, 0.0) + v
                    if gid:
                        gene_ids.setdefault(sym, gid)
        self.cell_types = sorted({c for d in vals.values() for c in d})
        ci = {c: i for i, c in enumerate(self.cell_types)}
        genes = sorted(vals)
        mat = np.zeros((len(genes), len(self.cell_types)))
        for gi, g in enumerate(genes):
            for c, v in vals[g].items():
                mat[gi, ci[c]] = v
        keep = mat.sum(axis=1) >= min_expr
        self.genes = [g for g, k in zip(genes, keep) if k]
        self.spec = mat[keep] / mat[keep].sum(axis=1, keepdims=True)
        self.index = {g: i for i, g in enumerate(self.genes)}
        self.gene_ids: dict[str, int] = {}
        for i, g in enumerate(self.genes):
            gid = gene_ids.get(g)
            if gid:
                self.gene_ids.setdefault(gid, i)
        self.sha256 = hashlib.sha256(path.read_bytes()).hexdigest()
        self.label = path.name


def normalise_gene_id(value: str) -> str:
    """Normalise an Ensembl-style gene ID by dropping its version suffix."""
    value = (value or "").strip()
    if value.upper().startswith("ENSG") and "." in value:
        return value.split(".", 1)[0].upper()
    return value


def resolve_candidate_gene(candidate: dict, atlas: WeighterAtlas) -> tuple[str, int | None, str]:
    """Return (output gene key, atlas row index, match source).

    Join on the stable gene ID first, then on the gene symbol. When resolved,
    the key is the atlas's canonical symbol; an unmatched candidate keeps its
    own symbol, gene ID or variant ID so it is still reported.
    """
    sym = (candidate.get("gene_symbol") or "").strip()
    gid = normalise_gene_id(candidate.get("gene_id") or "")
    if gid and gid in atlas.gene_ids:
        gi = atlas.gene_ids[gid]
        return atlas.genes[gi], gi, "gene_id"
    if sym and sym in atlas.index:
        return sym, atlas.index[sym], "gene_symbol"
    return sym or gid or (candidate.get("variant_id") or "").strip(), None, "unmatched"


def compute_term_weights(terms: list[str], ic: dict[str, float]) -> tuple[dict[str, float], dict[str, str], bool]:
    """Return (omega, dropped, fallback).

    No IC table means equal weights, the documented optional-input behaviour.
    With an IC table, only finite positive ICs count; missing, zero, negative
    and non-finite terms are dropped. If no term has a positive IC, equal
    weights are used and `fallback` is True.
    """
    if not terms:
        return {}, {}, False
    if not ic:
        return {t: 1.0 / len(terms) for t in terms}, {}, False
    usable: dict[str, float] = {}
    dropped: dict[str, str] = {}
    for term in terms:
        if term not in ic:
            dropped[term] = "missing_ic"
            continue
        value = ic[term]
        if not math.isfinite(value):
            dropped[term] = "invalid_ic"
        elif value > 0:
            usable[term] = value
        elif value == 0:
            dropped[term] = "zero_ic"
        else:
            dropped[term] = "negative_ic"
    if not usable:
        return {t: 1.0 / len(terms) for t in terms}, {}, True
    total = sum(usable.values())
    return {t: usable[t] / total for t in terms if t in usable}, dropped, False


def load_celltypes(path: Path) -> dict[str, list[str]]:
    sig: dict[str, list[str]] = {}
    with path.open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            t = row["hpo_id"].strip()
            sig.setdefault(t, [])
            if row.get("status") == "SIGNIFICANT" and row.get("cell_type"):
                sig[t].append(row["cell_type"].strip())
    return sig


def load_celltype_q(path: Path) -> dict[str, dict[str, float]]:
    """Return {hpo_id: {cell_type: q_value}} from the mapper output."""
    q: dict[str, dict[str, float]] = {}
    with path.open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if row.get("status") != "SIGNIFICANT" or not row.get("cell_type"):
                continue
            try:
                value = float(row.get("q_value") or "")
            except (TypeError, ValueError):
                continue
            q.setdefault(row["hpo_id"].strip(), {})[row["cell_type"].strip()] = value
    return q


def load_celltype_atlas(path: Path) -> set[str]:
    """Return the atlas basenames recorded in the mapper output."""
    with path.open(encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        if not reader.fieldnames or "atlas" not in reader.fieldnames:
            raise ValueError(f"{path.name} has no 'atlas' column; cannot verify atlas consistency")
        atlases = set()
        for row in reader:
            value = (row.get("atlas") or "").strip()
            if value:
                atlases.add(Path(value).name)
    if not atlases:
        raise ValueError(f"{path.name} has no atlas values; cannot verify atlas consistency")
    return atlases


def load_ic(path: Path | None) -> dict[str, float]:
    if not path or not path.exists() or path.suffix.lower() != ".csv":
        return {}
    out = {}
    with path.open(encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            try:
                out[row["hpo_id"].strip()] = float(row.get("ic") or "")
            except ValueError:
                pass
    return out


def percentile(value: float, population: np.ndarray) -> float:
    below = float((population < value).sum())
    equal = float((population == value).sum())
    return 100.0 * (below + 0.5 * equal) / len(population)


def weigh(candidates: list[dict], celltypes: dict[str, list[str]], ic: dict[str, float], atlas: WeighterAtlas,
          params: dict, case_id: str, version: str, retrieved: str,
          q_values: dict[str, dict[str, float]] | None = None,
          query_or_file: str = "celltypes_per_phenotype.csv") -> dict:
    contributing = {t: [c for c in cts if c in atlas.cell_types] for t, cts in celltypes.items()}
    contributing = {t: cts for t, cts in contributing.items() if cts}
    omega, ic_dropped, ic_fallback = compute_term_weights(sorted(contributing), ic)
    used = {t: contributing[t] for t in omega}
    relevant = sorted({c for cts in used.values() for c in cts})
    genes_out: dict[str, dict] = {}
    if used:
        wvec = np.zeros(len(atlas.cell_types))
        for t, cts in used.items():
            for c in cts:
                wvec[atlas.cell_types.index(c)] += omega[t] / len(cts)
        ct_all = atlas.spec @ wvec
    else:
        ct_all = None
    rel_idx = [atlas.cell_types.index(c) for c in relevant]
    resolved = [(c, *resolve_candidate_gene(c, atlas)) for c in candidates]
    for _c, key, gi, _match in resolved:
        if key in genes_out:
            continue
        row = {"gene_symbol": key, "ct_score": None, "percentile": None, "top_relevant_cell_type": "",
               "top_relevant_share": None, "top_overall_cell_type": "", "top_overall_share": None,
               "points_T": 0.0, "status": ""}
        if not used:
            row["status"] = "NO_CELL_TYPE_CONTEXT"
        elif gi is None:
            row["status"] = "GENE_NOT_IN_ATLAS"
        else:
            s = atlas.spec[gi]
            score = float(ct_all[gi])
            pct = percentile(score, ct_all)
            top = int(np.argmax(s))
            top_ct = atlas.cell_types[top]
            top_rel = int(np.argmax(s[rel_idx])) if rel_idx else None
            off_target = top_ct not in relevant and float(s[top]) >= params["concentration"]
            row.update({"ct_score": round(score, 5), "percentile": round(pct, 2),
                        "top_relevant_cell_type": relevant[top_rel] if top_rel is not None else "",
                        "top_relevant_share": round(float(s[rel_idx[top_rel]]), 3) if top_rel is not None else None,
                        "top_overall_cell_type": top_ct, "top_overall_share": round(float(s[top]), 3)})
            if off_target:
                row["points_T"], row["status"] = params["points_unrelated"], "CONCENTRATED_UNRELATED"
            elif pct >= params["percentile_strong"]:
                row["points_T"], row["status"] = params["points_strong"], "OK"
            elif pct >= params["percentile_moderate"]:
                row["points_T"], row["status"] = params["points_moderate"], "OK"
            else:
                row["status"] = "OK"
        genes_out[key] = row
    genes_out = dict(sorted(genes_out.items()))
    detail_pairs = [(t, c) for t in sorted(used) for c in used[t]]
    hpo_ids = ";".join(t for t, _ in detail_pairs)
    detail_cell_types = ";".join(c for _, c in detail_pairs)
    q_str = ";".join(
        "" if q_values is None or c not in q_values.get(t, {}) else f"{q_values[t][c]:g}"
        for t, c in detail_pairs
    )
    evidence = []
    rule = (f"top cell type unrelated & share>={params['concentration']:g}:{params['points_unrelated']:g}; "
            f"percentile>={params['percentile_strong']:g}:+{params['points_strong']:g}; "
            f">={params['percentile_moderate']:g}:+{params['points_moderate']:g}; else 0")
    for c, key, _gi, _match in sorted(resolved, key=lambda item: item[0]["variant_id"]):
        g = genes_out[key]
        evidence.append({"case_id": case_id, "variant_id": c["variant_id"], "block": "T",
                         "field": "celltype_specificity_percentile",
                         "raw_value": "" if g["percentile"] is None else g["percentile"], "rule": rule,
                         "points": g["points_T"], "status": g["status"],
                         "source": f"{atlas.label} x {query_or_file} ({', '.join(relevant) or 'none'})",
                         "source_version": version, "query_or_file": query_or_file,
                         "retrieved_at": retrieved, "hpo_ids": hpo_ids,
                         "cell_types": detail_cell_types, "q_values": q_str})
    return {"genes": genes_out, "evidence": evidence, "relevant": relevant, "omega": omega,
            "ic_dropped": ic_dropped, "ic_fallback": ic_fallback, "n_background": len(atlas.genes)}


def _csv(path: Path, rows: list[dict], cols: list[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if r.get(k) is None else r.get(k)) for k in cols})


def write_outputs(out: Path, res: dict, atlas: WeighterAtlas, params: dict, repro_args: list,
                  demo: bool, label: str, provenance: dict, atlas_version: str) -> None:
    tables, figs = out / "tables", out / "figures"
    tables.mkdir(parents=True, exist_ok=True)
    figs.mkdir(parents=True, exist_ok=True)
    cols = ["gene_symbol", "ct_score", "percentile", "top_relevant_cell_type", "top_relevant_share",
            "top_overall_cell_type", "top_overall_share", "points_T", "status"]
    files = [tables / "celltype_weights.csv", tables / "evidence_rows.csv", figs / "candidate_specificity_heatmap.png"]
    _csv(files[0], list(res["genes"].values()), cols)
    _csv(files[1], res["evidence"], EVIDENCE_COLS)
    _heatmap(files[2], res, atlas)
    ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    result = {"skill": "celltype-variant-weighter", "version": _version(), "generated_utc": ts, "demo": demo,
              "input": label, "atlas": atlas.label, "atlas_version": atlas_version, "atlas_sha256": atlas.sha256,
              "reference_provenance": provenance, "params": params,
              "relevant_cell_types": res["relevant"], "term_weights": res["omega"],
              "term_weights_dropped": res["ic_dropped"], "term_weights_fallback": res["ic_fallback"],
              "background_genes": res["n_background"], "genes": res["genes"], "disclaimer": DISCLAIMER}
    (out / "result.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
    lines = ["# Cell-Type Variant Weighter Report", "",
             f"**Input**: {label}{' (SYNTHETIC DEMO)' if demo else ''}  ",
             f"**Atlas**: {atlas.label} ({atlas_version}; {res['n_background']} expressed genes = null population)  ",
             f"**Relevant cell types**: {', '.join(res['relevant']) or 'none (NO_CELL_TYPE_CONTEXT)'}  ",
             f"**Term weights (IC-normalised)**: {', '.join(f'{t}={w:.2f}' for t, w in res['omega'].items()) or '-'}  "]
    if res["ic_dropped"]:
        dropped = ", ".join(f"{t} ({why})" for t, why in res["ic_dropped"].items())
        lines.append(f"**Terms dropped from weighting**: {dropped}  ")
    if res["ic_fallback"]:
        lines.append("**IC fallback**: no contributing term had a positive IC; equal weights used  ")
    lines += ["",
              "| gene | CT percentile | top relevant cell type (share) | top overall cell type (share) | points_T | status |",
              "|---|---|---|---|---|---|"]
    for g in res["genes"].values():
        pct = "-" if g["percentile"] is None else f"{g['percentile']:.1f}"
        rel_share = "" if g["top_relevant_share"] is None else f" ({g['top_relevant_share']:.2f})"
        share = "" if g["top_overall_share"] is None else f" ({g['top_overall_share']:.2f})"
        lines.append(f"| {g['gene_symbol']} | {pct} | {g['top_relevant_cell_type'] or '-'}{rel_share} | "
                     f"{(g['top_overall_cell_type'] or '-') + share} | {g['points_T']:+g} | {g['status']} |")
    lines += ["", "Points: expression concentrated (share >= "
              f"{params['concentration']:g}) in an unrelated cell type -> {params['points_unrelated']:g}; otherwise "
              f"percentile against all expressed atlas genes ({params['percentile_strong']:g}th -> "
              f"+{params['points_strong']:g}, {params['percentile_moderate']:g}th -> +{params['points_moderate']:g}). "
              "Broad expression is never penalised.", "",
              f"*{DISCLAIMER}*", ""]
    (out / "report.md").write_text("\n".join(lines), encoding="utf-8")
    files += [out / "result.json", out / "report.md"]
    (out / "reproducibility").mkdir(exist_ok=True)
    if write_portable_commands_sh is not None:
        commands = write_portable_commands_sh(
            out,
            ReproCommand(
                script_path=Path("skills/celltype-variant-weighter/celltype_variant_weighter.py"),
                args=repro_args,
                comment="Replay this ClawBio celltype-variant-weighter run",
            ),
            repo_root=REPO_ROOT,
        )
        environment = write_environment_yml(out, "clawbio-celltype-variant-weighter", ["numpy>=1.26", "matplotlib>=3.8"])
        write_checksums([*files, commands, environment], out, anchor=out)


def _heatmap(path: Path, res: dict, atlas: WeighterAtlas) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    genes = [g for g in res["genes"] if g in atlas.index]
    cts = res["relevant"] or atlas.cell_types[:10]
    fig, ax = plt.subplots(figsize=(max(4, 0.6 * len(cts) + 2), max(2.5, 0.35 * len(genes) + 1.5)))
    if genes and cts:
        m = np.array([[atlas.spec[atlas.index[g], atlas.cell_types.index(c)] for c in cts] for g in genes])
        im = ax.imshow(m, aspect="auto", cmap="magma", vmin=0)
        ax.set_xticks(range(len(cts)), cts, rotation=60, ha="right", fontsize=7)
        ax.set_yticks(range(len(genes)), genes, fontsize=7)
        fig.colorbar(im, ax=ax, label="specificity (share of expression)")
    ax.set_title("Candidate genes x phenotype-linked cell types")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    p = argparse.ArgumentParser(description="Cell-type weighting of candidate variants (ClawBio).")
    p.add_argument("--input", type=Path, help="candidates.csv")
    p.add_argument("--celltypes", type=Path, help="celltypes_per_phenotype.csv from hpo-celltype-mapper")
    p.add_argument("--hpo-terms", type=Path, help="hpo_terms.csv from hpo-term-reader (IC weights; optional)")
    p.add_argument("--specificity-source", type=Path, help="Same atlas long table used by the mapper")
    p.add_argument("--case-id", default="CASE")
    p.add_argument("--percentile-strong", type=float, default=DEFAULTS["percentile_strong"])
    p.add_argument("--percentile-moderate", type=float, default=DEFAULTS["percentile_moderate"])
    p.add_argument("--concentration", type=float, default=DEFAULTS["concentration"])
    p.add_argument("--atlas-version", help="Human Protein Atlas release, e.g. v24 (recorded in evidence rows)")
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--demo", action="store_true")
    a = p.parse_args(argv)
    if a.demo:
        a.input, a.celltypes = EXAMPLES / "synthetic_candidates.csv", EXAMPLES / "synthetic_celltypes_per_phenotype.csv"
        a.specificity_source, a.case_id = EXAMPLES / "synthetic_single_cell_type.tsv", "SYNTHETIC_CASE_01"
        a.atlas_version = a.atlas_version or "synthetic"
    if not (a.input and a.celltypes and a.specificity_source):
        p.error("need --input, --celltypes and --specificity-source (or --demo)")
    atlas_version = a.atlas_version or "unversioned"
    params = dict(DEFAULTS, percentile_strong=a.percentile_strong, percentile_moderate=a.percentile_moderate,
                  concentration=a.concentration)
    with a.input.open(encoding="utf-8") as fh:
        cands = [dict(r) for r in csv.DictReader(fh)]
    atlas = WeighterAtlas(a.specificity_source)
    try:
        mapper_atlases = load_celltype_atlas(a.celltypes)
    except ValueError as exc:
        raise SystemExit(f"celltype-variant-weighter: {exc}") from exc
    if mapper_atlases != {atlas.label}:
        raise SystemExit(
            "celltype-variant-weighter: atlas mismatch: the mapper used "
            f"{sorted(mapper_atlases)}, but --specificity-source is {atlas.label!r}. "
            "Use the same atlas the mapper used (see SKILL.md Gotcha 5)."
        )
    retrieved = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    res = weigh(cands, load_celltypes(a.celltypes), load_ic(a.hpo_terms), atlas, params, a.case_id,
                atlas_version, retrieved, q_values=load_celltype_q(a.celltypes),
                query_or_file=a.celltypes.name)
    a.output.mkdir(parents=True, exist_ok=True)
    provenance = {
        "input": _file_prov(a.input),
        "celltypes": _file_prov(a.celltypes),
        "hpo_terms": _file_prov(a.hpo_terms),
        "specificity_source": _file_prov(a.specificity_source),
    }
    if ReproPath is not None:
        if a.demo:
            repro_args = ["--demo", "--output", ReproPath(a.output, anchor="output_dir")]
            if atlas_version != "synthetic":
                repro_args += ["--atlas-version", atlas_version]
        else:
            repro_args = ["--input", ReproPath(a.input, anchor="auto"),
                          "--celltypes", ReproPath(a.celltypes, anchor="auto"),
                          "--specificity-source", ReproPath(a.specificity_source, anchor="auto"),
                          "--case-id", a.case_id,
                          "--atlas-version", atlas_version,
                          "--percentile-strong", str(a.percentile_strong),
                          "--percentile-moderate", str(a.percentile_moderate),
                          "--concentration", str(a.concentration),
                          "--output", ReproPath(a.output, anchor="output_dir")]
            if a.hpo_terms:
                repro_args += ["--hpo-terms", ReproPath(a.hpo_terms, anchor="auto")]
    else:  # pragma: no cover
        repro_args = argv
    write_outputs(a.output, res, atlas, params, repro_args, a.demo, a.input.name, provenance,
                  atlas_version=atlas_version)
    print(f"celltype-variant-weighter: {len(res['genes'])} genes weighted -> {a.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
