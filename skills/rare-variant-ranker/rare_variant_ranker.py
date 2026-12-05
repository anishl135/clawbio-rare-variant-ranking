#!/usr/bin/env python3
"""Rare Variant Ranker: transparent, rebuildable prioritisation of candidate variants.

Blocks (one capped value each, every point one evidence-ledger row):
  R rarity (gnomAD AF of this exact ALT), C consequence (one predictor per variant
  class, block max), G gene intolerance (LOEUF / missense Z), I inheritance (+ MOI
  consistency), T cell-type context (from celltype-variant-weighter), optional
  P phenotype match (from hpo-gene-phenotype-matcher).
baseline = R + C + G + I (+ P if enabled);  cell-type = baseline + T.
ClinVar is displayed, never scored. The total is an experimental prioritisation
score, not a probability of causality.

ClawBio is a research and educational tool. It is not a medical device and does
not provide clinical diagnoses.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import html
import json
import math
import sys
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

# Thresholds: cited where a source exists, otherwise labelled experimental.
WEIGHTS = {
    "R": {"absent": 2.0, "lt_1e-4": 1.5, "lt_1e-3": 1.0, "lt_1e-2": 0.0, "ge_1e-2": -3.0},  # experimental
    "C": {"lof_hc": 3.0, "lof_lc": 1.0, "lof_no_loftee": 2.0,             # experimental point values
          "am_likely_pathogenic": 0.564, "am_ambiguous": 0.34,             # Cheng et al. 2023 (AlphaMissense)
          "am_lp_points": 2.0, "am_amb_points": 1.0,
          "spliceai_high": 0.5, "spliceai_high_points": 2.0,              # Jaganathan et al. 2019 (SpliceAI)
          "spliceai_low": 0.2, "spliceai_low_points": 1.0},
    "G": {"loeuf_threshold": {"v2": 0.35, "v4": 0.6},  # gnomAD guidance, version-specific (verify per release)
          "mis_z": 3.09, "points": 1.0},              # Samocha et al. 2014
    "I": {"de_novo": 2.0, "biallelic_hom": 2.0, "compound_het": 2.0, "hemizygous": 2.0,
          "inherited_het": 0.0, "unknown": 0.0},       # experimental
}
LOF = {"stop_gained", "frameshift_variant", "splice_donor_variant", "splice_acceptor_variant",
       "start_lost", "transcript_ablation"}
MISSENSE = {"missense_variant"}
LEDGER_COLS = ["case_id", "variant_id", "block", "field", "raw_value", "rule", "points", "status",
               "source", "source_version", "query_or_file", "retrieved_at"]


def _f(v: str | None) -> float | None:
    if v is None or str(v).strip() == "":
        return None
    try:
        x = float(v)
    except ValueError:
        return None
    return None if math.isnan(x) or math.isinf(x) else x


# --------------------------------------------------------------------- blocks
def block_r(c: dict, W: dict) -> tuple[float, str, str, str]:
    ac, an, af = _f(c.get("gnomad_ac")), _f(c.get("gnomad_an")), _f(c.get("gnomad_af"))
    raw = f"AC={c.get('gnomad_ac', '')}, AN={c.get('gnomad_an', '')}, AF={c.get('gnomad_af', '')}"
    if ac is not None and an is not None and ac == 0 and an > 0:
        return W["R"]["absent"], "absent_in_gnomad (AC=0, AN>0)", "OK", raw
    if af is None and ac is not None and an:
        af = ac / an
    if af is None:
        return 0.0, "AF missing (not treated as rare)", "MISSING", raw
    if af < 1e-4:
        return W["R"]["lt_1e-4"], "AF<1e-4", "OK", raw
    if af < 1e-3:
        return W["R"]["lt_1e-3"], "AF<1e-3", "OK", raw
    if af < 1e-2:
        return W["R"]["lt_1e-2"], "AF<1e-2", "OK", raw
    return W["R"]["ge_1e-2"], "AF>=1e-2 (common)", "OK", raw


def block_c(c: dict, W: dict) -> tuple[float, str, str, str]:
    C = W["C"]
    csq = (c.get("consequence") or "").strip()
    lof, am, sp = (c.get("loftee") or "").strip().upper(), _f(c.get("alphamissense")), _f(c.get("spliceai_max"))
    options: list[tuple[float, str]] = []
    if csq in LOF:
        if lof == "HC":
            options.append((C["lof_hc"], "LoF, LOFTEE HC"))
        elif lof == "LC":
            options.append((C["lof_lc"], "LoF, LOFTEE LC"))
        else:
            options.append((C["lof_no_loftee"], "LoF consequence, LOFTEE not provided"))
    if csq in MISSENSE and am is not None:
        if am > C["am_likely_pathogenic"]:
            options.append((C["am_lp_points"], f"AlphaMissense {am:.3f} > {C['am_likely_pathogenic']}"))
        elif am >= C["am_ambiguous"]:
            options.append((C["am_amb_points"], f"AlphaMissense {am:.3f} ambiguous"))
        else:
            options.append((0.0, f"AlphaMissense {am:.3f} likely benign"))
    if sp is not None:
        if sp >= C["spliceai_high"]:
            options.append((C["spliceai_high_points"], f"SpliceAI {sp:.2f} >= {C['spliceai_high']}"))
        elif sp >= C["spliceai_low"]:
            options.append((C["spliceai_low_points"], f"SpliceAI {sp:.2f} >= {C['spliceai_low']}"))
        else:
            options.append((0.0, f"SpliceAI {sp:.2f} < {C['spliceai_low']}"))
    raw = f"csq={csq}, loftee={lof or '-'}, AM={c.get('alphamissense', '') or '-'}, SpliceAI={c.get('spliceai_max', '') or '-'}"
    if not options:
        if csq in MISSENSE:
            return 0.0, "missense without AlphaMissense score", "MISSING", raw
        return 0.0, f"{csq or 'unknown consequence'}: no applicable predictor", "OK" if csq else "MISSING", raw
    pts, rule = max(options, key=lambda o: o[0])
    return pts, f"block max of [{'; '.join(r for _, r in options)}] -> {rule}", "OK", raw


def loeuf_threshold(version: str, W: dict) -> float | None:
    v = (version or "").strip().lower()
    if v.startswith("v2"):
        return W["G"]["loeuf_threshold"]["v2"]
    if v.startswith("v4"):
        return W["G"]["loeuf_threshold"]["v4"]
    return None


def block_g(c: dict, W: dict) -> tuple[float, str, str, str]:
    csq = (c.get("consequence") or "").strip()
    loeuf, misz = _f(c.get("loeuf")), _f(c.get("mis_z"))
    raw = f"LOEUF={c.get('loeuf', '') or '-'}, misZ={c.get('mis_z', '') or '-'}, gnomAD {c.get('gnomad_version', '') or '?'}"
    if csq in LOF:
        if loeuf is None:
            return 0.0, "LOEUF missing", "MISSING", raw
        thr = loeuf_threshold(c.get("gnomad_version", ""), W)
        if thr is None:
            return 0.0, "gnomAD version missing/unknown; cannot choose LOEUF threshold", "MISSING", raw
        return (W["G"]["points"], f"LOEUF<{thr}", "OK", raw) if loeuf < thr else (0.0, f"LOEUF>={thr}", "OK", raw)
    if csq in MISSENSE:
        if misz is None:
            return 0.0, "missense Z missing", "MISSING", raw
        thr = W["G"]["mis_z"]
        return (W["G"]["points"], f"misZ>{thr}", "OK", raw) if misz > thr else (0.0, f"misZ<={thr}", "OK", raw)
    return 0.0, "not applicable to this consequence", "NOT_APPLICABLE", raw


def block_i(c: dict, W: dict, moi: dict[str, str]) -> tuple[float, str, str, str]:
    inh = (c.get("inheritance") or "unknown").strip().lower()
    status_moi = moi.get(c["variant_id"], "")
    raw = f"inheritance={inh}" + (f", MOI={status_moi}" if status_moi else "")
    if inh not in W["I"]:
        return 0.0, f"unrecognised inheritance '{inh}'", "MISSING", raw
    if inh == "unknown":
        return 0.0, "inheritance unknown", "MISSING", raw
    if status_moi == "INCONSISTENT":
        return 0.0, f"{inh} inconsistent with disease MOI (kept, flagged)", "MOI_INCONSISTENT", raw
    return W["I"][inh], inh, "OK", raw


# --------------------------------------------------------------------- inputs
def validate(cands: list[dict]) -> None:
    if not cands:
        raise ValueError("no candidates")
    seen = set()
    for c in cands:
        for k in ("variant_id", "chrom", "pos", "ref", "alt", "gene_symbol", "consequence"):
            if not str(c.get(k, "")).strip():
                raise ValueError(f"{c.get('variant_id', '?')}: missing required column '{k}'")
        if "," in c["alt"]:
            raise ValueError(f"{c['variant_id']}: multi-allelic ALT; split to one ALT per row first")
        if c["variant_id"] in seen:
            raise ValueError(f"duplicate variant_id {c['variant_id']}")
        seen.add(c["variant_id"])


def load_evidence(path: Path | None, block: str) -> dict[str, dict]:
    if not path:
        return {}
    with path.open(encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        fields = set(reader.fieldnames or [])
        missing = {"variant_id", "block"} - fields
        if missing:
            raise ValueError(f"{path.name} has no {', '.join(sorted(missing))} column")
        return {r["variant_id"]: r for r in reader if r.get("block") == block}


def load_moi(path: Path | None) -> dict[str, str]:
    if not path:
        return {}
    with path.open(encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        fields = set(reader.fieldnames or [])
        missing = {"variant_id", "moi_status"} - fields
        if missing:
            raise ValueError(f"{path.name} has no {', '.join(sorted(missing))} column")
        return {r["variant_id"]: r.get("moi_status", "") for r in reader}


# --------------------------------------------------------------------- core
def rank(cands: list[dict], W: dict, t_rows: dict, p_rows: dict, moi: dict, enable_p: bool,
         case_id: str, retrieved: str, candidates_name: str = "candidates.csv") -> dict:
    validate(cands)
    ledger, scored = [], []
    for c in sorted(cands, key=lambda r: r["variant_id"]):
        vid = c["variant_id"]
        blocks = {}
        for name, fn, src in (("R", lambda x: block_r(x, W), "gnomAD"), ("C", lambda x: block_c(x, W), "VEP/LOFTEE/AlphaMissense/SpliceAI"),
                              ("G", lambda x: block_g(x, W), "gnomAD constraint"), ("I", lambda x: block_i(x, W, moi), "trio genotype + HPO MOI")):
            pts, rule, status, raw = fn(c)
            blocks[name] = (pts, status)
            ledger.append({"case_id": case_id, "variant_id": vid, "block": name, "field": name, "raw_value": raw,
                           "rule": rule, "points": pts, "status": status, "source": src,
                           "source_version": c.get("gnomad_version", "") if name in "RG" else "",
                           "query_or_file": candidates_name, "retrieved_at": retrieved})
        for name, rows, enabled in (("P", p_rows, enable_p), ("T", t_rows, True)):
            if not enabled:
                continue
            r = rows.get(vid)
            if r is None:
                pts, status = 0.0, "NOT_APPLICABLE"
                row = {"case_id": case_id, "variant_id": vid, "block": name, "field": name, "raw_value": "",
                       "rule": "no evidence row supplied", "points": 0.0, "status": status, "source": "",
                       "source_version": "", "query_or_file": "", "retrieved_at": retrieved}
            else:
                pts, status = float(_f(r.get("points")) or 0.0), r.get("status", "")
                row = {k: r.get(k, "") for k in LEDGER_COLS}
                row.update({"case_id": case_id, "points": pts})
            blocks[name] = (pts, status)
            ledger.append(row)
        base = sum(blocks[b][0] for b in ("R", "C", "G", "I")) + (blocks["P"][0] if enable_p else 0.0)
        total_ct = base + blocks["T"][0]
        available = sum(1 for b in ("R", "C", "I") if blocks[b][1] not in ("MISSING",))
        missing = [b for b in ("R", "C", "G", "I") if blocks[b][1] == "MISSING"]
        scored.append({"variant_id": vid, "gene_symbol": c["gene_symbol"], "chrom": c["chrom"], "pos": c["pos"],
                       "ref": c["ref"], "alt": c["alt"], "consequence": c.get("consequence", ""),
                       "inheritance": c.get("inheritance", ""), "clinvar_display_only": c.get("clinvar", ""),
                       **{f"points_{b}": blocks[b][0] for b in blocks}, "status_T": blocks["T"][1],
                       "total_baseline": round(base, 4), "total_celltype": round(total_ct, 4),
                       "evidence": "SUFFICIENT" if available >= 2 else "INSUFFICIENT_EVIDENCE",
                       "missing_blocks": ";".join(missing)})

    def order(key: str):
        return sorted(scored, key=lambda s: (-s[key], -s["points_C"], -s["points_R"], s["variant_id"]))

    for i, s in enumerate(order("total_baseline"), 1):
        s["baseline_rank"] = i
    for i, s in enumerate(order("total_celltype"), 1):
        s["celltype_rank"] = i
    for s in scored:
        s["delta_rank"] = s["baseline_rank"] - s["celltype_rank"]  # positive = moved up
    ranked = sorted(scored, key=lambda s: s["celltype_rank"])
    return {"ranked": ranked, "ledger": ledger}


# --------------------------------------------------------------------- outputs
def _csv(path: Path, rows: list[dict], cols: list[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in cols})


def write_outputs(out: Path, res: dict, enable_p: bool, repro_args: list, demo: bool, label: str, case_id: str,
                  weights: dict, provenance: dict) -> None:
    tables, figs = out / "tables", out / "figures"
    tables.mkdir(parents=True, exist_ok=True)
    figs.mkdir(parents=True, exist_ok=True)
    blocks = ["R", "C", "G", "I"] + (["P"] if enable_p else []) + ["T"]
    cols = (["celltype_rank", "baseline_rank", "delta_rank", "variant_id", "gene_symbol", "chrom", "pos", "ref", "alt",
             "consequence", "inheritance"] + [f"points_{b}" for b in blocks]
            + ["total_baseline", "total_celltype", "status_T", "evidence", "missing_blocks", "clinvar_display_only"])
    files = [tables / "ranked_variants.csv", tables / "evidence_ledger.csv", figs / "rank_shift.png", out / "report.html"]
    _csv(files[0], res["ranked"], cols)
    _csv(files[1], res["ledger"], LEDGER_COLS)
    _rank_plot(files[2], res["ranked"])
    files[3].write_text(_html(res, blocks, case_id, demo), encoding="utf-8")
    ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    moved = [s for s in res["ranked"] if s["delta_rank"] != 0]
    result = {"skill": "rare-variant-ranker", "version": _version(), "generated_utc": ts, "demo": demo, "case_id": case_id,
              "input": label, "blocks": blocks, "weights": weights, "reference_provenance": provenance,
              "n_candidates": len(res["ranked"]), "n_rank_changes": len(moved), "ranked": res["ranked"],
              "score_semantics": "experimental additive prioritisation score; not a probability of causality",
              "disclaimer": DISCLAIMER}
    (out / "result.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
    wf = provenance.get("weights_file") or {}
    weights_note = f"{wf['file']} (sha256 {wf['sha256'][:12]})" if wf else "default WEIGHTS (no --weights file)"
    lines = ["# Rare Variant Ranker Report", "",
             f"**Case**: {case_id}{' (SYNTHETIC DEMO)' if demo else ''} | **Candidates**: {len(res['ranked'])} | "
             f"**Blocks**: baseline = {' + '.join(b for b in blocks if b != 'T')}; cell-type = baseline + T  ",
             f"**Weights**: {weights_note}  ", "",
             "| cell-type rank | baseline rank | delta | variant | gene | " + " | ".join(blocks) + " | total | evidence |",
             "|" + "---|" * (7 + len(blocks))]
    for s in res["ranked"]:
        d = s["delta_rank"]
        arrow = f"up {d}" if d > 0 else (f"down {-d}" if d < 0 else "=")
        lines.append(f"| {s['celltype_rank']} | {s['baseline_rank']} | {arrow} | {s['variant_id']} | {s['gene_symbol']} | "
                     + " | ".join(f"{s[f'points_{b}']:g}" for b in blocks)
                     + f" | {s['total_celltype']:g} | {s['evidence']}{' (missing: ' + s['missing_blocks'] + ')' if s['missing_blocks'] else ''} |")
    lines += ["", "## Why ranks changed", ""]
    for s in sorted(moved, key=lambda x: -abs(x["delta_rank"])):
        t_row = next((r for r in res["ledger"] if r["variant_id"] == s["variant_id"] and r["block"] == "T"), {})
        lines.append(f"- **{s['variant_id']} ({s['gene_symbol']})** moved {'up' if s['delta_rank'] > 0 else 'down'} "
                     f"{abs(s['delta_rank'])}: cell-type points {s['points_T']:+g} ({s['status_T']}; percentile "
                     f"{t_row.get('raw_value', '-') or '-'}; {t_row.get('source', '')}).")
    if not moved:
        lines.append("- No rank changes: cell-type context did not alter the order for this case.")
    top = res["ranked"][0] if res["ranked"] else None
    if top and top["delta_rank"] == 0:
        lines.append(f"- **{top['variant_id']} ({top['gene_symbol']})** remains rank 1 in both rankings; "
                     f"cell-type points {top['points_T']:+g} ({top['status_T']}).")
    lines += ["", "ClinVar labels are carried for display only and are not part of any score. "
              "Missing evidence scores 0 and is listed; it is never treated as evidence against a variant.",
              "The total is an experimental prioritisation score, not a probability of causality.", "",
              f"*{DISCLAIMER}*", ""]
    (out / "report.md").write_text("\n".join(lines), encoding="utf-8")
    files += [out / "result.json", out / "report.md"]
    (out / "reproducibility").mkdir(exist_ok=True)
    if write_portable_commands_sh is not None:
        commands = write_portable_commands_sh(
            out,
            ReproCommand(
                script_path=Path("skills/rare-variant-ranker/rare_variant_ranker.py"),
                args=repro_args,
                comment="Replay this ClawBio rare-variant-ranker run",
            ),
            repo_root=REPO_ROOT,
        )
        environment = write_environment_yml(out, "clawbio-rare-variant-ranker", ["matplotlib>=3.8", "pyyaml>=6.0"])
        write_checksums([*files, commands, environment], out, anchor=out)


def _rank_plot(path: Path, ranked: list[dict]) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(5, max(3, 0.32 * len(ranked) + 1)))
    for s in ranked:
        color = "#2e7d32" if s["delta_rank"] > 0 else ("#c62828" if s["delta_rank"] < 0 else "#9e9e9e")
        ax.plot([0, 1], [s["baseline_rank"], s["celltype_rank"]], color=color, marker="o", lw=1.5)
        ax.text(1.03, s["celltype_rank"], f"{s['variant_id']} {s['gene_symbol']}", va="center", fontsize=7)
    ax.set_xticks([0, 1], ["baseline", "+ cell type"])
    ax.invert_yaxis()
    ax.set_ylabel("rank")
    ax.set_xlim(-0.1, 1.6)
    ax.set_title("Rank change with cell-type context")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def _html(res: dict, blocks: list[str], case_id: str, demo: bool) -> str:
    esc = html.escape
    rows = []
    for s in res["ranked"]:
        ev = [r for r in res["ledger"] if r["variant_id"] == s["variant_id"]]
        ev_html = "".join(f"<tr><td>{esc(r['block'])}</td><td>{esc(str(r['raw_value']))}</td><td>{esc(str(r['rule']))}</td>"
                          f"<td>{r['points']:g}</td><td>{esc(str(r['status']))}</td><td>{esc(str(r['source']))}</td></tr>" for r in ev)
        d = s["delta_rank"]
        cls = "up" if d > 0 else ("down" if d < 0 else "same")
        rows.append(
            f"<tr class='{cls}'><td>{s['celltype_rank']}</td><td>{s['baseline_rank']}</td><td>{d:+d}</td>"
            f"<td>{esc(s['variant_id'])}</td><td>{esc(s['gene_symbol'])}</td>"
            + "".join(f"<td>{s[f'points_{b}']:g}</td>" for b in blocks)
            + f"<td><b>{s['total_celltype']:g}</b></td><td>{esc(s['evidence'])}</td>"
            f"<td><details><summary>evidence</summary><table class='ev'><tr><th>block</th><th>raw</th><th>rule</th>"
            f"<th>pts</th><th>status</th><th>source</th></tr>{ev_html}</table>"
            f"<p>ClinVar (display only): {esc(s['clinvar_display_only'] or '-')}</p></details></td></tr>")
    head = "".join(f"<th>{b}</th>" for b in blocks)
    return f"""<!DOCTYPE html><html><head><meta charset="utf-8"><title>Rare Variant Ranker: {esc(case_id)}</title>
<style>body{{font-family:system-ui,sans-serif;margin:24px}}table{{border-collapse:collapse;font-size:13px}}
td,th{{border:1px solid #ddd;padding:4px 8px;vertical-align:top}}tr.up td:nth-child(3){{color:#2e7d32;font-weight:bold}}
tr.down td:nth-child(3){{color:#c62828;font-weight:bold}}table.ev{{font-size:12px;margin-top:6px}}</style></head><body>
<h1>Rare Variant Ranker: {esc(case_id)}{' (SYNTHETIC DEMO)' if demo else ''}</h1>
<p>baseline = {' + '.join(b for b in blocks if b != 'T')}; cell-type = baseline + T. Click "evidence" to see every point and its source.</p>
<table><tr><th>cell-type rank</th><th>baseline rank</th><th>&Delta;</th><th>variant</th><th>gene</th>{head}<th>total</th><th>evidence</th><th></th></tr>
{''.join(rows)}</table><p><i>{esc(DISCLAIMER)}</i></p></body></html>"""


# --------------------------------------------------------------------- CLI
def load_weights(path: Path | None) -> dict:
    W = json.loads(json.dumps(WEIGHTS))
    if not path:
        return W
    import yaml
    try:
        data = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    except yaml.YAMLError as exc:
        raise ValueError(f"invalid weights YAML: {exc}") from exc
    if not isinstance(data, dict):
        raise ValueError("weights YAML must be a mapping")
    for block, values in data.items():
        if block not in W:
            raise ValueError(f"unknown weights block {block!r}")
        if not isinstance(values, dict):
            raise ValueError(f"weights block {block!r} must be a mapping")
        if block == "G" and "loeuf_threshold" in values and not isinstance(values["loeuf_threshold"], dict):
            raise ValueError("G.loeuf_threshold must map v2/v4 to thresholds")
        W[block].update(values)
    return W


def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    p = argparse.ArgumentParser(description="Transparent rare-variant ranking (ClawBio).")
    p.add_argument("--input", type=Path, help="Annotated candidates.csv")
    p.add_argument("--celltype-evidence", type=Path, help="Block-T evidence_rows.csv (celltype-variant-weighter)")
    p.add_argument("--phenotype-evidence", type=Path, help="Block-P evidence_rows.csv (hpo-gene-phenotype-matcher)")
    p.add_argument("--moi-consistency", type=Path, help="moi_consistency.csv (hpo-gene-phenotype-matcher)")
    p.add_argument("--enable-block", action="append", default=[], help="Optional blocks to include in baseline (P)")
    p.add_argument("--weights", type=Path, help="YAML overriding default weights")
    p.add_argument("--case-id", default="CASE")
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--demo", action="store_true")
    a = p.parse_args(argv)
    if a.demo:
        a.input = EXAMPLES / "synthetic_candidates.csv"
        a.celltype_evidence = EXAMPLES / "synthetic_celltype_evidence.csv"
        a.moi_consistency = EXAMPLES / "synthetic_moi_consistency.csv"
        a.case_id = "SYNTHETIC_CASE_01"
    if not a.input:
        p.error("--input is required (or --demo)")
    unknown = set(a.enable_block) - {"P"}
    if unknown:
        p.error(f"unknown --enable-block {sorted(unknown)}; only P is optional")
    enable_p = "P" in a.enable_block
    try:
        W = load_weights(a.weights)
        with a.input.open(encoding="utf-8") as fh:
            cands = [dict(r) for r in csv.DictReader(fh)]
        retrieved = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        res = rank(cands, W, load_evidence(a.celltype_evidence, "T"), load_evidence(a.phenotype_evidence, "P"),
                   load_moi(a.moi_consistency), enable_p, a.case_id, retrieved,
                   candidates_name=a.input.name)
    except (OSError, ValueError, TypeError) as exc:
        print(f"rare-variant-ranker: {exc}", file=sys.stderr)
        return 2
    a.output.mkdir(parents=True, exist_ok=True)
    provenance = {
        "input": _file_prov(a.input),
        "celltype_evidence": _file_prov(a.celltype_evidence),
        "phenotype_evidence": _file_prov(a.phenotype_evidence),
        "moi_consistency": _file_prov(a.moi_consistency),
        "weights_file": _file_prov(a.weights),
    }
    if ReproPath is not None:
        if a.demo:
            repro_args = ["--demo", "--output", ReproPath(a.output, anchor="output_dir")]
            if a.phenotype_evidence:
                repro_args += ["--phenotype-evidence", ReproPath(a.phenotype_evidence, anchor="auto")]
            if a.weights:
                repro_args += ["--weights", ReproPath(a.weights, anchor="auto")]
            for b in a.enable_block:
                repro_args += ["--enable-block", b]
        else:
            repro_args = ["--input", ReproPath(a.input, anchor="auto"), "--case-id", a.case_id,
                          "--output", ReproPath(a.output, anchor="output_dir")]
            if a.celltype_evidence:
                repro_args += ["--celltype-evidence", ReproPath(a.celltype_evidence, anchor="auto")]
            if a.phenotype_evidence:
                repro_args += ["--phenotype-evidence", ReproPath(a.phenotype_evidence, anchor="auto")]
            if a.moi_consistency:
                repro_args += ["--moi-consistency", ReproPath(a.moi_consistency, anchor="auto")]
            if a.weights:
                repro_args += ["--weights", ReproPath(a.weights, anchor="auto")]
            for b in a.enable_block:
                repro_args += ["--enable-block", b]
    else:  # pragma: no cover
        repro_args = argv
    write_outputs(a.output, res, enable_p, repro_args, a.demo, a.input.name, a.case_id, W, provenance)
    print(f"rare-variant-ranker: {len(res['ranked'])} variants ranked -> {a.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
