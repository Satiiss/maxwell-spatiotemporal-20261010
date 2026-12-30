"""Read-only Probe early-window (3-10 ms) review and automatic RCB 4-site recommendation."""
from __future__ import annotations

import argparse
import csv
from itertools import combinations, permutations
import json
import math
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from analysis.utils.io import read_session
from analysis.utils.probe import (
    _finite_or_none,
    compute_early_spatial_matrix,
    compute_early_window_metrics,
    count_windows,
)
from python.utils.persistence import atomic_json, write_csv

GRADE_RANK = {"STRONG": 0, "USABLE": 1, "WEAK": 2}
GRADE_SCORE = {"STRONG": 2, "USABLE": 1, "WEAK": 0}
GRADE_COLORS = {"STRONG": "#2E8B57", "USABLE": "#D9822B", "WEAK": "#C0392B"}

CSV_FIELDS = [
    "unit_id",
    "electrode",
    "eligible_10_50",
    "success_trials",
    "all_trials",
    "response_10_50ms_mean",
    "early_3_10ms_mean",
    "early_3_10ms_median",
    "early_3_10ms_net_mean",
    "early_3_10ms_net_median",
    "early_3_10ms_base_scaled_median",
    "early_3_10ms_snr",
    "early_3_10ms_pass_trials",
    "early_3_10ms_first_half",
    "early_3_10ms_last_half",
    "early_3_10ms_ratio_last_first",
    "early_3_10ms_loo_cos_median",
    "early_3_10ms_loo_cos_pct_ge_070",
    "early_3_10ms_prestim_burst_trials",
    "early_3_10ms_grade",
    "early_3_10ms_eligible",
    "early_3_10ms_reasons",
]


def _parse_bool(val):
    if isinstance(val, bool):
        return val
    return str(val).strip().lower() in ("1", "true", "yes", "y")


def _parse_int(val, default=0):
    try:
        return int(float(str(val).strip()))
    except (TypeError, ValueError):
        return default


def _resolve_h5_path(probe_dir: Path, h5_val: str, unit_id: str, electrode: int, attempt: int) -> Path | None:
    if h5_val:
        direct = Path(h5_val)
        if direct.is_file():
            return direct
        joined = probe_dir / h5_val
        if joined.is_file():
            return joined
        norm = h5_val.replace("\\", "/")
        if "pre_experiment/" in norm:
            rel = norm.split("pre_experiment/", 1)[1]
            candidate = probe_dir / "pre_experiment" / rel
            if candidate.is_file():
                return candidate
    if unit_id:
        site_dir = probe_dir / "pre_experiment" / "02_probe" / unit_id / f"ele_{electrode}_attempt_{attempt:02d}"
        if site_dir.is_dir():
            for pattern in ("*.raw.h5", "*.h5"):
                matches = sorted(site_dir.glob(pattern))
                if matches:
                    return matches[0]
    return None


def _load_onsets(site_dir: Path) -> list[float]:
    manifest_path = site_dir / "trial_manifest.csv"
    if manifest_path.is_file():
        with manifest_path.open(encoding="utf-8-sig", newline="") as f:
            rows = list(csv.DictReader(f))
        if rows:
            return [float(json.loads(r["onsets_sec"])[0]) for r in rows]
    metrics_path = site_dir / "trial_metrics.csv"
    if metrics_path.is_file():
        with metrics_path.open(encoding="utf-8-sig", newline="") as f:
            rows = list(csv.DictReader(f))
        if rows:
            return [float(r["stim_time_sec"]) for r in rows]
    return []


def _site_net_template(
    session,
    onsets: np.ndarray,
    *,
    early_window_ms=(3.0, 10.0),
    baseline_window_ms=(-50.0, -10.0),
    has_pre_window: bool = True,
) -> tuple[dict[int, float], str]:
    """Return {electrode_or_channel_id: mean_net_spike_count} for the 3-10 ms window."""
    if getattr(session, "channels", None) is None:
        return {}, "none"
    X_early = compute_early_spatial_matrix(session, onsets, early_window_ms=early_window_ms)
    if X_early is None or X_early.shape[0] == 0 or X_early.shape[1] == 0:
        return {}, "none"
    mean_vec = X_early.mean(axis=0)
    if has_pre_window:
        X_base = compute_early_spatial_matrix(session, onsets, early_window_ms=baseline_window_ms)
        if X_base is not None and X_base.shape == X_early.shape:
            lo, hi = map(float, early_window_ms)
            b_lo, b_hi = map(float, baseline_window_ms)
            scale = (hi - lo) / (b_hi - b_lo)
            mean_vec = mean_vec - X_base.mean(axis=0) * scale

    mapping = getattr(session, "mapping", None)
    if mapping:
        seen = set()
        ids = []
        for r in mapping:
            ch = int(r["channel"])
            if ch not in seen:
                seen.add(ch)
                ids.append(int(r["electrode"]))
        id_kind = "electrode"
    else:
        ch_arr = np.asarray(session.channels, dtype=np.int64)
        ids = [int(c) for c in np.unique(ch_arr)]
        id_kind = "channel"
    if len(ids) != len(mean_vec):
        return {}, id_kind
    return {eid: float(val) for eid, val in zip(ids, mean_vec)}, id_kind


def _template_cosine(t1: dict[int, float], t2: dict[int, float]) -> float | None:
    if not t1 or not t2:
        return None
    keys = sorted(set(t1) | set(t2))
    v1 = np.array([t1.get(k, 0.0) for k in keys], dtype=np.float64)
    v2 = np.array([t2.get(k, 0.0) for k in keys], dtype=np.float64)
    n1 = float(np.linalg.norm(v1))
    n2 = float(np.linalg.norm(v2))
    if n1 <= 0.0 or n2 <= 0.0:
        return None
    return _finite_or_none(np.dot(v1, v2) / (n1 * n2))


def _source_run_label(probe_dir: Path) -> str:
    try:
        return probe_dir.resolve().relative_to(ROOT.resolve()).as_posix()
    except ValueError:
        return probe_dir.resolve().as_posix()


def _site_sort_key(rec: dict):
    grade = rec["early_3_10ms_grade"]
    loo = rec["early_3_10ms_loo_cos_median"]
    net = rec["early_3_10ms_net_median"]
    return (
        GRADE_RANK.get(grade, 9),
        -(loo if loo is not None else -1.0),
        -(net if net is not None else -1e18),
        rec["electrode"],
    )


def _combo_rank_key(selected: list[dict]):
    grade_sum = sum(GRADE_SCORE.get(r["early_3_10ms_grade"], 0) for r in selected)
    loo_sum = sum((r["early_3_10ms_loo_cos_median"] or 0.0) for r in selected)
    net_sum = sum((r["early_3_10ms_net_median"] or 0.0) for r in selected)
    tie = tuple((r["unit_id"], r["electrode"]) for r in selected)
    return (-grade_sum, -loo_sum, -net_sum, tie)


def _recommend_four_sites(records: list[dict], templates: dict[tuple[str, int], dict[int, float]], *, probe_dir: Path, min_grade: str = "USABLE") -> dict:
    allowed = {"STRONG"} if min_grade == "STRONG" else {"STRONG", "USABLE"}
    counts = {
        "STRONG": sum(1 for r in records if r["early_3_10ms_grade"] == "STRONG"),
        "USABLE": sum(1 for r in records if r["early_3_10ms_grade"] == "USABLE"),
        "WEAK": sum(1 for r in records if r["early_3_10ms_grade"] == "WEAK"),
        "total": len(records),
    }
    groups: dict[str, list[dict]] = {}
    for rec in records:
        if rec["early_3_10ms_grade"] in allowed:
            groups.setdefault(rec["unit_id"], []).append(rec)
    for uid in groups:
        groups[uid].sort(key=_site_sort_key)

    source_run = _source_run_label(probe_dir)
    warnings: list[str] = []
    layout = "insufficient"
    units: list[dict] = []
    pairs: list[dict] = []
    selected: list[dict] = []

    # Preference 1: 3unit_2_1_1
    best_211 = None
    unit_ids = sorted(groups)
    for u1, u2, u3 in permutations(unit_ids, 3):
        if u2 > u3:
            continue
        if len(groups[u1]) < 2 or len(groups[u2]) < 1 or len(groups[u3]) < 1:
            continue
        cand = [groups[u1][0], groups[u1][1], groups[u2][0], groups[u3][0]]
        key = _combo_rank_key(cand)
        if best_211 is None or key < best_211[0]:
            best_211 = (key, (u1, u2, u3), cand)

    if best_211 is not None:
        _, (u1, u2, u3), selected = best_211
        layout = "3unit_2_1_1"
        e1a, e1b, e2, e3 = [r["electrode"] for r in selected]
        units = [
            {"source_run": source_run, "source_unit": u1, "electrodes": [e1a, e1b], "exceptions": {}},
            {"source_run": source_run, "source_unit": u2, "electrodes": [e2], "exceptions": {}},
            {"source_run": source_run, "source_unit": u3, "electrodes": [e3], "exceptions": {}},
        ]
        pairs = [
            {"pair_id": "pair_1", "kind": "local", "electrodes": [e1a, e1b]},
            {"pair_id": "pair_2", "kind": "cross", "electrodes": [e2, e3]},
        ]
    else:
        # Preference 2: 2unit_3_1
        best_31 = None
        for u1, u2 in permutations(unit_ids, 2):
            if len(groups[u1]) < 3 or len(groups[u2]) < 1:
                continue
            cand = [groups[u1][0], groups[u1][1], groups[u1][2], groups[u2][0]]
            key = _combo_rank_key(cand)
            if best_31 is None or key < best_31[0]:
                best_31 = (key, (u1, u2), cand)
        if best_31 is not None:
            _, (u1, u2), selected = best_31
            layout = "2unit_3_1"
            e1a, e1b, e1c, e2 = [r["electrode"] for r in selected]
            units = [
                {"source_run": source_run, "source_unit": u1, "electrodes": [e1a, e1b, e1c], "exceptions": {}},
                {"source_run": source_run, "source_unit": u2, "electrodes": [e2], "exceptions": {}},
            ]
            pairs = [
                {"pair_id": "pair_1", "kind": "local", "electrodes": [e1a, e1b]},
                {"pair_id": "pair_2", "kind": "cross", "electrodes": [e1c, e2]},
            ]
        else:
            # Preference 3: 2unit_2_2
            best_22 = None
            for u1, u2 in combinations(unit_ids, 2):
                if len(groups[u1]) < 2 or len(groups[u2]) < 2:
                    continue
                cand = [groups[u1][0], groups[u1][1], groups[u2][0], groups[u2][1]]
                key = _combo_rank_key(cand)
                if best_22 is None or key < best_22[0]:
                    best_22 = (key, (u1, u2), cand)
            if best_22 is not None:
                _, (u1, u2), selected = best_22
                layout = "2unit_2_2"
                e1a, e1b, e2a, e2b = [r["electrode"] for r in selected]
                units = [
                    {"source_run": source_run, "source_unit": u1, "electrodes": [e1a, e1b], "exceptions": {}},
                    {"source_run": source_run, "source_unit": u2, "electrodes": [e2a, e2b], "exceptions": {}},
                ]
                pairs = [
                    {"pair_id": "pair_1", "kind": "manual", "electrodes": [e1a, e1b]},
                    {"pair_id": "pair_2", "kind": "manual", "electrodes": [e2a, e2b]},
                ]
                warnings.append(
                    "Fallback layout 2unit_2_2 selected: manually set pair_mode to 'two_local' or 'two_cross' in run_formal_rcb.py."
                )
            else:
                warnings.append(
                    f"Insufficient qualifying sites (min_grade={min_grade}) for a 4-site RCB layout; "
                    "test additional candidate centers or screen a quieter chip."
                )

    pairwise_cos: dict[str, float | None] = {}
    if selected:
        for a, b in combinations(selected, 2):
            ta = templates.get((a["unit_id"], a["electrode"]), {})
            tb = templates.get((b["unit_id"], b["electrode"]), {})
            e_pair = sorted((a["electrode"], b["electrode"]))
            pairwise_cos[f"{e_pair[0]}_{e_pair[1]}"] = _template_cosine(ta, tb)

    return dict(
        min_grade=min_grade,
        layout=layout,
        units=units,
        pairs=pairs,
        selected_sites=[
            {
                "unit_id": r["unit_id"],
                "electrode": r["electrode"],
                "grade": r["early_3_10ms_grade"],
                "early_3_10ms_net_median": r["early_3_10ms_net_median"],
                "early_3_10ms_loo_cos_median": r["early_3_10ms_loo_cos_median"],
            }
            for r in selected
        ],
        pairwise_spatial_cosine=pairwise_cos,
        summary_counts=counts,
        warnings=warnings,
    )


def _plot_review(records: list[dict], recommendation: dict, out_path: Path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    fig, (ax_sc, ax_bar) = plt.subplots(1, 2, figsize=(12.2, 5.4), dpi=200)
    fig.patch.set_facecolor("white")

    rec_keys = {(s["unit_id"], s["electrode"]) for s in recommendation.get("selected_sites", [])}

    # Left panel: net median vs LOO cosine
    sc_records = [
        r for r in records
        if r["early_3_10ms_net_median"] is not None and r["early_3_10ms_loo_cos_median"] is not None
    ]
    if sc_records:
        for grade in ("WEAK", "USABLE", "STRONG"):
            grp = [r for r in sc_records if r["early_3_10ms_grade"] == grade]
            if not grp:
                continue
            xs = [r["early_3_10ms_net_median"] for r in grp]
            ys = [r["early_3_10ms_loo_cos_median"] for r in grp]
            ax_sc.scatter(xs, ys, s=46, color=GRADE_COLORS[grade], alpha=0.88, edgecolors="white", linewidths=0.5, label=grade)
        rec_sc = [r for r in sc_records if (r["unit_id"], r["electrode"]) in rec_keys]
        if rec_sc:
            ax_sc.scatter(
                [r["early_3_10ms_net_median"] for r in rec_sc],
                [r["early_3_10ms_loo_cos_median"] for r in rec_sc],
                s=110, facecolors="none", edgecolors="#111111", linewidths=1.3, zorder=5, label="Recommended",
            )
        label_targets = list(rec_sc)
        for r in records[:6]:
            if r in sc_records and r not in label_targets:
                label_targets.append(r)
        xs_all = [r["early_3_10ms_net_median"] for r in sc_records]
        x_lo, x_hi = min(min(xs_all), 0.0), max(max(xs_all), 65.0)
        x_span = max(x_hi - x_lo, 10.0)
        ax_sc.set_xlim(x_lo - 0.05 * x_span, x_hi + 0.08 * x_span)
        ax_sc.set_ylim(-0.05, 1.05)
        ax_sc.figure.canvas.draw()
        renderer = ax_sc.figure.canvas.get_renderer()
        ax_bbox = ax_sc.get_window_extent(renderer)
        dot_px = [ax_sc.transData.transform((r["early_3_10ms_net_median"], r["early_3_10ms_loo_cos_median"])) for r in sc_records]
        placed_boxes = []
        cand_offsets = [
            (7, 6, "left", "bottom"),
            (-7, 6, "right", "bottom"),
            (7, -6, "left", "top"),
            (-7, -6, "right", "top"),
            (0, 10, "center", "bottom"),
            (0, -10, "center", "top"),
            (10, 0, "left", "center"),
            (-10, 0, "right", "center"),
            (16, 14, "left", "bottom"),
            (-16, 14, "right", "bottom"),
            (16, -14, "left", "top"),
            (-16, -14, "right", "top"),
        ]
        for r in label_targets[:10]:
            rx = r["early_3_10ms_net_median"]
            ry = r["early_3_10ms_loo_cos_median"]
            best_ann = None
            best_score = None
            label_text = f"{r['unit_id'].replace('candidate_', 'c')}:{r['electrode']}"
            for dx, dy, ha, va in cand_offsets:
                ann = ax_sc.annotate(
                    label_text,
                    (rx, ry),
                    xytext=(dx, dy),
                    textcoords="offset points",
                    ha=ha,
                    va=va,
                    fontsize=6.5,
                    color="#222222",
                )
                bb = ann.get_window_extent(renderer).expanded(1.06, 1.12)
                overflow = (
                    max(0.0, ax_bbox.x0 - bb.x0)
                    + max(0.0, bb.x1 - ax_bbox.x1)
                    + max(0.0, ax_bbox.y0 - bb.y0)
                    + max(0.0, bb.y1 - ax_bbox.y1)
                )
                overlap_lbl = 0.0
                for pb in placed_boxes:
                    ix = max(0.0, min(bb.x1, pb.x1) - max(bb.x0, pb.x0))
                    iy = max(0.0, min(bb.y1, pb.y1) - max(bb.y0, pb.y0))
                    overlap_lbl += ix * iy
                dot_hit = sum(
                    1.0 for px, py in dot_px
                    if (bb.x0 - 4.0) <= px <= (bb.x1 + 4.0) and (bb.y0 - 4.0) <= py <= (bb.y1 + 4.0)
                )
                score = overflow * 1e5 + overlap_lbl * 1e2 + dot_hit * 500.0 + math.hypot(dx, dy) * 0.5
                if best_score is None or score < best_score:
                    if best_ann is not None:
                        best_ann.remove()
                    best_ann = ann
                    best_score = score
                else:
                    ann.remove()
            if best_ann is not None:
                placed_boxes.append(best_ann.get_window_extent(renderer).expanded(1.06, 1.12))
        ax_sc.axvline(35.0, color="#D9822B", linestyle="--", linewidth=0.9, alpha=0.8)
        ax_sc.axvline(60.0, color="#2E8B57", linestyle="--", linewidth=0.9, alpha=0.8)
        ax_sc.axhline(0.60, color="#D9822B", linestyle="--", linewidth=0.9, alpha=0.8)
        ax_sc.axhline(0.70, color="#2E8B57", linestyle="--", linewidth=0.9, alpha=0.8)
        ax_sc.set_ylim(-0.05, 1.05)
        ax_sc.legend(loc="lower right", fontsize=7.5, frameon=True, facecolor="white", framealpha=0.9)
    else:
        ax_sc.text(0.5, 0.5, "LOO cosine unavailable\n(no channel mapping)", ha="center", va="center", transform=ax_sc.transAxes, fontsize=9, color="#666666")
    ax_sc.set_xlabel("Early 3-10 ms net spikes / trial (median)")
    ax_sc.set_ylabel("Single-trial LOO cosine similarity")
    ax_sc.set_title("Early Response Strength vs Spatial Repeatability", fontsize=10)
    ax_sc.grid(True, linestyle=":", linewidth=0.4, alpha=0.5)

    # Right panel: top 20 ranked horizontal bar chart
    top = records[:20][::-1]
    if top:
        y_pos = np.arange(len(top))
        vals = [r["early_3_10ms_net_median"] or 0.0 for r in top]
        colors = [GRADE_COLORS.get(r["early_3_10ms_grade"], "#777777") for r in top]
        labels = [
            f"{'*' if (r['unit_id'], r['electrode']) in rec_keys else ''}{r['unit_id'].replace('candidate_', 'c')}:{r['electrode']}"
            for r in top
        ]
        ax_bar.barh(y_pos, vals, color=colors, alpha=0.82, height=0.68)
        first_vals = [r["early_3_10ms_first_half"] for r in top]
        last_vals = [r["early_3_10ms_last_half"] for r in top]
        for y, f_v, l_v in zip(y_pos, first_vals, last_vals):
            if f_v is not None:
                ax_bar.scatter(f_v, y, marker="o", s=22, color="#1F4E79", zorder=4)
            if l_v is not None:
                ax_bar.scatter(l_v, y, marker="D", s=20, color="#111111", zorder=4)
        ax_bar.axvline(35.0, color="#D9822B", linestyle="--", linewidth=0.9, alpha=0.8)
        ax_bar.axvline(60.0, color="#2E8B57", linestyle="--", linewidth=0.9, alpha=0.8)
        ax_bar.set_yticks(y_pos)
        ax_bar.set_yticklabels(labels, fontsize=7.5)
        handles = [
            Line2D([0], [0], marker="o", color="w", label="First half mean", markerfacecolor="#1F4E79", markersize=5),
            Line2D([0], [0], marker="D", color="w", label="Last half mean", markerfacecolor="#111111", markersize=5),
        ]
        ax_bar.legend(handles=handles, loc="lower right", fontsize=7.5, frameon=True, facecolor="white", framealpha=0.9)
    else:
        ax_bar.text(0.5, 0.5, "No complete Probe sites", ha="center", va="center", transform=ax_bar.transAxes, fontsize=9, color="#666666")
    ax_bar.set_xlabel("Early 3-10 ms net spikes / trial (median)")
    ax_bar.set_title("Top Candidates & Half-Session Repeatability", fontsize=10)
    ax_bar.grid(True, axis="x", linestyle=":", linewidth=0.4, alpha=0.5)

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def _format_selection_snippet(recommendation: dict) -> str:
    if not recommendation["units"]:
        return ""
    lines = ['SELECTION["units"] = [']
    for u in recommendation["units"]:
        lines.append(f"    {json.dumps(u, ensure_ascii=False)},")
    lines.append("]")
    return "\n".join(lines)


def review_probe_early_window(
    probe_run_dir,
    *,
    well: int = 0,
    out_dir: Path | str | None = None,
    no_plot: bool = False,
    no_save: bool = False,
    min_grade: str = "USABLE",
):
    probe_dir = Path(probe_run_dir).resolve()
    summary_path = probe_dir / "pre_experiment" / "probe_summary.csv"
    if not summary_path.is_file():
        raise FileNotFoundError(f"未找到 probe_summary.csv: {summary_path}")
    cfg_files = sorted(probe_dir.glob("*.cfg"))
    cfg_path = cfg_files[0] if cfg_files else None

    target_dir = Path(out_dir).resolve() if out_dir is not None else (probe_dir / "pre_experiment")

    with summary_path.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))

    records: list[dict] = []
    templates: dict[tuple[str, int], dict[int, float]] = {}

    for row in rows:
        status = (row.get("status") or "").strip()
        if status and status != "complete":
            continue
        unit_id = (row.get("unit_id") or "").strip()
        electrode = _parse_int(row.get("electrode"), default=-1)
        attempt = _parse_int(row.get("attempt"), default=1)
        h5_val = (row.get("h5") or "").strip()
        h5_path = _resolve_h5_path(probe_dir, h5_val, unit_id, electrode, attempt)
        if h5_path is None:
            continue
        onsets_list = _load_onsets(h5_path.parent)
        if not onsets_list:
            continue
        onsets = np.asarray(onsets_list, dtype=float)
        session = read_session(h5_path, cfg_path, well)
        _, early_summary = compute_early_window_metrics(
            session,
            onsets,
            baseline_window_ms=(-50.0, -10.0),
            ratio=1.5,
        )
        tmpl, _ = _site_net_template(
            session,
            onsets,
            early_window_ms=(3.0, 10.0),
            baseline_window_ms=(-50.0, -10.0),
            has_pre_window=bool(early_summary["early_3_10ms_has_pre_window"]),
        )
        templates[(unit_id, electrode)] = tmpl

        resp_raw = (row.get("response_10_50ms_mean") or "").strip()
        if resp_raw:
            resp_mean = _finite_or_none(resp_raw)
        else:
            resp_mean = _finite_or_none(np.mean(count_windows(session.times, onsets + 0.010, 0.040)))

        rec = dict(
            unit_id=unit_id,
            electrode=electrode,
            eligible_10_50=_parse_bool(row.get("eligible", False)),
            success_trials=_parse_int(row.get("success_trials"), default=0),
            all_trials=_parse_int(row.get("all_trials"), default=len(onsets)),
            response_10_50ms_mean=resp_mean,
            **early_summary,
        )
        records.append(rec)

    records.sort(
        key=lambda r: (
            GRADE_RANK.get(r["early_3_10ms_grade"], 9),
            -(r["early_3_10ms_net_median"] if r["early_3_10ms_net_median"] is not None else -1e18),
            r["unit_id"],
            r["electrode"],
        )
    )

    recommendation = _recommend_four_sites(records, templates, probe_dir=probe_dir, min_grade=min_grade)

    csv_path = target_dir / "probe_early_window_review.csv"
    json_path = target_dir / "probe_early_window_recommendation.json"
    png_path = target_dir / "probe_early_window_review.png"

    if not no_save:
        target_dir.mkdir(parents=True, exist_ok=True)
        csv_rows = []
        for r in records:
            row_copy = {k: r.get(k) for k in CSV_FIELDS}
            row_copy["early_3_10ms_reasons"] = "; ".join(r.get("early_3_10ms_reasons") or [])
            csv_rows.append(row_copy)
        write_csv(csv_path, csv_rows, fields=CSV_FIELDS)
        atomic_json(json_path, recommendation)
        if not no_plot:
            _plot_review(records, recommendation, png_path)

    print(
        f"已检查 {len(records)} 个完整 Probe 位点 "
        f"(STRONG={recommendation['summary_counts']['STRONG']}, "
        f"USABLE={recommendation['summary_counts']['USABLE']}, "
        f"WEAK={recommendation['summary_counts']['WEAK']})"
    )
    print(
        f"{'unit':14s} {'elec':>6s} {'grade':>7s} {'pass10_50':>9s} "
        f"{'net_med':>8s} {'pass3_10':>8s} {'ratioLF':>7s} {'loo_cos':>7s} {'reasons'}"
    )
    for r in records:
        net_s = "N/A" if r["early_3_10ms_net_median"] is None else f"{r['early_3_10ms_net_median']:.1f}"
        rlf_s = "N/A" if r["early_3_10ms_ratio_last_first"] is None else f"{r['early_3_10ms_ratio_last_first']:.2f}"
        loo_s = "N/A" if r["early_3_10ms_loo_cos_median"] is None else f"{r['early_3_10ms_loo_cos_median']:.2f}"
        reasons_s = "; ".join(r["early_3_10ms_reasons"])
        print(
            f"{r['unit_id']:14s} {r['electrode']:6d} {r['early_3_10ms_grade']:>7s} "
            f"{r['success_trials']:2d}/{r['all_trials']:<6d} {net_s:>8s} "
            f"{r['early_3_10ms_pass_trials']:2d}/{r['all_trials']:<5d} {rlf_s:>7s} {loo_s:>7s} {reasons_s}"
        )

    print(f"\n自动四位点推荐布局 (min_grade={min_grade}): {recommendation['layout']}")
    for w in recommendation["warnings"]:
        print(f"WARNING: {w}")
    if recommendation["pairs"]:
        for p in recommendation["pairs"]:
            print(f"  {p['pair_id']} ({p['kind']}): {p['electrodes']}")
    if recommendation["pairwise_spatial_cosine"]:
        cos_str = ", ".join(
            f"{k}={'N/A' if v is None else f'{v:.3f}'}"
            for k, v in recommendation["pairwise_spatial_cosine"].items()
        )
        print(f"  3-10 ms 空间模板余弦相似度: {cos_str}")
    snippet = _format_selection_snippet(recommendation)
    if snippet:
        print("\n可粘贴至 run_formal_rcb.py:")
        print(snippet)
    if not no_save:
        print(f"\n输出 CSV: {csv_path}")
        print(f"输出 JSON: {json_path}")
        if not no_plot:
            print(f"输出 PNG: {png_path}")

    return dict(
        records=records,
        recommendation=recommendation,
        csv_path=csv_path if not no_save else None,
        json_path=json_path if not no_save else None,
        png_path=png_path if (not no_save and not no_plot) else None,
    )


def main():
    parser = argparse.ArgumentParser(description="Probe 早窗 3-10 ms 质检与 RCB 四位点自动推荐（只读）")
    parser.add_argument("probe_run_dir", type=Path, help="已有 Probe 结果目录")
    parser.add_argument("--well", type=int, default=0)
    parser.add_argument("--out-dir", type=Path, default=None, help="输出目录，默认为 <probe_run_dir>/pre_experiment")
    parser.add_argument("--no-plot", action="store_true", help="跳过诊断图输出")
    parser.add_argument("--no-save", action="store_true", help="仅终端输出，不写任何文件")
    parser.add_argument("--min-grade", choices=("USABLE", "STRONG"), default="USABLE", help="四位点推荐最低分级")
    args = parser.parse_args()
    review_probe_early_window(
        args.probe_run_dir,
        well=args.well,
        out_dir=args.out_dir,
        no_plot=args.no_plot,
        no_save=args.no_save,
        min_grade=args.min_grade,
    )


if __name__ == "__main__":
    main()
