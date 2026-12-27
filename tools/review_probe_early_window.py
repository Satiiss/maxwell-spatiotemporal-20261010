"""Read-only Probe helper: inspect 3-10 ms early response and first-5 vs last-5 repeatability."""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from analysis.utils.io import read_session


def review_probe_early_window(probe_run_dir, *, well=0):
    probe_dir = Path(probe_run_dir).resolve()
    summary_path = probe_dir / "pre_experiment" / "probe_summary.csv"
    if not summary_path.is_file():
        raise FileNotFoundError(f"未找到 probe_summary.csv: {summary_path}")
    cfg_files = sorted(probe_dir.glob("*.cfg"))
    cfg_path = cfg_files[0] if cfg_files else None

    with summary_path.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))

    out_rows = []
    for row in rows:
        h5_val = row.get("h5", "").strip()
        if row.get("status") != "complete" or not h5_val:
            continue
        h5_path = Path(h5_val)
        if not h5_path.is_file():
            h5_path = probe_dir / h5_val
        manifest_path = h5_path.parent / "trial_manifest.csv"
        if not h5_path.is_file() or not manifest_path.is_file():
            continue
        session = read_session(h5_path, cfg_path, well)
        with manifest_path.open(encoding="utf-8-sig", newline="") as f:
            manifest = list(csv.DictReader(f))
        onsets = [json.loads(m["onsets_sec"])[0] for m in manifest]
        n_trials = len(onsets)
        if n_trials == 0:
            continue
        times = session.times
        early_net, late_net = [], []
        for t0 in onsets:
            base = int(np.searchsorted(times, t0 - 0.010) - np.searchsorted(times, t0 - 0.050))
            early = int(np.searchsorted(times, t0 + 0.010) - np.searchsorted(times, t0 + 0.003))
            late = int(np.searchsorted(times, t0 + 0.050) - np.searchsorted(times, t0 + 0.010))
            early_net.append(early - base * (7.0 / 40.0))
            late_net.append(late - base * (40.0 / 40.0))
        half = n_trials // 2
        e_arr = np.asarray(early_net, dtype=float)
        l_arr = np.asarray(late_net, dtype=float)
        e_first = float(np.mean(e_arr[:half])) if half else float(np.mean(e_arr))
        e_last = float(np.mean(e_arr[half:])) if half else float(np.mean(e_arr))
        l_first = float(np.mean(l_arr[:half])) if half else float(np.mean(l_arr))
        l_last = float(np.mean(l_arr[half:])) if half else float(np.mean(l_arr))
        out_rows.append(
            dict(
                unit_id=row["unit_id"],
                electrode=int(row["electrode"]),
                success_trials=int(row["success_trials"]),
                all_trials=int(row["all_trials"]),
                early_3_10_net_mean=round(float(np.mean(e_arr)), 3),
                early_first_half=round(e_first, 3),
                early_last_half=round(e_last, 3),
                early_ratio_last_first=round(e_last / e_first, 3) if e_first > 0 else "",
                late_10_50_net_mean=round(float(np.mean(l_arr)), 3),
                late_first_half=round(l_first, 3),
                late_last_half=round(l_last, 3),
                late_ratio_last_first=round(l_last / l_first, 3) if l_first > 0 else "",
            )
        )
    out_rows.sort(key=lambda r: (r["unit_id"], -r["early_3_10_net_mean"]))
    out_path = probe_dir / "pre_experiment" / "probe_early_window_review.csv"
    if out_rows:
        with out_path.open("w", encoding="utf-8-sig", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()))
            writer.writeheader()
            writer.writerows(out_rows)
    print(f"已检查 {len(out_rows)} 个完整 Probe 位点；结果保存至 {out_path}")
    print(f"{'unit':14s} {'elec':>6s} {'pass':>6s} {'3-10 net':>9s} {'first5':>7s} {'last5':>7s} {'ratio':>6s} {'10-50 net':>9s}")
    for r in out_rows:
        print(
            f"{r['unit_id']:14s} {r['electrode']:6d} {r['success_trials']:2d}/{r['all_trials']:<3d} "
            f"{r['early_3_10_net_mean']:9.2f} {r['early_first_half']:7.2f} {r['early_last_half']:7.2f} "
            f"{str(r['early_ratio_last_first']):>6s} {r['late_10_50_net_mean']:9.2f}"
        )
    return out_path


def main():
    parser = argparse.ArgumentParser(description="Probe 早窗 3-10 ms 与前后半程重复性只读核查")
    parser.add_argument("probe_run_dir", type=Path, help="已有 Probe 结果目录")
    parser.add_argument("--well", type=int, default=0)
    args = parser.parse_args()
    review_probe_early_window(args.probe_run_dir, well=args.well)


if __name__ == "__main__":
    main()
