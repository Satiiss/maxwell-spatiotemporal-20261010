"""Fast post-pilot H5 integrity, timing-offset, and 0-8 ms raw-waveform QC tool."""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import sys

import h5py
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from analysis.utils.io import select_segment


def _find_raw_group(seg):
    groups = seg.get("groups", {})
    for name in ("exp", "routed"):
        if name in groups and "raw" in groups[name]:
            return name, groups[name]
    for name, grp in groups.items():
        if "raw" in grp:
            return name, grp
    return None, None


def _load_manifest(path):
    with Path(path).open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        r["electrodes"] = json.loads(r["electrodes"])
        r["event_ids"] = json.loads(r["event_ids"])
        r["onsets_sec"] = json.loads(r["onsets_sec"])
        r["dt_ms"] = float(r["dt_ms"])
    return rows


def check_pilot(run_dir, *, well=0, max_channels=32, rail_margin=2.0):
    run_dir = Path(run_dir).resolve()
    stim_dir = run_dir / "raw_data" / "spatiotemporal" / "02_stim"
    h5_files = sorted(stim_dir.glob("*.raw.h5"))
    if len(h5_files) != 1:
        raise FileNotFoundError(f"预期在 {stim_dir} 找到 1 个 *.raw.h5，实际找到 {len(h5_files)} 个")
    h5_path = h5_files[0]
    manifest_path = stim_dir / "trial_manifest.csv"
    if not manifest_path.is_file():
        raise FileNotFoundError(f"缺失 trial_manifest.csv: {manifest_path}")
    manifest = _load_manifest(manifest_path)

    plan_file = run_dir / "experiment_plan.json"
    plan = json.loads(plan_file.read_text(encoding="utf-8")) if plan_file.is_file() else {}
    planned_trials = plan.get("formal_trial_count")

    with h5py.File(h5_path, "r") as handle:
        seg = select_segment(handle, well)
        fs = float(np.asarray(seg["settings/sampling"]).reshape(-1)[0])
        group_name, raw_grp = _find_raw_group(seg)
        has_raw = raw_grp is not None
        raw_ds = raw_grp["raw"] if has_raw else None
        raw_shape = tuple(int(x) for x in raw_ds.shape) if has_raw else None
        raw_dtype = str(raw_ds.dtype) if has_raw else None

        # Resolve frame origin from frame_nos (raw recording canonical origin).
        if has_raw and "frame_nos" in raw_grp and raw_grp["frame_nos"].size:
            origin = int(raw_grp["frame_nos"][0])
            n_frames = int(raw_ds.shape[1]) if raw_ds.ndim == 2 else 0
        else:
            origin = None
            n_frames = 0

        events_arr = seg["events"][:] if "events" in seg else []
        event_frames = {}
        for row in events_arr:
            eid = int(row["eventid"])
            event_frames.setdefault(eid, []).append(int(row["frameno"]))

        mapping = seg["settings/mapping"][:]
        ele_to_ch = {int(r["electrode"]): int(r["channel"]) for r in mapping if int(r["electrode"]) >= 0}
        ch_xy = {int(r["channel"]): (float(r["x"]), float(r["y"])) for r in mapping if int(r["electrode"]) >= 0}
        raw_channels = [int(c) for c in raw_grp["channels"][:]] if (has_raw and "channels" in raw_grp) else []
        ch_to_row = {ch: i for i, ch in enumerate(raw_channels)}

        # Check event timing offsets across every trial.
        timing_checks = {}
        timing_errors = []
        stim_sites = sorted({e for r in manifest for e in r["electrodes"]})
        sham_count = 0
        for r in manifest:
            eids = r["event_ids"]
            kind = r["kind"]
            if kind == "sham":
                sham_count += 1
                if len(eids) != 1 or len(event_frames.get(eids[0], [])) != 1:
                    timing_errors.append(f"trial {r['trial_id']} sham event mismatch")
                continue
            if kind == "synchronous":
                if len(eids) != 1 or len(event_frames.get(eids[0], [])) != 1:
                    timing_errors.append(f"trial {r['trial_id']} sync event mismatch")
                key = "0 ms"
                timing_checks.setdefault(key, []).append(0.0)
            elif kind == "temporal":
                if len(eids) != 2 or len(event_frames.get(eids[0], [])) != 1 or len(event_frames.get(eids[1], [])) != 1:
                    timing_errors.append(f"trial {r['trial_id']} temporal event mismatch")
                    continue
                df = event_frames[eids[1]][0] - event_frames[eids[0]][0]
                expected_df = round(r["dt_ms"] * fs / 1000.0)
                key = f"{r['dt_ms']:g} ms"
                timing_checks.setdefault(key, []).append(float(df - expected_df))
                if abs(df - expected_df) > 1:
                    timing_errors.append(f"trial {r['trial_id']} dt={r['dt_ms']}ms: diff={df} vs expected={expected_df}")

        timing_summary = {}
        for key, devs in sorted(timing_checks.items(), key=lambda kv: float(kv[0].split()[0])):
            arr = np.asarray(devs, dtype=float)
            timing_summary[key] = dict(
                n=int(arr.size),
                max_abs_frame_error=float(np.max(np.abs(arr))),
                passed=bool(np.max(np.abs(arr)) <= 1.0),
            )

        # Pick representative non-stim channels nearest to stimulation sites (plus fallback to first rows).
        chosen_rows = []
        if has_raw and raw_channels:
            stim_chs = {ele_to_ch[e] for e in stim_sites if e in ele_to_ch}
            stim_coords = [ch_xy[c] for c in stim_chs if c in ch_xy]
            candidates = []
            for ch in raw_channels:
                if ch in stim_chs or ch not in ch_xy:
                    continue
                if stim_coords:
                    dist = min(np.hypot(ch_xy[ch][0] - sx, ch_xy[ch][1] - sy) for sx, sy in stim_coords)
                else:
                    dist = 0.0
                candidates.append((dist, ch_to_row[ch]))
            candidates.sort()
            chosen_rows = sorted(row for _, row in candidates[:max_channels])
            if not chosen_rows:
                chosen_rows = list(range(min(max_channels, raw_ds.shape[0])))

        # Extract [-2, +10] ms snippets around the anchor (S2 for temporal, S1/sync/sham otherwise).
        pre_n = round(0.002 * fs)
        post_n = round(0.010 * fs)
        t_ms = (np.arange(-pre_n, post_n + 1) / fs) * 1000.0
        target_labels = ["sham", "single", "0 ms", "1 ms", "2 ms", "3 ms"]
        snippets = {lab: [] for lab in target_labels}

        # Determine ADC rail limits cleanly for int16 (10-bit 0..1023 typical on MaxOne or full int16).
        rail_lo, rail_hi = None, None
        if has_raw and chosen_rows and n_frames > pre_n + post_n + 1:
            sample_slice = np.asarray(raw_ds[chosen_rows[:8], :min(n_frames, int(fs * 2))], dtype=float)
            smin, smax = float(np.min(sample_slice)), float(np.max(sample_slice))
            if smin >= -5 and smax <= 1028:
                rail_lo, rail_hi = 0.0 + rail_margin, 1023.0 - rail_margin
            else:
                rail_lo, rail_hi = float(np.iinfo(np.int16).min) + 10.0, float(np.iinfo(np.int16).max) - 10.0

            for r in manifest:
                if r["kind"] == "sham":
                    lab = "sham"
                    eid_anchor = r["event_ids"][0]
                    eid_first = r["event_ids"][0]
                elif r["kind"] == "single":
                    lab = "single"
                    eid_anchor = r["event_ids"][0]
                    eid_first = r["event_ids"][0]
                elif r["kind"] == "synchronous":
                    lab = "0 ms"
                    eid_anchor = r["event_ids"][0]
                    eid_first = r["event_ids"][0]
                elif r["kind"] == "temporal" and r["dt_ms"] in (1.0, 2.0, 3.0):
                    lab = f"{r['dt_ms']:g} ms"
                    eid_anchor = r["event_ids"][1]  # Anchor plotted window at S2.
                    eid_first = r["event_ids"][0]   # Baseline window strictly before S1!
                else:
                    continue
                frames_anchor = event_frames.get(eid_anchor, [])
                frames_first = event_frames.get(eid_first, [])
                if len(frames_anchor) != 1 or len(frames_first) != 1:
                    continue
                idx = frames_anchor[0] - origin
                idx_s1 = frames_first[0] - origin
                if idx - pre_n < 0 or idx + post_n >= n_frames or idx_s1 - pre_n < 0:
                    continue
                block = np.asarray(raw_ds[chosen_rows, idx - pre_n : idx + post_n + 1], dtype=float)
                # Always compute baseline offset & noise from [-2.0, -0.5) ms BEFORE S1 (never contaminated by S1).
                base_end = max(1, pre_n - round(0.0005 * fs))
                base_block = np.asarray(raw_ds[chosen_rows, idx_s1 - pre_n : idx_s1 - pre_n + base_end], dtype=float)
                med = np.median(base_block, axis=1, keepdims=True)
                snippets[lab].append((block, block - med, base_block - med))

        waveform_metrics = {}
        post_0_8 = (t_ms >= 0.0) & (t_ms <= 8.0)
        fig_curves = {}
        for lab in target_labels:
            entries = snippets[lab]
            if not entries:
                waveform_metrics[lab] = dict(n_trials=0, status="missing")
                continue
            raw_stack = np.stack([e[0] for e in entries], axis=0)      # (trials, ch, t)
            centered = np.stack([e[1] for e in entries], axis=0)       # (trials, ch, t)
            pre_vals = np.stack([e[2] for e in entries], axis=0)       # (trials, ch, base_t)
            sat_mask = (raw_stack[:, :, post_0_8] <= rail_lo) | (raw_stack[:, :, post_0_8] >= rail_hi)
            sat_frac = float(np.mean(sat_mask))
            noise_mad = float(np.median(np.abs(pre_vals - np.median(pre_vals)))) * 1.4826
            noise_sd = max(noise_mad, float(np.std(pre_vals)), 1e-6)
            p95_env = np.percentile(np.abs(centered), 95, axis=(0, 1))
            med_trace = np.median(centered, axis=(0, 1))
            # Estimate last time in [0, 8] ms where 95th-percentile deviation exceeds 5x baseline noise.
            exceed = np.where((t_ms >= 0.0) & (t_ms <= 8.0) & (p95_env > 5.0 * noise_sd))[0]
            recovery_ms = float(t_ms[exceed[-1]]) if exceed.size else 0.0
            status = "PASS" if (sat_frac < 0.01 and recovery_ms <= 3.5) else "WARN"
            waveform_metrics[lab] = dict(
                n_trials=int(raw_stack.shape[0]),
                n_channels=int(raw_stack.shape[1]),
                saturation_frac_0_8ms=sat_frac,
                baseline_noise_adc=noise_sd,
                peak_p95_adc_0_8ms=float(np.max(p95_env[post_0_8])),
                recovery_ms_5x_noise=recovery_ms,
                status=status,
            )
            fig_curves[lab] = dict(t_ms=t_ms, p95=p95_env, med=med_trace, thresh=5.0 * noise_sd)

    qc_dir = run_dir / "qc"
    qc_dir.mkdir(exist_ok=True)
    report = dict(
        h5_path=str(h5_path),
        h5_bytes=int(h5_path.stat().st_size),
        sampling_hz=fs,
        has_raw=has_raw,
        raw_group=group_name,
        raw_shape=raw_shape,
        raw_dtype=raw_dtype,
        trial_count=len(manifest),
        planned_trial_count=planned_trials,
        sham_trial_count=sham_count,
        timing_summary=timing_summary,
        timing_error_count=len(timing_errors),
        timing_errors=timing_errors[:20],
        waveform_metrics=waveform_metrics,
        overall_status=(
            "FAIL"
            if (not has_raw or len(timing_errors) > 0 or (planned_trials is not None and len(manifest) != planned_trials))
            else ("WARN" if any(v.get("status") == "WARN" for v in waveform_metrics.values()) else "PASS")
        ),
    )
    json_path = qc_dir / "pilot_waveform_qc.json"
    json_path.write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")

    # 2x3 diagnostic waveform envelope plot.
    fig, axes = plt.subplots(2, 3, figsize=(12.2, 6.8), sharex=True, sharey=False)
    fig.suptitle(
        f"RCB Pilot Raw-Waveform QC  |  {run_dir.name}  |  status: {report['overall_status']}",
        fontsize=12.5,
        fontweight="bold",
        y=0.97,
    )
    for ax, lab in zip(axes.flat, target_labels):
        info = waveform_metrics[lab]
        ax.axvspan(0.0, 3.0, color="#fde2e4", alpha=0.55, label="0-3 ms blanking ref")
        ax.axvline(0.0, color="#b22222", linestyle="--", linewidth=1.0, label="Anchor pulse (0 ms)")
        if lab in fig_curves:
            c = fig_curves[lab]
            ax.plot(c["t_ms"], c["p95"], color="#1f4e79", linewidth=1.6, label="95th pct |V - base|")
            ax.plot(c["t_ms"], np.abs(c["med"]), color="#5b9bd5", linewidth=1.0, alpha=0.85, label="|median|")
            ax.axhline(c["thresh"], color="#d95f02", linestyle=":", linewidth=1.1, label="5x baseline noise")
            rec = info["recovery_ms_5x_noise"]
            if rec > 0:
                ax.axvline(rec, color="#2ca02c", linestyle="-.", linewidth=1.0, label="Recovery (≤5x noise)")
                ax.text(
                    rec + 0.15,
                    0.92,
                    f"{rec:.2f} ms",
                    transform=ax.get_xaxis_transform(),
                    color="#1b7a1b",
                    fontsize=7.8,
                    va="top",
                )
            ax.set_title(
                f"{lab}  (n={info['n_trials']}, sat={info['saturation_frac_0_8ms']*100:.2f}%, {info['status']})",
                fontsize=9.8,
            )
        else:
            ax.text(0.5, 0.5, "No raw data", ha="center", va="center", transform=ax.transAxes, fontsize=10)
            ax.set_title(lab, fontsize=9.8)
        ax.set_xlim(-2.0, 10.0)
        ax.grid(True, alpha=0.22)
        ax.tick_params(labelsize=8.5)
    for ax in axes[1, :]:
        ax.set_xlabel("Time from anchor pulse (ms)", fontsize=9.5)
    for ax in axes[:, 0]:
        ax.set_ylabel("|Voltage - baseline| (ADC)", fontsize=9.5)
    legend_map = {}
    for ax in axes.flat:
        for h, l in zip(*ax.get_legend_handles_labels()):
            if l not in legend_map:
                legend_map[l] = h
    if legend_map:
        fig.legend(
            list(legend_map.values()),
            list(legend_map.keys()),
            loc="lower center",
            ncol=3,
            frameon=False,
            fontsize=8.3,
            bbox_to_anchor=(0.5, 0.008),
        )
    fig.tight_layout(rect=[0.0, 0.075, 1.0, 0.935])
    png_path = qc_dir / "pilot_waveform_qc.png"
    fig.savefig(png_path, dpi=300)
    plt.close(fig)

    print(f"[Pilot QC] {report['overall_status']} | H5={h5_path.name} ({report['h5_bytes']/1e6:.2f} MB)")
    print(f"  raw={has_raw} (group={group_name}, shape={raw_shape}) | trials={len(manifest)}/{planned_trials} | sham={sham_count}")
    print(f"  timing_errors={len(timing_errors)} | intervals={timing_summary}")
    for lab in target_labels:
        m = waveform_metrics[lab]
        if m.get("n_trials", 0) > 0:
            print(
                f"  {lab:6s}: n={m['n_trials']:2d} sat={m['saturation_frac_0_8ms']*100:5.2f}% "
                f"rec={m['recovery_ms_5x_noise']:4.2f} ms peak95={m['peak_p95_adc_0_8ms']:6.1f} ADC [{m['status']}]"
            )
    print(f"  saved: {json_path}")
    print(f"  saved: {png_path}")
    return report


def main():
    parser = argparse.ArgumentParser(description="RCB 试跑原始波形与脉冲时序快速质检")
    parser.add_argument("run_dir", type=Path, help="试跑输出目录（包含 raw_data/spatiotemporal/02_stim）")
    parser.add_argument("--well", type=int, default=0)
    parser.add_argument("--max-channels", type=int, default=32)
    args = parser.parse_args()
    report = check_pilot(args.run_dir, well=args.well, max_channels=args.max_channels)
    raise SystemExit(0 if report["overall_status"] != "FAIL" else 1)


if __name__ == "__main__":
    main()
