"""Fast read-only spontaneous baseline QC tool for pre-experiment chip screening.

Never imports maxlab, configures hardware, modifies source H5/CFG files, or reads
continuous raw voltage datasets. Designed to run directly on a lab computer after
a 3-10 minute spontaneous baseline recording (standalone *.raw.h5 or run directory).
"""
from __future__ import annotations

import argparse
from datetime import datetime
import json
from pathlib import Path
import sys
import yaml

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from analysis.utils.detection.burst import detect_burst_intervals
from analysis.utils.io import read_session

DEFAULT_CONFIG_PATH = ROOT / "config" / "baseline_analysis.yaml"
DEFAULT_BURST_PARAMS = {
    "bin_ms": 1.0,
    "smooth_ms": 50.0,
    "threshold_z": 6.0,
    "min_duration_ms": 30.0,
    "merge_gap_ms": 30.0,
    "min_spikes": 5,
}
STATUS_ORDER = {"PASS": 0, "WARN": 1, "FAIL": 2}
CHECK_LABELS_ZH = {
    "duration_sec": "录制时长 (s)",
    "n_electrodes": "记录电极数",
    "nonburst_mean_elec_hz": "非爆发背景发放率 (Hz/电极)",
    "burst_occupancy_frac": "爆发时间占比",
    "win40_per1k_p90": "40 ms 窗 P90 (每千电极)",
    "win40_mad5_frac": "模拟刺激前爆发污染率",
    "burst_rate_per_min": "自发爆发率 (次/分)",
    "half_ratio_nonburst_rate": "前后半程背景漂移比",
}


def load_burst_config(config_path=None):
    params = dict(DEFAULT_BURST_PARAMS)
    path = Path(config_path) if config_path else DEFAULT_CONFIG_PATH
    if path.is_file():
        cfg = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
        burst_cfg = cfg.get("burst") or {}
        for key in DEFAULT_BURST_PARAMS:
            if key in burst_cfg:
                params[key] = burst_cfg[key]
    return params


def resolve_baseline_h5(target):
    """Resolve a standalone H5 path or run directory to (h5_path, is_run_dir)."""
    path = Path(target).expanduser().resolve()
    if not path.exists():
        raise FileNotFoundError(f"路径不存在: {path}")
    if path.is_file():
        if path.suffix.lower() != ".h5":
            raise ValueError(f"输入文件不是 H5 文件: {path}")
        return path, False

    search_dirs = [
        path / "raw_data" / "spatiotemporal" / "01_pre_spont",
        path / "01_pre_spont",
        path,
    ]
    for sdir in search_dirs:
        if not sdir.is_dir():
            continue
        matches = sorted(sdir.glob("*.raw.h5"))
        if not matches and sdir != path:
            matches = sorted(sdir.glob("*.h5"))
        if len(matches) == 1:
            return matches[0], True
        if len(matches) > 1:
            names = ", ".join(m.name for m in matches[:5])
            raise ValueError(f"目录 {sdir} 中找到多个 H5 文件（请直接指定文件路径）: {names}")
    raise FileNotFoundError(
        f"未在目录 {path} 中找到唯一的自发基线 *.raw.h5（已检查 raw_data/spatiotemporal/01_pre_spont、01_pre_spont 与根目录）"
    )


def _worst_status(*statuses):
    return max(statuses, key=lambda s: STATUS_ORDER.get(s, 0))


def _normalize_intervals(intervals, duration_sec):
    clipped = []
    for a, b in sorted(intervals):
        lo = max(0.0, float(a))
        hi = min(float(duration_sec), float(b))
        if hi <= lo:
            continue
        if clipped and lo <= clipped[-1][1]:
            clipped[-1] = (clipped[-1][0], max(clipped[-1][1], hi))
        else:
            clipped.append((lo, hi))
    return clipped


def _count_spikes_in_intervals(sorted_times, intervals):
    if not intervals or sorted_times.size == 0:
        return 0
    starts = np.asarray([a for a, _ in intervals], dtype=np.float64)
    stops = np.asarray([b for _, b in intervals], dtype=np.float64)
    lo = np.searchsorted(sorted_times, starts, side="left")
    hi = np.searchsorted(sorted_times, stops, side="right")
    return int(np.sum(hi - lo))


def _compute_sliding_window_noise(sorted_times, duration_sec, n_electrodes):
    n_bins = int(np.floor(duration_sec * 1000.0))
    if n_bins < 60:
        return dict(
            n_windows=0,
            win40_median=0.0,
            win40_mean=0.0,
            win40_p90=0.0,
            win40_p95=0.0,
            win40_sd=0.0,
            win40_per1k_p90=0.0,
            win40_mad5_thr=0.0,
            win40_mad5_frac=0.0,
            synth_sham_7ms_net_median=0.0,
            synth_sham_7ms_net_mean=0.0,
            synth_sham_7ms_net_sd=0.0,
            synth_sham_7ms_net_p95=0.0,
            synth_sham_7ms_net_p99=0.0,
        ), np.array([], dtype=np.float64), np.array([], dtype=np.float64)

    bin_idx = np.floor(sorted_times * 1000.0).astype(np.int64)
    bin_idx = bin_idx[(bin_idx >= 0) & (bin_idx < n_bins)]
    bins = np.bincount(bin_idx, minlength=n_bins).astype(np.float64)
    csum = np.concatenate(([0.0], np.cumsum(bins)))

    starts = np.arange(0, n_bins - 60 + 1, 100, dtype=np.int64)
    base_40 = csum[starts + 40] - csum[starts]
    early_7 = csum[starts + 60] - csum[starts + 53]
    sham_net = early_7 - (7.0 / 40.0) * base_40

    med40 = float(np.median(base_40))
    mad40 = float(np.median(np.abs(base_40 - med40)))
    thr_mad5 = med40 + 5.0 * 1.4826 * mad40
    p90 = float(np.percentile(base_40, 90))

    stats = dict(
        n_windows=int(starts.size),
        win40_median=med40,
        win40_mean=float(np.mean(base_40)),
        win40_p90=p90,
        win40_p95=float(np.percentile(base_40, 95)),
        win40_sd=float(np.std(base_40, ddof=1)) if base_40.size > 1 else 0.0,
        win40_per1k_p90=float(p90 * 1000.0 / n_electrodes),
        win40_mad5_thr=float(thr_mad5),
        win40_mad5_frac=float(np.mean(base_40 > thr_mad5)),
        synth_sham_7ms_net_median=float(np.median(sham_net)),
        synth_sham_7ms_net_mean=float(np.mean(sham_net)),
        synth_sham_7ms_net_sd=float(np.std(sham_net, ddof=1)) if sham_net.size > 1 else 0.0,
        synth_sham_7ms_net_p95=float(np.percentile(sham_net, 95)),
        synth_sham_7ms_net_p99=float(np.percentile(sham_net, 99)),
    )
    return stats, base_40, sham_net


def _compute_minute_segments(sorted_times, bursts, duration_sec, n_electrodes):
    segments = []
    n_mins = max(1, int(np.ceil(duration_sec / 60.0)))
    for m in range(n_mins):
        t0 = m * 60.0
        t1 = min(duration_sec, (m + 1) * 60.0)
        seg_dur = t1 - t0
        if seg_dur < 10.0 and m > 0:
            continue
        seg_spikes = int(np.searchsorted(sorted_times, t1, side="left") - np.searchsorted(sorted_times, t0, side="left"))
        seg_bursts = []
        seg_burst_count = 0
        for a, b in bursts:
            if t0 <= a < t1:
                seg_burst_count += 1
            lo, hi = max(t0, a), min(t1, b)
            if hi > lo:
                seg_bursts.append((lo, hi))
        b_dur = sum(hi - lo for lo, hi in seg_bursts)
        nb_dur = max(0.0, seg_dur - b_dur)
        b_spk = _count_spikes_in_intervals(sorted_times, seg_bursts)
        nb_spk = max(0, seg_spikes - b_spk)
        segments.append(
            dict(
                minute=int(m + 1),
                t_start_sec=round(t0, 2),
                t_end_sec=round(t1, 2),
                duration_sec=round(seg_dur, 2),
                burst_count=int(seg_burst_count),
                burst_rate_per_min=round(seg_burst_count / (seg_dur / 60.0), 2),
                total_elec_hz=round(seg_spikes / (seg_dur * n_electrodes), 4),
                nonburst_elec_hz=round(nb_spk / (nb_dur * n_electrodes), 4) if nb_dur > 1e-6 else None,
            )
        )

    half = duration_sec / 2.0
    h_bursts = [sum(1 for a, _ in bursts if a < half), sum(1 for a, _ in bursts if a >= half)]
    half_ratio_burst = (h_bursts[1] / h_bursts[0]) if h_bursts[0] > 0 else None

    nb_rates_half = []
    for t0, t1 in ((0.0, half), (half, duration_sec)):
        dur = t1 - t0
        spk = int(np.searchsorted(sorted_times, t1, side="left") - np.searchsorted(sorted_times, t0, side="left"))
        seg_b = [(max(t0, a), min(t1, b)) for a, b in bursts if min(t1, b) > max(t0, a)]
        b_dur = sum(hi - lo for lo, hi in seg_b)
        b_spk = _count_spikes_in_intervals(sorted_times, seg_b)
        nb_dur = max(0.0, dur - b_dur)
        nb_rates_half.append((max(0, spk - b_spk) / (nb_dur * n_electrodes)) if nb_dur > 1e-6 else None)
    half_ratio_nb = (
        nb_rates_half[1] / nb_rates_half[0]
        if (nb_rates_half[0] is not None and nb_rates_half[1] is not None and nb_rates_half[0] > 1e-9)
        else None
    )
    return segments, half_ratio_burst, half_ratio_nb


def _evaluate_checks(metrics):
    checks = {}

    dur = metrics["duration_sec"]
    if dur >= 120.0:
        checks["duration_sec"] = ("PASS", f"{dur:.1f} s (>=120 s)")
    elif dur >= 60.0:
        checks["duration_sec"] = ("WARN", f"{dur:.1f} s (建议 180-600 s)")
    else:
        checks["duration_sec"] = ("FAIL", f"{dur:.1f} s (<60 s，过短)")

    ne = metrics["n_electrodes"]
    if ne >= 500:
        checks["n_electrodes"] = ("PASS", f"{ne} (>=500)")
    elif ne >= 100:
        checks["n_electrodes"] = ("WARN", f"{ne} (偏少)")
    else:
        checks["n_electrodes"] = ("FAIL", f"{ne} (<100，过少)")

    nb_hz = metrics["nonburst_mean_elec_hz"]
    if nb_hz is None:
        checks["nonburst_mean_elec_hz"] = ("FAIL", "无有效非爆发时段")
    elif nb_hz <= 1.2:
        checks["nonburst_mean_elec_hz"] = ("PASS", f"{nb_hz:.3f} Hz/e (<=1.2)")
    elif nb_hz <= 2.0:
        checks["nonburst_mean_elec_hz"] = ("WARN", f"{nb_hz:.3f} Hz/e (1.2-2.0，底噪偏高)")
    else:
        checks["nonburst_mean_elec_hz"] = ("FAIL", f"{nb_hz:.3f} Hz/e (>2.0，高底噪失控)")

    occ = metrics["burst_occupancy_frac"]
    if occ <= 0.20:
        checks["burst_occupancy_frac"] = ("PASS", f"{occ*100:.1f}% (<=20%)")
    elif occ <= 0.30:
        checks["burst_occupancy_frac"] = ("WARN", f"{occ*100:.1f}% (20%-30%)")
    else:
        checks["burst_occupancy_frac"] = ("FAIL", f"{occ*100:.1f}% (>30%，爆发占位过高)")

    p90_1k = metrics["win40_per1k_p90"]
    if p90_1k <= 200.0:
        checks["win40_per1k_p90"] = ("PASS", f"{p90_1k:.1f} (<=200)")
    elif p90_1k <= 350.0:
        checks["win40_per1k_p90"] = ("WARN", f"{p90_1k:.1f} (200-350，高背景窗增多)")
    else:
        checks["win40_per1k_p90"] = ("FAIL", f"{p90_1k:.1f} (>350，重尾干扰强)")

    mfrac = metrics["win40_mad5_frac"]
    if mfrac <= 0.12:
        checks["win40_mad5_frac"] = ("PASS", f"{mfrac*100:.1f}% (<=12%)")
    elif mfrac <= 0.18:
        checks["win40_mad5_frac"] = ("WARN", f"{mfrac*100:.1f}% (12%-18%)")
    else:
        checks["win40_mad5_frac"] = ("FAIL", f"{mfrac*100:.1f}% (>18%，污染偏高)")

    br = metrics["burst_rate_per_min"]
    quiet_compact = (nb_hz is not None and nb_hz <= 1.2) and (p90_1k <= 200.0)
    if 2.0 <= br <= 20.0:
        checks["burst_rate_per_min"] = ("PASS", f"{br:.1f} 次/分 (2-20，理想范围)")
    elif br < 2.0:
        checks["burst_rate_per_min"] = ("WARN", f"{br:.1f} 次/分 (<2，爆发过稀，网络分析可能受限)")
    elif br <= 35.0:
        checks["burst_rate_per_min"] = ("WARN", f"{br:.1f} 次/分 (20-35，偏活跃)")
    elif quiet_compact:
        checks["burst_rate_per_min"] = ("WARN", f"{br:.1f} 次/分 (>35，但底噪安静且P90低，属紧凑型爆发)")
    else:
        checks["burst_rate_per_min"] = ("FAIL", f"{br:.1f} 次/分 (>35 且伴随高底噪/高P90)")

    hr = metrics["half_ratio_nonburst_rate"]
    if hr is None:
        checks["half_ratio_nonburst_rate"] = ("WARN", "无法计算（前半程非爆发发放率为0）")
    elif 0.5 <= hr <= 2.0:
        checks["half_ratio_nonburst_rate"] = ("PASS", f"{hr:.2f}x (0.5-2.0x)")
    else:
        checks["half_ratio_nonburst_rate"] = ("WARN", f"{hr:.2f}x (超出0.5-2.0x，状态可能仍在漂移)")

    overall = _worst_status(*(v[0] for v in checks.values()))
    if overall == "PASS":
        rec = "推荐上机：底噪安静、爆发适中且平稳，适合推进 Probe 与随机区组正式实验。"
    elif overall == "WARN":
        if br > 35.0 and quiet_compact:
            rec = "谨慎可用：虽爆发频繁但非爆发背景安静、40 ms P90 较低（类似 11-08 型紧凑爆发）；须严格复核 4 个位点早窗强度并保留去爆发统计。"
        elif br < 2.0:
            rec = "谨慎可用：爆发较少，网络候选中心可能不足；可结合 Probe 早窗响应判断或观察是否静置不够。"
        else:
            rec = "谨慎可用：存在中度背景或稳定性预警，建议优先对比同批其他更安静的芯片；若无备选，请确保 4 位点早窗清晰并保留去爆发分析。"
    else:
        rec = "建议换盘或延后：高底噪/高重尾干扰会显著拉低早窗信噪比；若必须使用，请先延长静置复测，并避免与低爆发样本直接混算。"

    return overall, checks, rec


def _save_qc_figure(png_path, h5_name, metrics, checks, overall, diagnostics, bursts, base_40, sham_net, segments):
    fig, axes = plt.subplots(2, 2, figsize=(12.0, 7.6))
    fig.suptitle(
        f"Baseline QC: {h5_name}  |  Status: {overall}  |  "
        f"bursts={metrics['burst_rate_per_min']:.1f}/min  |  "
        f"nonburst={metrics['nonburst_mean_elec_hz'] if metrics['nonburst_mean_elec_hz'] is not None else float('nan'):.2f} Hz/e",
        fontsize=12.0,
        fontweight="bold",
        y=0.975,
    )

    # Panel 1: Smoothed population activity trace (show first 120 s for clear visual inspection)
    ax = axes[0, 0]
    edges = diagnostics.get("edges_sec")
    sm = diagnostics.get("smoothed_counts")
    if edges is not None and sm is not None and sm.size > 0:
        t = edges[:-1]
        show_max = min(120.0, float(metrics["duration_sec"]))
        mask = t <= show_max
        t_plot = t[mask]
        rate_hz_e = sm[mask] / (max(1e-6, float(diagnostics.get("bin_ms", 1.0)) / 1000.0) * metrics["n_electrodes"])
        # Downsample display gently if > 6000 points
        step = max(1, int(np.ceil(t_plot.size / 6000)))
        ax.plot(t_plot[::step], rate_hz_e[::step], color="#1f4e79", linewidth=0.9, label="Smoothed rate (Hz/e)")
        high_th_hz = float(diagnostics["high_threshold"]) / (max(1e-6, float(diagnostics.get("bin_ms", 1.0)) / 1000.0) * metrics["n_electrodes"])
        ax.axhline(high_th_hz, color="#d62728", linestyle="--", linewidth=0.9, label="Burst high thresh")
        for a, b in bursts:
            if a > show_max:
                break
            ax.axvspan(a, min(b, show_max), color="#ffcccc", alpha=0.45, linewidth=0)
        ax.set_xlim(0.0, show_max)
        ax.legend(loc="upper right", fontsize=8.0, frameon=False)
    else:
        ax.text(0.5, 0.5, "No spikes", ha="center", va="center", transform=ax.transAxes)
    ax.set_title("Population Activity (first 120 s, pink = detected burst)", fontsize=9.8)
    ax.set_xlabel("Time (s)", fontsize=9.0)
    ax.set_ylabel("Mean rate (Hz/electrode)", fontsize=9.0)
    ax.grid(True, alpha=0.22)

    # Panel 2: Simulated 40 ms pre-stim array spike count distribution
    ax = axes[0, 1]
    if base_40.size > 0:
        cap = max(float(np.percentile(base_40, 99)), 50.0)
        ax.hist(np.clip(base_40, 0, cap), bins=40, color="#5b9bd5", edgecolor="white", linewidth=0.4, alpha=0.88)
        ax.axvline(metrics["win40_median"], color="#2ca02c", linestyle="-", linewidth=1.4, label=f"Median={metrics['win40_median']:.0f}")
        ax.axvline(metrics["win40_p90"], color="#d95f02", linestyle="--", linewidth=1.4, label=f"P90={metrics['win40_p90']:.0f}")
        ax.axvline(metrics["win40_mad5_thr"], color="#d62728", linestyle=":", linewidth=1.4, label=f"MADx5={metrics['win40_mad5_thr']:.0f} ({metrics['win40_mad5_frac']*100:.1f}%)")
        ax.legend(loc="upper right", fontsize=8.0, frameon=False)
    else:
        ax.text(0.5, 0.5, "Recording < 60 ms", ha="center", va="center", transform=ax.transAxes)
    ax.set_title(f"Simulated 40 ms Pre-stim Count  [P90/1k={metrics['win40_per1k_p90']:.0f}]", fontsize=9.8)
    ax.set_xlabel("Array spikes in 40 ms window (clipped at P99)", fontsize=9.0)
    ax.set_ylabel("Window count", fontsize=9.0)
    ax.grid(True, alpha=0.22)

    # Panel 3: Simulated 7 ms sham net spike residual distribution
    ax = axes[1, 0]
    if sham_net.size > 0:
        lo = min(float(np.percentile(sham_net, 1)), -20.0)
        hi = max(float(np.percentile(sham_net, 99)), 20.0)
        ax.hist(np.clip(sham_net, lo, hi), bins=40, color="#7f7f7f", edgecolor="white", linewidth=0.4, alpha=0.85)
        ax.axvline(0.0, color="#2ca02c", linestyle="-", linewidth=1.1, label="Zero")
        ax.axvline(metrics["synth_sham_7ms_net_p95"], color="#d95f02", linestyle="--", linewidth=1.3, label=f"P95={metrics['synth_sham_7ms_net_p95']:+.1f}")
        ax.legend(loc="upper right", fontsize=8.0, frameon=False)
    else:
        ax.text(0.5, 0.5, "Recording < 60 ms", ha="center", va="center", transform=ax.transAxes)
    ax.set_title(f"Simulated 7 ms Sham Net (SD={metrics['synth_sham_7ms_net_sd']:.1f})", fontsize=9.8)
    ax.set_xlabel("Net array spikes [7 ms - (7/40)*40 ms] (clipped P1-P99)", fontsize=9.0)
    ax.set_ylabel("Window count", fontsize=9.0)
    ax.grid(True, alpha=0.22)

    # Panel 4: Per-minute stationarity
    ax = axes[1, 1]
    if segments:
        mins = [s["minute"] for s in segments]
        brs = [s["burst_rate_per_min"] for s in segments]
        nbs = [s["nonburst_elec_hz"] if s["nonburst_elec_hz"] is not None else np.nan for s in segments]
        l1 = ax.plot(mins, brs, marker="o", color="#d62728", linewidth=1.8, markersize=5.0, label="Burst rate (/min)")
        ax.set_ylabel("Burst rate (per min)", fontsize=9.0, color="#d62728")
        ax.tick_params(axis="y", labelcolor="#d62728")
        ax.set_xticks(mins)
        ax2 = ax.twinx()
        l2 = ax2.plot(mins, nbs, marker="s", color="#1f4e79", linewidth=1.6, markersize=4.5, linestyle="--", label="Non-burst (Hz/e)")
        ax2.axhline(1.2, color="#2ca02c", linestyle=":", linewidth=1.0, alpha=0.8)
        ax2.set_ylabel("Non-burst rate (Hz/electrode)", fontsize=9.0, color="#1f4e79")
        ax2.tick_params(axis="y", labelcolor="#1f4e79")
        lines = l1 + l2
        ax.legend(lines, [l.get_label() for l in lines], loc="upper left", fontsize=8.0, frameon=False)
    else:
        ax.text(0.5, 0.5, "No segments", ha="center", va="center", transform=ax.transAxes)
    ax.set_title("Minute-by-Minute Stationarity", fontsize=9.8)
    ax.set_xlabel("Minute", fontsize=9.0)
    ax.grid(True, alpha=0.22)

    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.945])
    fig.savefig(png_path, dpi=200)
    plt.close(fig)


def evaluate_baseline_h5(h5_path, *, cfg_path=None, well=0, burst_config=None):
    """Run read-only baseline QC metrics on a single H5 file."""
    h5_path = Path(h5_path).expanduser().resolve()
    cfg_resolved = Path(cfg_path).expanduser().resolve() if cfg_path else None
    bcfg = dict(DEFAULT_BURST_PARAMS)
    if burst_config:
        bcfg.update({k: burst_config[k] for k in DEFAULT_BURST_PARAMS if k in burst_config})

    session = read_session(h5_path, cfg_resolved, well)
    n_electrodes = len(session.mapping)
    if n_electrodes <= 0:
        raise ValueError("H5 记录映射为空，无法进行基线质检")
    duration_sec = float(session.duration_sec)
    if not np.isfinite(duration_sec) or duration_sec <= 0:
        raise ValueError(f"录制时长无效: {duration_sec}")

    times = np.asarray(session.times, dtype=np.float64)
    channels = np.asarray(session.channels, dtype=np.int32)
    valid = np.isfinite(times) & (times >= 0.0) & (times < duration_sec)
    times = times[valid]
    channels = channels[valid]
    if times.size > 1 and np.any(np.diff(times) < 0):
        order = np.argsort(times, kind="stable")
        times = times[order]
        channels = channels[order]

    # Per-electrode counts (vectorized via bincount on mapped channels)
    ch_ids = np.array([int(r["channel"]) for r in session.mapping], dtype=np.int32)
    ch_counts = np.bincount(channels, minlength=1024)
    per_elec_rates = ch_counts[ch_ids].astype(np.float64) / duration_sec
    active_gt_0p1 = int(np.count_nonzero(per_elec_rates > 0.1))

    # Build lookup for the repo's standard burst detector (explicit density_fallback=False)
    lookup = {int(c): times[channels == c] for c in np.unique(channels)} if channels.size else {}
    raw_bursts, diagnostics = detect_burst_intervals(lookup, **bcfg, density_fallback=False)
    diagnostics = dict(diagnostics)
    diagnostics["bin_ms"] = bcfg["bin_ms"]
    bursts = _normalize_intervals(raw_bursts, duration_sec)

    total_spikes = int(times.size)
    burst_count = len(bursts)
    burst_rate_per_min = float(burst_count / (duration_sec / 60.0))
    burst_durations_ms = np.asarray([(b - a) * 1000.0 for a, b in bursts], dtype=np.float64)
    burst_duration_sec = float(sum(b - a for a, b in bursts))
    nonburst_duration_sec = max(0.0, duration_sec - burst_duration_sec)
    burst_spikes = _count_spikes_in_intervals(times, bursts)
    nonburst_spikes = max(0, total_spikes - burst_spikes)

    per_burst_spikes = np.array([], dtype=np.int64)
    ibi_sec = np.array([], dtype=np.float64)
    if burst_count >= 1:
        bs = np.asarray([a for a, _ in bursts], dtype=np.float64)
        be = np.asarray([b for _, b in bursts], dtype=np.float64)
        per_burst_spikes = np.searchsorted(times, be, side="right") - np.searchsorted(times, bs, side="left")
        if burst_count >= 2:
            ibi_sec = np.diff(bs)

    win_stats, base_40, sham_net = _compute_sliding_window_noise(times, duration_sec, n_electrodes)
    segments, half_ratio_burst, half_ratio_nb = _compute_minute_segments(times, bursts, duration_sec, n_electrodes)

    metrics = dict(
        h5_path=str(h5_path),
        h5_bytes=int(h5_path.stat().st_size),
        time_origin_source=session.time_origin_source,
        sampling_hz=float(session.sampling_hz),
        duration_sec=duration_sec,
        n_electrodes=int(n_electrodes),
        active_electrodes_gt_0p1hz=active_gt_0p1,
        total_spikes=total_spikes,
        unmapped_spikes=int(session.unmapped_spike_count),
        mean_pop_rate_hz=float(total_spikes / duration_sec),
        mean_elec_rate_hz=float(total_spikes / (duration_sec * n_electrodes)),
        median_elec_rate_hz=float(np.median(per_elec_rates)),
        burst_count=int(burst_count),
        burst_rate_per_min=burst_rate_per_min,
        burst_duration_sec=burst_duration_sec,
        nonburst_duration_sec=nonburst_duration_sec,
        burst_occupancy_frac=float(burst_duration_sec / duration_sec),
        burst_spikes=int(burst_spikes),
        nonburst_spikes=int(nonburst_spikes),
        burst_spike_frac=float(burst_spikes / total_spikes) if total_spikes > 0 else 0.0,
        nonburst_pop_rate_hz=float(nonburst_spikes / nonburst_duration_sec) if nonburst_duration_sec > 1e-6 else None,
        nonburst_mean_elec_hz=(
            float(nonburst_spikes / (nonburst_duration_sec * n_electrodes)) if nonburst_duration_sec > 1e-6 else None
        ),
        burst_dur_ms_median=float(np.median(burst_durations_ms)) if burst_durations_ms.size else 0.0,
        burst_dur_ms_iqr=(
            [float(np.percentile(burst_durations_ms, 25)), float(np.percentile(burst_durations_ms, 75))]
            if burst_durations_ms.size
            else [0.0, 0.0]
        ),
        burst_spikes_median=float(np.median(per_burst_spikes)) if per_burst_spikes.size else 0.0,
        burst_spikes_p90=float(np.percentile(per_burst_spikes, 90)) if per_burst_spikes.size else 0.0,
        ibi_sec_median=float(np.median(ibi_sec)) if ibi_sec.size else None,
        ibi_sec_iqr=(
            [float(np.percentile(ibi_sec, 25)), float(np.percentile(ibi_sec, 75))] if ibi_sec.size else None
        ),
        ibi_lt_1p0s_frac=float(np.mean(ibi_sec < 1.0)) if ibi_sec.size else None,
        ibi_lt_1p5s_frac=float(np.mean(ibi_sec < 1.5)) if ibi_sec.size else None,
        half_ratio_burst_rate=float(half_ratio_burst) if half_ratio_burst is not None else None,
        half_ratio_nonburst_rate=float(half_ratio_nb) if half_ratio_nb is not None else None,
        **win_stats,
    )

    overall, checks, recommendation = _evaluate_checks(metrics)
    report = dict(
        overall_status=overall,
        recommendation=recommendation,
        burst_detector_params=bcfg,
        checks={k: dict(status=v[0], detail=v[1]) for k, v in checks.items()},
        metrics=metrics,
        minute_segments=segments,
        historical_reference=dict(
            nov08_26056_compact_burst="爆发 70.7/min，但非爆发背景仅 0.70 Hz/e、40 ms P90≈153（安静底噪+紧凑爆发，可用但需注意早窗）",
            dec27_26056_night1="爆发 38.0/min，但非爆发背景与 40 ms P90 显著抬高（高背景重尾干扰，建议选更安静盘）",
            dec28_26056_morning2="爆发 64.0/min，刺激前 P90 极高且污染接近 20%（建议换盘）",
        ),
    )
    return report, dict(diagnostics=diagnostics, bursts=bursts, base_40=base_40, sham_net=sham_net, segments=segments)


def _print_report(report, json_path=None, png_path=None):
    m = report["metrics"]
    print("=" * 72)
    print(f"[Baseline QC] 总体结论: {report['overall_status']}")
    print(f"  文件: {m['h5_path']}")
    print(f"  规模: 时长 {m['duration_sec']:.1f} s | 电极 {m['n_electrodes']} (活跃>0.1Hz: {m['active_electrodes_gt_0p1hz']}) | spikes {m['total_spikes']:,}")
    nb_str = f"{m['nonburst_mean_elec_hz']:.3f}" if m["nonburst_mean_elec_hz"] is not None else "N/A"
    print(
        f"  活动: 总平均 {m['mean_elec_rate_hz']:.3f} Hz/e | 非爆发背景 {nb_str} Hz/e | "
        f"爆发 {m['burst_count']} 次 ({m['burst_rate_per_min']:.1f}/min) | 占位 {m['burst_occupancy_frac']*100:.1f}%"
    )
    if m["ibi_sec_median"] is not None:
        print(
            f"  爆发形态: 时长中位 {m['burst_dur_ms_median']:.0f} ms | 脉冲中位 {m['burst_spikes_median']:.0f} (P90={m['burst_spikes_p90']:.0f}) | "
            f"间隔IBI中位 {m['ibi_sec_median']:.2f} s (<1.0s: {m['ibi_lt_1p0s_frac']*100:.1f}%, <1.5s: {m['ibi_lt_1p5s_frac']*100:.1f}%)"
        )
    print(
        f"  模拟窗口噪声: 40ms中位 {m['win40_median']:.0f} / P90 {m['win40_p90']:.0f} (每千电极 {m['win40_per1k_p90']:.1f}) | "
        f"MADx5污染 {m['win40_mad5_frac']*100:.1f}% | 7ms sham SD={m['synth_sham_7ms_net_sd']:.1f}"
    )
    print("-" * 72)
    for key, info in report["checks"].items():
        label = CHECK_LABELS_ZH.get(key, key)
        print(f"  [{info['status']:4s}] {label:<24s}: {info['detail']}")
    print("-" * 72)
    print(f"  建议: {report['recommendation']}")
    if report["minute_segments"]:
        segs = ", ".join(
            f"M{s['minute']}:{s['burst_rate_per_min']:.0f}/m/{(s['nonburst_elec_hz'] if s['nonburst_elec_hz'] is not None else float('nan')):.2f}Hz"
            for s in report["minute_segments"]
        )
        print(f"  分分钟走势: {segs}")
    if json_path is not None:
        print(f"  JSON: {json_path}")
    if png_path is not None:
        print(f"  PNG : {png_path}")
    print("=" * 72)


def run_baseline_qc(target, *, cfg_path=None, well=0, config_path=None, out_dir=None, no_plot=False, no_save=False):
    h5_path, is_run_dir = resolve_baseline_h5(target)
    bcfg = load_burst_config(config_path)
    report, plot_data = evaluate_baseline_h5(h5_path, cfg_path=cfg_path, well=well, burst_config=bcfg)

    json_path = None
    png_path = None
    if not no_save:
        if out_dir is not None:
            dest = Path(out_dir).expanduser().resolve()
        elif is_run_dir:
            dest = Path(target).expanduser().resolve() / "qc"
        else:
            stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
            dest = ROOT / "data" / "baseline_qc" / f"{h5_path.stem}_{stamp}"
        dest.mkdir(parents=True, exist_ok=True)
        json_path = dest / "baseline_qc.json"
        json_path.write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")
        if not no_plot:
            png_path = dest / "baseline_qc.png"
            _save_qc_figure(
                png_path,
                h5_path.name,
                report["metrics"],
                report["checks"],
                report["overall_status"],
                plot_data["diagnostics"],
                plot_data["bursts"],
                plot_data["base_40"],
                plot_data["sham_net"],
                plot_data["segments"],
            )

    _print_report(report, json_path=json_path, png_path=png_path)
    return report


def main():
    parser = argparse.ArgumentParser(description="上机前自发基线快速只读质检（不连接设备、不读raw电压）")
    parser.add_argument("target", type=Path, help="自发基线 *.raw.h5 文件路径，或包含 01_pre_spont 的实验运行目录")
    parser.add_argument("--cfg", type=Path, default=None, help="可选 CFG 文件；不传则直接使用 H5 内置映射")
    parser.add_argument("--well", type=int, default=0, help="Well 编号，Python 从 0 计数（界面 Well 1 对应 0）")
    parser.add_argument("--config", type=Path, default=None, help="可选 baseline_analysis.yaml 路径（用于读取 burst 检测参数）")
    parser.add_argument("--out-dir", type=Path, default=None, help="输出目录（默认运行目录下 qc/ 或 data/baseline_qc/）")
    parser.add_argument("--no-plot", action="store_true", help="只保存 JSON，不生成 diagnostic PNG")
    parser.add_argument("--no-save", action="store_true", help="仅终端打印结果，不写入任何文件")
    args = parser.parse_args()
    report = run_baseline_qc(
        args.target,
        cfg_path=args.cfg,
        well=args.well,
        config_path=args.config,
        out_dir=args.out_dir,
        no_plot=args.no_plot,
        no_save=args.no_save,
    )
    raise SystemExit(0 if report["overall_status"] != "FAIL" else 1)


if __name__ == "__main__":
    main()
