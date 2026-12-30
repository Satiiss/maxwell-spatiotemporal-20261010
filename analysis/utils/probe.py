"""Window counts, non-burst background and deterministic site ranking."""
from __future__ import annotations

import math
import numpy as np


DEFAULT_EARLY_WINDOW_CRITERIA = {
    "early_window_ms": (3.0, 10.0),
    "baseline_window_ms": (-50.0, -10.0),
    "ratio": 1.5,
    "strong": {
        "net_median_min": 60.0,
        "pass_fraction_min": 0.8,
        "ratio_min": 0.5,
        "ratio_max": 2.0,
        "loo_cos_min": 0.70,
    },
    "usable": {
        "net_median_min": 35.0,
        "pass_fraction_min": 0.6,
        "ratio_min": 0.4,
        "ratio_max": 2.5,
        "loo_cos_min": 0.60,
    },
}


def _finite_or_none(v):
    if v is None or isinstance(v, bool):
        return None
    try:
        f = float(v)
    except (TypeError, ValueError):
        return None
    return f if math.isfinite(f) else None


def compute_early_spatial_matrix(session, stim_times, early_window_ms=(3.0, 10.0)):
    """Count spikes per trial and channel in [t0+lo, t0+hi) ms.

    Returns float64 array of shape (len(stim_times), n_channels), or None when
    ``session`` has no ``channels`` attribute.
    """
    channels = getattr(session, "channels", None)
    if channels is None:
        return None
    times = np.asarray(session.times, dtype=float)
    ch_arr = np.asarray(channels, dtype=np.int64)
    if times.size > 1 and np.any(np.diff(times) < 0):
        order = np.argsort(times, kind="stable")
        times = times[order]
        ch_arr = ch_arr[order]
    stim_times = np.asarray(stim_times, dtype=float)
    mapping = getattr(session, "mapping", None)
    if mapping:
        ch_ids = np.array(list(dict.fromkeys(int(r["channel"]) for r in mapping)), dtype=np.int64)
    elif ch_arr.size:
        ch_ids = np.unique(ch_arr)
    else:
        ch_ids = np.array([], dtype=np.int64)
    n_trials = len(stim_times)
    n_ch = len(ch_ids)
    mat = np.zeros((n_trials, n_ch), dtype=np.float64)
    if n_trials == 0 or n_ch == 0 or times.size == 0:
        return mat
    ch_to_col = {int(c): idx for idx, c in enumerate(ch_ids)}
    lo, hi = map(float, early_window_ms)
    starts = stim_times + lo / 1000.0
    ends = stim_times + hi / 1000.0
    i_starts = np.searchsorted(times, starts, side="left")
    i_ends = np.searchsorted(times, ends, side="left")
    for row_idx, (i0, i1) in enumerate(zip(i_starts, i_ends)):
        if i1 <= i0:
            continue
        cols = [ch_to_col[c] for c in ch_arr[i0:i1].tolist() if c in ch_to_col]
        if cols:
            mat[row_idx] = np.bincount(cols, minlength=n_ch)
    return mat


def _strict_loo_cosine_stats(X):
    """Leave-one-out single-trial spatial cosine similarity statistics.

    ``pct_ge_070`` is a percentage in [0, 100]. All float fields are JSON-safe.
    """
    X = np.asarray(X, dtype=np.float64)
    if X.ndim != 2 or X.shape[0] == 0:
        return dict(n_valid=0, n_zero_trial=0, median=None, q25=None, q75=None, pct_ge_070=None)
    norms = np.linalg.norm(X, axis=1)
    n_zero_trial = int(np.sum(norms <= 0.0))
    if X.shape[0] < 2 or X.shape[1] == 0:
        return dict(n_valid=0, n_zero_trial=n_zero_trial, median=None, q25=None, q75=None, pct_ge_070=None)
    total = np.sum(X, axis=0)
    cos_vals = []
    for i in range(X.shape[0]):
        if norms[i] <= 0.0 or not math.isfinite(float(norms[i])):
            continue
        template = total - X[i]
        t_norm = float(np.linalg.norm(template))
        if t_norm <= 0.0 or not math.isfinite(t_norm):
            continue
        val = float(np.dot(X[i], template) / (float(norms[i]) * t_norm))
        if math.isfinite(val):
            cos_vals.append(val)
    if not cos_vals:
        return dict(n_valid=0, n_zero_trial=n_zero_trial, median=None, q25=None, q75=None, pct_ge_070=None)
    arr = np.asarray(cos_vals, dtype=np.float64)
    return dict(
        n_valid=int(arr.size),
        n_zero_trial=n_zero_trial,
        median=_finite_or_none(np.median(arr)),
        q25=_finite_or_none(np.percentile(arr, 25)),
        q75=_finite_or_none(np.percentile(arr, 75)),
        pct_ge_070=_finite_or_none(100.0 * np.mean(arr >= 0.70)),
    )


def compute_early_window_metrics(
    session,
    stim_times,
    *,
    early_window_ms=(3.0, 10.0),
    baseline_window_ms=(-50.0, -10.0),
    ratio=1.5,
    criteria=None,
    fallback_baseline_mean=None,
    fallback_baseline_window_ms=40.0,
):
    """Compute early 3-10 ms response strength, repeatability, and LOO cosine metrics."""
    crit = criteria if criteria is not None else DEFAULT_EARLY_WINDOW_CRITERIA
    stim_times = np.asarray(stim_times, dtype=float)
    n = len(stim_times)
    lo, hi = map(float, early_window_ms)
    b_lo, b_hi = map(float, baseline_window_ms)
    scale = (hi - lo) / (b_hi - b_lo)
    has_pre_window = bool(n > 0 and np.all(stim_times + b_lo / 1000.0 >= 0.0))

    if n == 0:
        summary = dict(
            early_3_10ms_mean=None,
            early_3_10ms_median=None,
            early_3_10ms_net_mean=None,
            early_3_10ms_net_median=None,
            early_3_10ms_base_scaled_median=None,
            early_3_10ms_snr=None,
            early_3_10ms_pass_trials=0,
            early_3_10ms_first_half=None,
            early_3_10ms_last_half=None,
            early_3_10ms_ratio_last_first=None,
            early_3_10ms_loo_cos_median=None,
            early_3_10ms_loo_cos_pct_ge_070=None,
            early_3_10ms_prestim_burst_trials=0,
            early_3_10ms_has_pre_window=False,
            early_3_10ms_grade="WEAK",
            early_3_10ms_eligible=False,
            early_3_10ms_reasons=["no_trials"],
        )
        return [], summary

    if has_pre_window:
        base_counts = count_windows(session.times, stim_times + b_lo / 1000.0, (b_hi - b_lo) / 1000.0)
        base_scaled = base_counts.astype(float) * scale
    else:
        base_counts = None
        if fallback_baseline_mean is not None:
            fb_width = float(fallback_baseline_window_ms)
            base_scaled = np.full(n, float(fallback_baseline_mean) * ((hi - lo) / fb_width), dtype=float)
        else:
            base_scaled = np.zeros(n, dtype=float)

    early_raw = count_windows(session.times, stim_times + lo / 1000.0, (hi - lo) / 1000.0)
    early_net = early_raw.astype(float) - base_scaled
    early_pass = (early_raw > float(ratio) * base_scaled) & (early_net > 0.0)

    if base_counts is not None and len(base_counts) >= 5:
        med = float(np.median(base_counts))
        mad = float(np.median(np.abs(base_counts - med)))
        burst_flags = (base_counts > med + 5.0 * 1.4826 * mad) if mad > 0 else np.zeros(n, dtype=bool)
    else:
        burst_flags = np.zeros(n, dtype=bool)

    half = n // 2
    if half >= 1:
        first_half = float(np.mean(early_net[:half]))
        last_half = float(np.mean(early_net[half:]))
    else:
        first_half = float(np.mean(early_net))
        last_half = float(np.mean(early_net))
    ratio_last_first = _finite_or_none(last_half / first_half) if first_half > 0 else None

    if getattr(session, "channels", None) is not None:
        X = compute_early_spatial_matrix(session, stim_times, early_window_ms=(lo, hi))
        loo_stats = _strict_loo_cosine_stats(X)
        loo_cos_median = loo_stats["median"]
        loo_cos_pct_ge_070 = loo_stats["pct_ge_070"]
    else:
        loo_cos_median = None
        loo_cos_pct_ge_070 = None

    early_mean = _finite_or_none(np.mean(early_raw))
    early_median = _finite_or_none(np.median(early_raw))
    net_mean = _finite_or_none(np.mean(early_net))
    net_median = _finite_or_none(np.median(early_net))
    base_scaled_median = _finite_or_none(np.median(base_scaled))
    snr = (
        _finite_or_none(net_median / max(base_scaled_median, 1.0))
        if (net_median is not None and base_scaled_median is not None)
        else None
    )
    pass_trials = int(np.sum(early_pass))
    prestim_burst_trials = int(np.sum(burst_flags))

    def _check_tier(tier_cfg):
        reasons = []
        nm_min = float(tier_cfg["net_median_min"])
        if net_median is None or net_median < nm_min:
            reasons.append(f"net_median<{nm_min:g}")
        pass_req = math.ceil(float(tier_cfg["pass_fraction_min"]) * n - 1e-9)
        if pass_trials < pass_req:
            reasons.append(f"pass<{pass_req}/{n}")
        r_min = float(tier_cfg["ratio_min"])
        r_max = float(tier_cfg["ratio_max"])
        if ratio_last_first is None or not (r_min <= ratio_last_first <= r_max):
            reasons.append("ratio_lf_out_of_range")
        lc_min = float(tier_cfg["loo_cos_min"])
        if loo_cos_median is not None and loo_cos_median < lc_min:
            reasons.append(f"loo_cos<{lc_min:.2f}")
        return reasons

    strong_reasons = _check_tier(crit["strong"])
    usable_reasons = _check_tier(crit["usable"])
    if not strong_reasons:
        grade = "STRONG"
        reasons = []
    elif not usable_reasons:
        grade = "USABLE"
        reasons = strong_reasons
    else:
        grade = "WEAK"
        reasons = usable_reasons

    per_trial = [
        dict(
            early_3_10ms=int(r),
            early_3_10ms_base_scaled=_finite_or_none(bs),
            early_3_10ms_net=_finite_or_none(en),
            early_3_10ms_pass=bool(ep),
            prestim_burst_flag=bool(bf),
        )
        for r, bs, en, ep, bf in zip(early_raw, base_scaled, early_net, early_pass, burst_flags)
    ]
    summary = dict(
        early_3_10ms_mean=early_mean,
        early_3_10ms_median=early_median,
        early_3_10ms_net_mean=net_mean,
        early_3_10ms_net_median=net_median,
        early_3_10ms_base_scaled_median=base_scaled_median,
        early_3_10ms_snr=snr,
        early_3_10ms_pass_trials=pass_trials,
        early_3_10ms_first_half=_finite_or_none(first_half),
        early_3_10ms_last_half=_finite_or_none(last_half),
        early_3_10ms_ratio_last_first=ratio_last_first,
        early_3_10ms_loo_cos_median=loo_cos_median,
        early_3_10ms_loo_cos_pct_ge_070=loo_cos_pct_ge_070,
        early_3_10ms_prestim_burst_trials=prestim_burst_trials,
        early_3_10ms_has_pre_window=has_pre_window,
        early_3_10ms_grade=grade,
        early_3_10ms_eligible=bool(grade in ("STRONG", "USABLE")),
        early_3_10ms_reasons=reasons,
    )
    return per_trial, summary


def count_windows(times, starts, width_sec):
    times = np.sort(np.asarray(times, float))
    starts = np.asarray(starts, float)
    return np.searchsorted(times, starts + width_sec, side="left") - np.searchsorted(times, starts, side="left")


def baseline_distribution(times, duration_sec, bursts, window_ms=40):
    width = float(window_ms) / 1000
    if width <= 0 or duration_sec < width:
        raise ValueError("基线窗口或基线时长无效")
    starts = np.arange(0, duration_sec - width + 1e-9, width)
    mask = np.ones(starts.size, bool)
    for a, b in bursts:
        mask &= ~((starts < b) & (starts + width > a))
    starts = starts[mask]
    if len(starts) < 20:
        raise ValueError("去除burst后的背景窗口不足20个，不能判定probe")
    counts = count_windows(times, starts, width)
    return dict(window_ms=window_ms, windows=int(len(counts)), mean=float(counts.mean()),
                variance=float(counts.var(ddof=1)), sd=float(counts.std(ddof=1)),
                background_rate_hz=float(counts.mean() / width), counts=counts, starts=starts)


def response_threshold(baseline, rule):
    if rule == "mean_plus_3sd":
        return baseline["mean"] + 3 * baseline["sd"]
    if rule == "mean_plus_3variance":
        return baseline["mean"] + 3 * baseline["variance"]
    raise ValueError("请在probe.threshold_rule中明确三倍标准差或三倍方差；禁止隐式替换")


def validate_paired_config(cfg):
    before = np.asarray(cfg.get('paired_baseline_window_ms', [-50., -10.]), dtype=float)
    after = np.asarray(cfg['response_window_ms'], dtype=float)
    ratio = float(cfg.get('response_to_baseline_ratio', 1.5))
    if before.shape!=(2,) or after.shape!=(2,) or not np.array_equal(before,[-50.,-10.]) or not np.array_equal(after,[10.,50.]):
        raise ValueError('paired_pre_stim_ratio要求前窗[-50,-10]ms、后窗[10,50]ms')
    if not np.isfinite(ratio) or ratio<=0:
        raise ValueError('response_to_baseline_ratio必须为有限正数')


def minimum_probe_successes(cfg):
    """Explicit inclusive trial count, or the legacy strict-fraction rule."""
    trials = cfg.get("trials_per_electrode", 10)
    if isinstance(trials, bool) or not isinstance(trials, (int, np.integer)) or trials < 1:
        raise ValueError("trials_per_electrode必须为正整数")
    minimum = cfg.get("min_success_trials")
    if minimum is not None:
        if isinstance(minimum, bool) or not isinstance(minimum, (int, np.integer)) or not 1 <= minimum <= trials:
            raise ValueError("min_success_trials必须为1至总trial数之间的整数")
        return int(minimum)
    threshold = float(cfg["success_fraction_threshold"])
    if not math.isfinite(threshold) or not 0 <= threshold < 1:
        raise ValueError("success_fraction_threshold必须在[0,1)内")
    return math.floor(threshold * trials) + 1


def evaluate_probe(session, stim_times, baseline, cfg):
    minimum = minimum_probe_successes(cfg)
    stim_times = np.asarray(stim_times, float)
    lo, hi = map(float, cfg["response_window_ms"])
    paired = cfg['threshold_rule'] == 'paired_pre_stim_ratio'
    if not paired and not np.isclose(hi - lo, baseline["window_ms"]):
        raise ValueError("背景与响应窗口宽度不一致，必须重算同宽基线分布")
    if not len(stim_times) or stim_times.min() < 0 or stim_times.max() + hi / 1000 > session.duration_sec:
        raise ValueError("刺激窗口超出H5录制范围")
    artifacts = count_windows(session.times, stim_times, 0.003)
    generic_artifacts = count_windows(session.times, stim_times, 0.002)
    response = count_windows(session.times, stim_times + lo / 1000, (hi - lo) / 1000)
    if paired:
        validate_paired_config(cfg)
        before_lo, before_hi = map(float, cfg.get('paired_baseline_window_ms', [-50., -10.]))
        ratio = float(cfg.get('response_to_baseline_ratio', 1.5))
        if not np.isfinite([before_lo, before_hi, ratio]).all() or ratio <= 0 or not before_lo < before_hi <= 0:
            raise ValueError('刺激前窗口或响应倍数无效')
        if np.any(stim_times + before_lo / 1000 < 0):
            raise ValueError('刺激前背景窗口超出H5录制范围，不能将未录制部分视为零')
        before = count_windows(session.times, stim_times + before_lo / 1000, (before_hi-before_lo)/1000)
        thresholds = ratio * before * (hi-lo)/(before_hi-before_lo)
        threshold = None  # This rule has one threshold per trial, not one global threshold.
    else:
        threshold = response_threshold(baseline, cfg["threshold_rule"])
        thresholds = np.full(len(stim_times), threshold)
    success = response > thresholds
    artifact_valid = artifacts > int(cfg["artifact_min_spikes"])
    trials = [dict(trial=i + 1, stim_time_sec=float(t), artifact_0_3ms=int(a),
                   artifact_0_2ms=int(g), response_10_50ms=int(r), response_threshold=float(th),
                   response_success=bool(s), artifact_valid=bool(v),
                   success=bool(s and (v or not cfg["enforce_artifact_qc"])))
              for i, (t, a, g, r, th, s, v) in enumerate(zip(stim_times, artifacts, generic_artifacts, response, thresholds, success, artifact_valid))]
    if paired:
        for row, count in zip(trials, before):
            row.update(baseline_minus50_minus10ms=int(count),
                       baseline_rate_hz=float(count/((before_hi-before_lo)/1000)),
                       response_rate_hz=float(row['response_10_50ms']/((hi-lo)/1000)),
                       paired_baseline_window_ms=[before_lo,before_hi], response_to_baseline_ratio=ratio)
    successful = sum(row["success"] for row in trials)
    fraction = successful / len(trials)
    site_success = (len(trials) == cfg.get("trials_per_electrode", 10) and successful >= minimum
                    if cfg.get("min_success_trials") is not None
                    else fraction > cfg["success_fraction_threshold"])
    artifact_file_valid = float(artifacts.mean()) > cfg["artifact_min_spikes"]
    summary = dict(success_trials=successful, all_trials=len(trials), success_fraction=float(fraction),
                   eligible=bool(site_success and
                                 (artifact_file_valid or not cfg["enforce_artifact_qc"])),
                   min_success_trials=minimum,
                   artifact_0_3ms_mean=float(artifacts.mean()), artifact_0_3ms_total=int(artifacts.sum()),
                   artifact_0_2ms_mean=float(generic_artifacts.mean()),
                   generic_delivery_valid=bool(generic_artifacts.mean() >= 200),
                   response_10_50ms_mean=float(response.mean()), response_10_50ms_total=int(response.sum()),
                   artifact_file_valid=artifact_file_valid, response_threshold=threshold,
                   threshold_rule=cfg["threshold_rule"], response_window_ms=[lo, hi])
    if paired:
        summary.update(paired_baseline_window_ms=[before_lo,before_hi], response_to_baseline_ratio=ratio,
                       trial_specific_threshold=True, response_threshold_mean=float(thresholds.mean()),
                       baseline_minus50_minus10ms_mean=float(before.mean()))
    early_trials, early_summary = compute_early_window_metrics(
        session,
        stim_times,
        baseline_window_ms=tuple(cfg.get("paired_baseline_window_ms") or (-50.0, -10.0)),
        ratio=float(cfg.get("response_to_baseline_ratio", 1.5)),
        fallback_baseline_mean=(baseline["mean"] if baseline and "mean" in baseline else None),
        fallback_baseline_window_ms=(baseline["window_ms"] if baseline and "window_ms" in baseline else 40.0),
    )
    for row, e_row in zip(trials, early_trials):
        row.update(e_row)
    summary.update(early_summary)
    enforce_early = bool(cfg.get("enforce_early_window_qc", False))
    if enforce_early:
        summary["eligible"] = bool(summary["eligible"] and early_summary["early_3_10ms_eligible"])
    summary["enforce_early_window_qc"] = enforce_early
    return trials, summary


def rank_units(site_summaries, unit_count=3, per_unit=2):
    groups = {}
    for row in site_summaries:
        groups.setdefault(row["unit_id"], []).append(row)
    candidates = []
    for unit_id, rows in groups.items():
        valid = sorted([r for r in rows if r["eligible"]],
                       key=lambda r: (-r["success_fraction"], -r["response_10_50ms_mean"], r["electrode"]))
        if len(valid) >= per_unit:
            candidates.append(dict(source_unit=unit_id, valid_electrode_count=len(valid),
                                   electrodes=[r["electrode"] for r in valid[:per_unit]],
                                   site_metrics=valid[:per_unit]))
    candidates.sort(key=lambda u: (-u["valid_electrode_count"],
                                  -sum(r["success_fraction"] for r in u["site_metrics"]), u["source_unit"]))
    if len(candidates) < unit_count:
        raise ValueError(f"仅有{len(candidates)}个合格unit，需要至少{unit_count}个且每个至少{per_unit}个可用单电极；停止正式刺激")
    for i, unit in enumerate(candidates[:unit_count], 1):
        unit["formal_unit"] = i
    return candidates[:unit_count]
