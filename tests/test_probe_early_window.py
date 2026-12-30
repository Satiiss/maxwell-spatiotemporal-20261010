"""Unit tests for Probe early-window (3-10 ms) QC and RCB 4-site recommendation."""
from __future__ import annotations

from contextlib import redirect_stdout
import csv
import io
import json
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import h5py
import numpy as np

from analysis.utils.probe import compute_early_window_metrics, evaluate_probe
from main import ROOT, load_configuration
from python.figures import summary_table
from python.utils.persistence import atomic_json, sha256, write_csv
from run_probe import configure_probe
from tools.review_probe_early_window import review_probe_early_window


def _paired_cfg(**overrides):
    cfg = dict(
        threshold_rule="paired_pre_stim_ratio",
        paired_baseline_window_ms=[-50.0, -10.0],
        response_window_ms=[10.0, 50.0],
        response_to_baseline_ratio=1.5,
        artifact_min_spikes=300,
        enforce_artifact_qc=False,
        success_fraction_threshold=0.6,
        min_success_trials=6,
        trials_per_electrode=10,
    )
    cfg.update(overrides)
    return cfg


def _make_site_session(
    *,
    n_trials: int = 10,
    n_channels: int = 80,
    base_per_trial: int = 0,
    early_per_trial: list[int] | int = 70,
    late_per_trial: int = 10,
    consistent_spatial: bool = True,
    seed: int = 7,
    ch_offset: int = 0,
):
    rng = np.random.default_rng(seed)
    onsets = 0.2 + np.arange(n_trials, dtype=float) * 0.5
    if isinstance(early_per_trial, int):
        early_counts = [early_per_trial] * n_trials
    else:
        early_counts = list(early_per_trial)
    mapping = [
        dict(channel=i, electrode=1000 + i, x=float((i % 10) * 17.5), y=float((i // 10) * 17.5))
        for i in range(n_channels)
    ]
    times_list = []
    ch_list = []
    for i, t0 in enumerate(onsets):
        if base_per_trial > 0:
            times_list.append(t0 + np.linspace(-0.045, -0.015, base_per_trial))
            ch_list.append(rng.integers(0, n_channels, size=base_per_trial))
        ec = early_counts[i]
        if ec > 0:
            times_list.append(t0 + np.linspace(0.0035, 0.0095, ec))
            if consistent_spatial:
                # Deterministic concentrated spatial pattern around ch_offset..ch_offset+9
                active = np.array([(ch_offset + k) % n_channels for k in range(10)], dtype=np.int32)
                ch_list.append(active[np.arange(ec) % len(active)])
            else:
                # Mutually orthogonal trial blocks across distinct channels
                active = np.array([((i * 8) + k) % n_channels for k in range(8)], dtype=np.int32)
                ch_list.append(active[np.arange(ec) % len(active)])
        if late_per_trial > 0:
            times_list.append(t0 + np.linspace(0.015, 0.045, late_per_trial))
            ch_list.append(rng.integers(0, n_channels, size=late_per_trial))
    times = np.concatenate(times_list) if times_list else np.array([], dtype=float)
    channels = np.concatenate(ch_list) if ch_list else np.array([], dtype=np.int32)
    order = np.argsort(times, kind="stable")
    return (
        SimpleNamespace(
            times=times[order],
            channels=channels[order],
            mapping=mapping,
            duration_sec=float(onsets[-1] + 0.5),
        ),
        onsets,
    )


def _write_probe_h5(path: Path, session, onsets: np.ndarray, *, fs: float = 20000.0):
    path.parent.mkdir(parents=True, exist_ok=True)
    origin = 100000
    n_frames = int(round(session.duration_sec * fs))
    map_dtype = np.dtype([("channel", "i4"), ("electrode", "i4"), ("x", "f8"), ("y", "f8")])
    mapping = np.array(
        [(r["channel"], r["electrode"], r["x"], r["y"]) for r in session.mapping],
        dtype=map_dtype,
    )
    spike_dtype = np.dtype([("frameno", "i8"), ("channel", "i4")])
    spikes = np.array(
        [(origin + int(round(t * fs)), int(c)) for t, c in zip(session.times, session.channels)],
        dtype=spike_dtype,
    )
    events = np.array(
        [(i + 1, origin + int(round(t * fs)), b"probe") for i, t in enumerate(onsets)],
        dtype=[("eventid", "i4"), ("frameno", "i8"), ("eventmessage", "S20")],
    )
    with h5py.File(path, "w") as f:
        seg = f.create_group("data_store/data0000")
        seg.create_dataset("well_id", data=0)
        seg.create_dataset("settings/sampling", data=[fs])
        seg.create_dataset("settings/mapping", data=mapping)
        seg.create_dataset("groups/group0/frame_nos", data=[origin, origin + n_frames - 1])
        seg.create_dataset("spikes", data=spikes)
        seg.create_dataset("events", data=events)


class ProbeEarlyWindowTests(unittest.TestCase):
    def setUp(self):
        (ROOT / "data").mkdir(exist_ok=True)
        tmp = tempfile.TemporaryDirectory(dir=ROOT / "data")
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def test_backward_compat_without_channels_and_json_safe(self):
        onsets = np.arange(10, dtype=float) + 1.0
        session = SimpleNamespace(times=np.array([], dtype=float), duration_sec=20.0)
        trials, summary = evaluate_probe(session, onsets, None, _paired_cfg())
        self.assertEqual(len(trials), 10)
        self.assertIsNone(summary["early_3_10ms_loo_cos_median"])
        self.assertIsNone(summary["early_3_10ms_ratio_last_first"])
        self.assertEqual(summary["early_3_10ms_grade"], "WEAK")
        self.assertFalse(summary["early_3_10ms_eligible"])
        self.assertFalse(summary["enforce_early_window_qc"])
        # Legacy synthetic session where t0 < 50 ms with non-paired baseline
        legacy_cfg = dict(
            threshold_rule="mean_plus_3sd",
            response_window_ms=[10.0, 50.0],
            artifact_min_spikes=300,
            enforce_artifact_qc=False,
            success_fraction_threshold=0.6,
            trials_per_electrode=1,
        )
        legacy_sess = SimpleNamespace(times=np.array([0.025, 0.030]), duration_sec=1.0)
        ltrials, lsummary = evaluate_probe(
            legacy_sess,
            [0.02],
            dict(window_ms=40.0, mean=0.0, sd=0.0, variance=0.0),
            legacy_cfg,
        )
        self.assertEqual(len(ltrials), 1)
        self.assertFalse(lsummary["early_3_10ms_has_pre_window"])
        out_json = self.root / "safe.json"
        atomic_json(out_json, {"summary": summary, "trials": trials, "legacy": lsummary})
        parsed = json.loads(out_json.read_text(encoding="utf-8"))
        self.assertEqual(parsed["summary"]["early_3_10ms_grade"], "WEAK")

    def test_empty_trials_and_zero_baseline_json_safe(self):
        sess = SimpleNamespace(times=np.array([]), channels=np.array([], dtype=np.int32), duration_sec=1.0)
        trials, summary = compute_early_window_metrics(sess, [])
        self.assertEqual(trials, [])
        self.assertEqual(summary["early_3_10ms_grade"], "WEAK")
        self.assertIn("no_trials", summary["early_3_10ms_reasons"])
        atomic_json(self.root / "empty.json", summary)

    def test_grading_strong_usable_weak_and_reasons(self):
        # STRONG
        s_strong, o_strong = _make_site_session(early_per_trial=70, base_per_trial=0, consistent_spatial=True)
        _, sum_s = compute_early_window_metrics(s_strong, o_strong)
        self.assertEqual(sum_s["early_3_10ms_grade"], "STRONG")
        self.assertTrue(sum_s["early_3_10ms_eligible"])
        self.assertEqual(sum_s["early_3_10ms_reasons"], [])
        self.assertGreaterEqual(sum_s["early_3_10ms_loo_cos_median"], 0.9)

        # USABLE (count between 35 and 60)
        s_usable, o_usable = _make_site_session(early_per_trial=45, base_per_trial=0, consistent_spatial=True)
        _, sum_u = compute_early_window_metrics(s_usable, o_usable)
        self.assertEqual(sum_u["early_3_10ms_grade"], "USABLE")
        self.assertTrue(sum_u["early_3_10ms_eligible"])
        self.assertIn("net_median<60", sum_u["early_3_10ms_reasons"])

        # WEAK: low count
        s_low, o_low = _make_site_session(early_per_trial=10, base_per_trial=0, consistent_spatial=True)
        _, sum_low = compute_early_window_metrics(s_low, o_low)
        self.assertEqual(sum_low["early_3_10ms_grade"], "WEAK")
        self.assertIn("net_median<35", sum_low["early_3_10ms_reasons"])

        # WEAK: low pass trials (high median 40 on 5 trials, 0 on 5 trials -> pass 5/10 < 6/10)
        s_pass, o_pass = _make_site_session(
            early_per_trial=[0, 0, 0, 0, 0, 40, 40, 40, 40, 40], base_per_trial=0, consistent_spatial=True
        )
        _, sum_pass = compute_early_window_metrics(s_pass, o_pass)
        self.assertEqual(sum_pass["early_3_10ms_grade"], "WEAK")
        self.assertIn("pass<6/10", sum_pass["early_3_10ms_reasons"])

        # WEAK: bad first/last ratio
        s_rat, o_rat = _make_site_session(
            early_per_trial=[20, 20, 20, 20, 20, 80, 80, 80, 80, 80], base_per_trial=0, consistent_spatial=True
        )
        _, sum_rat = compute_early_window_metrics(s_rat, o_rat)
        self.assertEqual(sum_rat["early_3_10ms_grade"], "WEAK")
        self.assertIn("ratio_lf_out_of_range", sum_rat["early_3_10ms_reasons"])

        # WEAK: low LOO cosine
        s_cos, o_cos = _make_site_session(early_per_trial=70, base_per_trial=0, consistent_spatial=False)
        _, sum_cos = compute_early_window_metrics(s_cos, o_cos)
        self.assertEqual(sum_cos["early_3_10ms_grade"], "WEAK")
        self.assertIn("loo_cos<0.60", sum_cos["early_3_10ms_reasons"])

    def test_enforce_early_window_qc_flag(self):
        # Passes 10-50 ms (10/10) but WEAK on 3-10 ms (0 spikes in 3-10 ms)
        sess, onsets = _make_site_session(early_per_trial=0, late_per_trial=12, base_per_trial=0)
        _, adv = evaluate_probe(sess, onsets, None, _paired_cfg(enforce_early_window_qc=False))
        self.assertEqual(adv["early_3_10ms_grade"], "WEAK")
        self.assertTrue(adv["eligible"])
        self.assertFalse(adv["enforce_early_window_qc"])

        _, strict = evaluate_probe(sess, onsets, None, _paired_cfg(enforce_early_window_qc=True))
        self.assertEqual(strict["early_3_10ms_grade"], "WEAK")
        self.assertFalse(strict["eligible"])
        self.assertTrue(strict["enforce_early_window_qc"])

    def test_run_probe_configure_preserves_default_and_accepts_override(self):
        system, stim = load_configuration(ROOT / "config")
        _, stim_default = configure_probe(system, stim, [100])
        self.assertFalse(stim_default["probe"]["enforce_early_window_qc"])
        _, stim_strict = configure_probe(system, stim, [100], enforce_early_window_qc=True)
        self.assertTrue(stim_strict["probe"]["enforce_early_window_qc"])

    def test_summary_table_handles_new_and_legacy_rows(self):
        rows = [
            dict(
                unit_id="candidate_01",
                electrode=100,
                success_trials=9,
                all_trials=10,
                artifact_0_3ms_mean=350.0,
                response_10_50ms_mean=80.0,
                early_3_10ms_net_median=68.5,
                early_3_10ms_grade="STRONG",
                eligible=True,
                status="complete",
            ),
            dict(
                unit_id="candidate_02",
                electrode=200,
                success_trials=0,
                all_trials=0,
                artifact_0_3ms_mean=None,
                response_10_50ms_mean=None,
                eligible=False,
                status="unroutable",
            ),
        ]
        stem = self.root / "probe_summary"
        summary_table(rows, stem)
        self.assertTrue(stem.with_suffix(".png").is_file())
        self.assertTrue(stem.with_suffix(".pdf").is_file())
        self.assertTrue(stem.with_suffix(".svg").is_file())

    def test_review_tool_end_to_end_linux_path_recommendation_and_immutability(self):
        run = self.root / "probe_run"
        specs = [
            ("candidate_01", 1001, 72, True, 0),
            ("candidate_01", 1002, 65, True, 2),
            ("candidate_02", 2001, 68, True, 20),
            ("candidate_03", 3001, 48, True, 40),
            ("candidate_04", 4001, 8, True, 60),
        ]
        summary_rows = []
        for uid, elec, early_cnt, consistent, ch_off in specs:
            site_dir = run / "pre_experiment" / "02_probe" / uid / f"ele_{elec}_attempt_01"
            h5_path = site_dir / f"{uid}_ele{elec}.raw.h5"
            sess, onsets = _make_site_session(
                early_per_trial=early_cnt,
                base_per_trial=0,
                late_per_trial=12,
                consistent_spatial=consistent,
                ch_offset=ch_off,
                seed=elec,
            )
            _write_probe_h5(h5_path, sess, onsets)
            write_csv(
                site_dir / "trial_manifest.csv",
                [dict(trial=i + 1, onsets_sec=json.dumps([float(t)])) for i, t in enumerate(onsets)],
            )
            # Store Linux-style path from another machine to test cross-OS resolution
            linux_h5 = f"/lab/maxwell/runs/old/pre_experiment/02_probe/{uid}/ele_{elec}_attempt_01/{h5_path.name}"
            summary_rows.append(
                dict(
                    unit_id=uid,
                    electrode=elec,
                    attempt=1,
                    status="complete",
                    h5=linux_h5,
                    eligible=True,
                    success_trials=9,
                    all_trials=10,
                    response_10_50ms_mean=float(early_cnt + 12),
                )
            )
        write_csv(run / "pre_experiment" / "probe_summary.csv", summary_rows)
        before_hashes = {p: sha256(p) for p in run.rglob("*") if p.is_file()}

        # Test --no-save first (no files created inside run or out_dir)
        no_save_dir = self.root / "no_save_out"
        with redirect_stdout(io.StringIO()):
            res_ns = review_probe_early_window(run, out_dir=no_save_dir, no_save=True)
        self.assertFalse(no_save_dir.exists())
        self.assertEqual(res_ns["recommendation"]["layout"], "3unit_2_1_1")
        self.assertEqual(before_hashes, {p: sha256(p) for p in run.rglob("*") if p.is_file()})

        # Test saving into separate --out-dir leaves source Probe run byte-identical
        out_dir = self.root / "review_out"
        with redirect_stdout(io.StringIO()):
            res = review_probe_early_window(run, out_dir=out_dir)
        self.assertEqual(before_hashes, {p: sha256(p) for p in run.rglob("*") if p.is_file()})
        self.assertTrue((out_dir / "probe_early_window_review.csv").is_file())
        self.assertTrue((out_dir / "probe_early_window_recommendation.json").is_file())
        self.assertTrue((out_dir / "probe_early_window_review.png").is_file())

        rec = json.loads((out_dir / "probe_early_window_recommendation.json").read_text(encoding="utf-8"))
        self.assertEqual(rec["layout"], "3unit_2_1_1")
        self.assertEqual(len(rec["units"]), 3)
        self.assertEqual(len(rec["pairwise_spatial_cosine"]), 6)
        self.assertEqual(rec["summary_counts"]["STRONG"], 3)
        self.assertEqual(rec["summary_counts"]["USABLE"], 1)
        self.assertEqual(rec["summary_counts"]["WEAK"], 1)

        with (out_dir / "probe_early_window_review.csv").open(encoding="utf-8-sig", newline="") as f:
            csv_rows = list(csv.DictReader(f))
        self.assertEqual(len(csv_rows), 5)
        self.assertEqual(csv_rows[0]["early_3_10ms_grade"], "STRONG")

        # Insufficient case when min_grade=STRONG (only 3 STRONG sites)
        out_strict = self.root / "review_strict"
        with redirect_stdout(io.StringIO()):
            res_strict = review_probe_early_window(run, out_dir=out_strict, min_grade="STRONG", no_plot=True)
        self.assertEqual(res_strict["recommendation"]["layout"], "insufficient")
        self.assertTrue(res_strict["recommendation"]["warnings"])
        self.assertFalse((out_strict / "probe_early_window_review.png").exists())


if __name__ == "__main__":
    unittest.main()
