"""Unit tests for the read-only spontaneous baseline QC tool."""
from pathlib import Path
import json
import tempfile
import unittest

import h5py
import numpy as np

from main import ROOT
from tools.check_baseline_qc import resolve_baseline_h5, run_baseline_qc


def _write_synthetic_baseline_h5(
    path: Path,
    *,
    duration_sec: float = 180.0,
    n_electrodes: int = 512,
    fs: float = 20000.0,
    tonic_hz_per_elec: float = 0.5,
    burst_rate_per_min: float = 10.0,
    burst_dur_ms: float = 120.0,
    spikes_per_burst: int = 1200,
    seed: int = 42,
):
    rng = np.random.default_rng(seed)
    n_frames = int(round(duration_sec * fs))

    # Tonic background spikes
    n_tonic = int(round(tonic_hz_per_elec * n_electrodes * duration_sec))
    t_tonic = rng.uniform(0.0, duration_sec, size=n_tonic)
    ch_tonic = rng.integers(0, n_electrodes, size=n_tonic, dtype=np.int32)

    # Periodic compact population bursts
    n_bursts = int(round(burst_rate_per_min * (duration_sec / 60.0)))
    t_parts = [t_tonic]
    ch_parts = [ch_tonic]
    if n_bursts > 0:
        margin = 1.0
        centers = np.linspace(margin, duration_sec - margin, n_bursts)
        dur_s = burst_dur_ms / 1000.0
        for c in centers:
            tb = np.clip(c + rng.uniform(-dur_s / 2.0, dur_s / 2.0, size=spikes_per_burst), 0.0, duration_sec - 1e-4)
            cb = rng.integers(0, n_electrodes, size=spikes_per_burst, dtype=np.int32)
            t_parts.append(tb)
            ch_parts.append(cb)

    all_t = np.concatenate(t_parts)
    all_ch = np.concatenate(ch_parts)
    order = np.argsort(all_t, kind="stable")
    all_t = all_t[order]
    all_ch = all_ch[order]
    frames = np.clip(np.round(all_t * fs).astype(np.int64), 0, n_frames - 1)

    map_dtype = np.dtype([("channel", np.int32), ("electrode", np.int32), ("x", np.float32), ("y", np.float32)])
    mapping = np.zeros(n_electrodes, dtype=map_dtype)
    mapping["channel"] = np.arange(n_electrodes, dtype=np.int32)
    mapping["electrode"] = np.arange(n_electrodes, dtype=np.int32)
    mapping["x"] = (np.arange(n_electrodes) % 32).astype(np.float32) * 17.5
    mapping["y"] = (np.arange(n_electrodes) // 32).astype(np.float32) * 17.5

    spike_dtype = np.dtype([("frameno", np.int64), ("channel", np.int32), ("amplitude", np.float32)])
    spikes = np.zeros(all_t.size, dtype=spike_dtype)
    spikes["frameno"] = frames
    spikes["channel"] = all_ch
    spikes["amplitude"] = -50.0

    path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(path, "w") as f:
        seg = f.create_group("data_store/data0000")
        seg.create_dataset("settings/sampling", data=np.array([fs], dtype=np.float64))
        seg.create_dataset("settings/mapping", data=mapping)
        seg.create_dataset("groups/exp/frame_nos", data=np.array([0, n_frames - 1], dtype=np.int64))
        seg.create_dataset("spikes", data=spikes)


class BaselineQcChecks(unittest.TestCase):
    def setUp(self):
        (ROOT / "data").mkdir(exist_ok=True)
        temp = tempfile.TemporaryDirectory(dir=ROOT / "data")
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)

    def test_quiet_moderate_burst_passes_and_writes_outputs(self):
        h5_path = self.root / "quiet.raw.h5"
        out_dir = self.root / "qc_out"
        _write_synthetic_baseline_h5(
            h5_path,
            duration_sec=180.0,
            n_electrodes=512,
            tonic_hz_per_elec=0.5,
            burst_rate_per_min=10.0,
            burst_dur_ms=100.0,
            spikes_per_burst=1000,
            seed=1,
        )
        report = run_baseline_qc(h5_path, out_dir=out_dir)
        self.assertEqual(report["overall_status"], "PASS")
        m = report["metrics"]
        self.assertGreaterEqual(m["burst_count"], 25)
        self.assertLessEqual(m["burst_count"], 35)
        self.assertAlmostEqual(m["nonburst_mean_elec_hz"], 0.5, delta=0.15)
        self.assertTrue((out_dir / "baseline_qc.json").is_file())
        self.assertTrue((out_dir / "baseline_qc.png").is_file())
        saved = json.loads((out_dir / "baseline_qc.json").read_text(encoding="utf-8"))
        self.assertEqual(saved["overall_status"], "PASS")

    def test_high_tonic_high_burst_fails(self):
        h5_path = self.root / "noisy.raw.h5"
        _write_synthetic_baseline_h5(
            h5_path,
            duration_sec=180.0,
            n_electrodes=512,
            tonic_hz_per_elec=2.8,
            burst_rate_per_min=45.0,
            burst_dur_ms=120.0,
            spikes_per_burst=1500,
            seed=2,
        )
        report = run_baseline_qc(h5_path, no_save=True)
        self.assertEqual(report["overall_status"], "FAIL")
        self.assertEqual(report["checks"]["nonburst_mean_elec_hz"]["status"], "FAIL")
        self.assertEqual(report["checks"]["burst_rate_per_min"]["status"], "FAIL")

    def test_compact_frequent_bursts_on_quiet_background_warns_not_fails(self):
        h5_path = self.root / "compact.raw.h5"
        _write_synthetic_baseline_h5(
            h5_path,
            duration_sec=180.0,
            n_electrodes=512,
            tonic_hz_per_elec=0.35,
            burst_rate_per_min=42.0,
            burst_dur_ms=80.0,
            spikes_per_burst=800,
            seed=3,
        )
        report = run_baseline_qc(h5_path, no_save=True)
        self.assertEqual(report["checks"]["nonburst_mean_elec_hz"]["status"], "PASS")
        self.assertEqual(report["checks"]["burst_rate_per_min"]["status"], "WARN")
        self.assertEqual(report["overall_status"], "WARN")

    def test_run_directory_discovery_and_no_save(self):
        run_dir = self.root / "sample_run"
        h5_path = run_dir / "raw_data" / "spatiotemporal" / "01_pre_spont" / "pre.raw.h5"
        _write_synthetic_baseline_h5(
            h5_path,
            duration_sec=120.0,
            n_electrodes=512,
            tonic_hz_per_elec=0.5,
            burst_rate_per_min=8.0,
            seed=4,
        )
        resolved, is_run_dir = resolve_baseline_h5(run_dir)
        self.assertTrue(is_run_dir)
        self.assertEqual(resolved, h5_path.resolve())
        report = run_baseline_qc(run_dir, no_save=True)
        self.assertEqual(report["overall_status"], "PASS")
        self.assertFalse((run_dir / "qc").exists())


if __name__ == "__main__":
    unittest.main()
