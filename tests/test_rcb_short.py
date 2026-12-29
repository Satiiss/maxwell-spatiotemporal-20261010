"""Fourth-batch 4-site RCB short-interval schedule, validation, mock H5, and QC tests."""
from collections import Counter
import copy
import csv
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import yaml

from main import ROOT, execute, load_configuration, make_plan, validate
from python.mock_backend import synthetic_mapping
from python.rcb_short import (
    build_rcb_schedule,
    configure_rcb_short,
    load_rcb_selection,
    validate_rcb_selection,
)
from python.schedule import Condition, waveform_commands
from python.utils.persistence import atomic_json, sha256, write_csv
from tools.check_rcb_pilot_waveforms import check_pilot


class RcbShortChecks(unittest.TestCase):
    def setUp(self):
        (ROOT / "data").mkdir(exist_ok=True)
        temp = tempfile.TemporaryDirectory(dir=ROOT / "data")
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.system, self.stim = load_configuration(ROOT / "config")
        self.system["culture"].update(id="rcb_fixture", div=18)
        self.system["data"]["root"] = str(self.root / "outputs")
        mapping, centers = synthetic_mapping()
        self.u_sites = [
            [centers[0], centers[0] + 1, centers[0] + 220],
            [centers[1], centers[1] + 1],
            [centers[2], centers[2] + 1],
        ]
        cfg = self.root / "recording.cfg"
        cfg.write_text("".join(f"{r['channel']}({r['electrode']}){r['x']}/{r['y']};" for r in mapping))
        self.system["electrode_map"]["cfg_path"] = str(cfg)
        self.cfg = cfg

        # Minimal synthetic Probe run covering 3 candidate units.
        probe = self.root / "probe_run"
        (probe / "config_snapshot").mkdir(parents=True)
        for kind, val in (("system", self.system), ("stimulation", self.stim)):
            (probe / f"config_snapshot/{kind}.yaml").write_text(yaml.safe_dump(val), encoding="utf-8")
        atomic_json(probe / "source_inputs.json", dict(cfg_sha256=sha256(cfg)))
        atomic_json(
            probe / "experiment_result.json",
            dict(status="probe_review_required", formal_started=False, synthetic=True, probe_trial_count=70),
        )
        write_csv(
            probe / "pre_experiment/candidate_sites.csv",
            [dict(unit_id=f"candidate_{i+1:02d}", electrodes=";".join(map(str, sites))) for i, sites in enumerate(self.u_sites)],
        )
        write_csv(
            probe / "pre_experiment/probe_summary.csv",
            [
                dict(
                    unit_id=f"candidate_{i+1:02d}",
                    electrode=e,
                    status="complete",
                    success_trials=7,
                    all_trials=10,
                    success_fraction=0.7,
                    eligible=False,
                    response_10_50ms_mean=18.0,
                )
                for i, sites in enumerate(self.u_sites)
                for e in sites
            ],
        )
        self.probe = probe
        self.selection_3u = dict(
            culture_id="rcb_fixture",
            recording_mode="raw",
            minimum_success_trials=6,
            units=[
                dict(source_run="probe_run", source_unit="candidate_01", electrodes=self.u_sites[0][:2], exceptions={}),
                dict(source_run="probe_run", source_unit="candidate_02", electrodes=self.u_sites[1][:1], exceptions={}),
                dict(source_run="probe_run", source_unit="candidate_03", electrodes=self.u_sites[2][:1], exceptions={}),
            ],
        )
        self.sel_file = self.root / "selection_rcb.json"
        atomic_json(self.sel_file, self.selection_3u)
        self.stim_rcb = configure_rcb_short(self.stim)

    def test_rejects_overlapping_intervals_and_sham_has_zero_dac(self):
        for bad_dt in ([0.25, 1, 2], [0.5, 5], [0, 1]):
            with self.assertRaises(ValueError):
                configure_rcb_short(self.stim, dt_ms=bad_dt)
        validate(self.system, self.stim_rcb)
        cmds = waveform_commands(Condition("sham", "sham", (), ("sham",), 0.0, "sham"), self.stim_rcb["protocol"], 2.98, 42)
        self.assertEqual(cmds, [("event", (42, 1)), ("delay", (2,))])
        self.assertFalse(any(op == "dac" for op, _ in cmds))

    def test_selection_layouts_and_duplicate_rejection(self):
        units, ref = load_rcb_selection(self.sel_file, self.system, self.stim_rcb)
        self.assertEqual(ref["pair_layout"], "3unit_2_1_1")
        self.assertEqual(len({e for u in units for e in u["electrodes"]}), 4)
        self.assertEqual([p["relation"] for p in ref["selected_pairs"]], ["local", "cross"])

        # Fallback [3, 1].
        sel_31 = dict(
            culture_id="rcb_fixture",
            recording_mode="raw",
            units=[
                dict(source_run="probe_run", source_unit="candidate_01", electrodes=self.u_sites[0][:3], exceptions={}),
                dict(source_run="probe_run", source_unit="candidate_02", electrodes=self.u_sites[1][:1], exceptions={}),
            ],
        )
        _, ref_31 = validate_rcb_selection(sel_31, self.system, self.stim_rcb, self.root)
        self.assertEqual(ref_31["pair_layout"], "2unit_3_1")

        # Fallback [2, 2] requires explicit pair_mode.
        sel_22 = dict(
            culture_id="rcb_fixture",
            recording_mode="raw",
            units=[
                dict(source_run="probe_run", source_unit="candidate_01", electrodes=self.u_sites[0][:2], exceptions={}),
                dict(source_run="probe_run", source_unit="candidate_02", electrodes=self.u_sites[1][:2], exceptions={}),
            ],
        )
        with self.assertRaisesRegex(ValueError, "pair_mode"):
            validate_rcb_selection(sel_22, self.system, self.stim_rcb, self.root)
        for pm, expected_rels in (("two_local", ["local", "local"]), ("two_cross", ["cross", "cross"])):
            s = copy.deepcopy(sel_22)
            s["pair_mode"] = pm
            _, r = validate_rcb_selection(s, self.system, self.stim_rcb, self.root)
            self.assertEqual([p["relation"] for p in r["selected_pairs"]], expected_rels)

        # Reject reused/shared electrode.
        dup = copy.deepcopy(self.selection_3u)
        dup["units"][1]["electrodes"] = [self.u_sites[0][0]]
        with self.assertRaises(ValueError):
            validate_rcb_selection(dup, self.system, self.stim_rcb, self.root)

        # Pilot mode requires raw recording.
        pilot_stim = configure_rcb_short(self.stim, pilot_blocks=3)
        non_raw = copy.deepcopy(self.selection_3u)
        non_raw["recording_mode"] = "spikes_events"
        with self.assertRaisesRegex(ValueError, "raw"):
            validate_rcb_selection(non_raw, self.system, pilot_stim, self.root)

    def test_schedule_has_31_unique_conditions_per_block_and_is_seeded(self):
        units, ref = load_rcb_selection(self.sel_file, self.system, self.stim_rcb)
        steps_a = build_rcb_schedule(units, ref, self.stim_rcb["formal"])
        steps_b = build_rcb_schedule(units, ref, self.stim_rcb["formal"])
        self.assertEqual(len(steps_a), 60 * 31)
        self.assertEqual([s["condition"].name for s in steps_a], [s["condition"].name for s in steps_b])
        orders = set()
        for b in range(1, 61):
            blk = [s["condition"].name for s in steps_a if s["block_index"] == b]
            self.assertEqual(len(blk), 31)
            self.assertEqual(len(set(blk)), 31)
            orders.add(tuple(blk))
        self.assertGreater(len(orders), 55)
        plan = make_plan(self.system, self.stim_rcb, formal_units=(units, ref))
        self.assertEqual(plan["formal_trial_count"], 1860)
        self.assertEqual(plan["conditions_per_block"], 31)
        self.assertAlmostEqual(plan["formal_nominal_duration_sec"] / 60.0, 38.7, delta=2.0)

    def test_dry_run_routing_check_and_pilot_with_waveform_qc(self):
        # Dry-run never touches hardware.
        self.system["data"]["root"] = str(self.root / "outputs_dry")
        with patch("python.maxwell_setup.MaxLabBackend") as device:
            dry = execute(self.system, self.stim_rcb, formal_selection=self.sel_file, dry_run=True)
        device.assert_not_called()
        dry_plan = json.loads((dry / "experiment_plan.json").read_text(encoding="utf-8"))
        self.assertEqual(dry_plan["formal_trial_count"], 1860)
        self.assertEqual(dry_plan["recording_mode"], "raw")
        self.assertFalse((dry / "raw_data").exists())

        # Routing check validates 4 unique stim units without recording.
        self.system["data"]["root"] = str(self.root / "outputs_rc")
        with patch("python.experiment_runner.unit_map"), \
             patch("python.mock_backend.MockBackend.start_segment", side_effect=AssertionError("No recording")):
            rc = execute(self.system, self.stim_rcb, formal_selection=self.sel_file, formal_routing_check=True)
        rc_res = json.loads((rc / "experiment_result.json").read_text(encoding="utf-8"))
        self.assertEqual(rc_res["status"], "formal_routing_check_complete")
        self.assertEqual(len(rc_res["stimulation_pool"]), 4)
        self.assertFalse(rc_res["stimulation_sent"])

        # Pilot 1 block with synthetic raw voltage + fast waveform QC end-to-end.
        self.system["data"]["root"] = str(self.root / "outputs_pilot")
        pilot_stim = configure_rcb_short(self.stim, pilot_blocks=1)
        pilot_stim["formal"]["trial_interval_sec"] = 0.25  # Keep synthetic raw array compact in unit test.
        pilot_stim["formal"]["recording_tail_sec"] = 0.1
        self.system["mock"]["write_mock_raw"] = True
        with patch("python.experiment_runner.unit_map"):
            run = execute(self.system, pilot_stim, formal_selection=self.sel_file)
        res = json.loads((run / "experiment_result.json").read_text(encoding="utf-8"))
        self.assertEqual(res["formal_trial_count"], 31)
        self.assertTrue(res["pilot_mode"])
        self.assertEqual(res["recording_mode"], "raw")
        self.assertEqual(len(list((run / "raw_data").rglob("*.raw.h5"))), 1)  # Pre/post spont skipped in pilot.

        stim_dir = run / "raw_data" / "spatiotemporal" / "02_stim"
        with (stim_dir / "trial_manifest.csv").open(encoding="utf-8-sig") as f:
            rows = list(csv.DictReader(f))
        self.assertEqual(Counter(r["kind"] for r in rows), {"single": 4, "synchronous": 2, "temporal": 24, "sham": 1})
        self.assertTrue(all(r["timing_source"] == "h5_events" for r in rows))

        qc = check_pilot(run)
        self.assertEqual(qc["overall_status"], "PASS")
        self.assertEqual(qc["timing_error_count"], 0)
        self.assertTrue(qc["has_raw"])
        self.assertEqual(qc["sham_trial_count"], 1)
        self.assertEqual(qc["waveform_metrics"]["sham"]["saturation_frac_0_8ms"], 0.0)
        self.assertTrue((run / "qc" / "pilot_waveform_qc.png").is_file())

    def _run_formal_with_dropped_events(self, blocks, drop_predicate):
        from python.mock_backend import MockBackend

        stim = configure_rcb_short(
            self.stim,
            blocks=blocks,
            pre_spontaneous_sec=0.2,
            post_spontaneous_sec=0.2,
        )
        stim["formal"]["trial_interval_sec"] = 0.2
        stim["formal"]["recording_tail_sec"] = 0.1
        self.system["mock"]["write_mock_raw"] = False
        orig_stimulate = MockBackend.stimulate
        dropped = []

        def patched_stimulate(backend, sequence):
            before = len(backend.events)
            result = orig_stimulate(backend, sequence)
            condition = sequence[0]
            if drop_predicate(condition, dropped):
                del backend.events[before:]
                dropped.append(condition.name)
            return result

        with patch("python.experiment_runner.unit_map"), \
             patch.object(MockBackend, "stimulate", patched_stimulate):
            return execute(self.system, stim, formal_selection=self.sel_file)

    def test_formal_rcb_tolerates_rare_missing_sham_and_runs_post_spont(self):
        self.system["data"]["root"] = str(self.root / "outputs_miss_sham")
        run = self._run_formal_with_dropped_events(
            blocks=2,
            drop_predicate=lambda cond, dropped: cond.kind == "sham" and len(dropped) == 0,
        )
        res = json.loads((run / "experiment_result.json").read_text(encoding="utf-8"))
        self.assertEqual(res["status"], "complete")
        self.assertEqual(len(res["missing_sham_trial_ids"]), 1)
        self.assertEqual(len(list((run / "raw_data").rglob("*.raw.h5"))), 3)
        stim_dir = run / "raw_data" / "spatiotemporal" / "02_stim"
        self.assertTrue((run / "raw_data" / "spatiotemporal" / "03_post_spont").is_dir())
        meta = json.loads((stim_dir / "segment_time_meta.json").read_text(encoding="utf-8"))
        self.assertTrue(meta["verified"])
        self.assertEqual(meta["errors"], [])
        self.assertEqual(len(meta["warnings"]), 1)
        self.assertEqual(meta["missing_sham_trial_ids"], res["missing_sham_trial_ids"])
        with (stim_dir / "trial_manifest.csv").open(encoding="utf-8-sig") as f:
            rows = list(csv.DictReader(f))
        unverified = [r for r in rows if r["timing_source"] != "h5_events"]
        self.assertEqual(len(unverified), 1)
        self.assertEqual(unverified[0]["kind"], "sham")
        self.assertEqual(unverified[0]["timing_source"], "host_estimate_unverified")

    def test_formal_rcb_still_fails_on_missing_real_stim_event(self):
        self.system["data"]["root"] = str(self.root / "outputs_miss_real")
        with self.assertRaisesRegex(ValueError, "刺激事件校验失败"):
            self._run_formal_with_dropped_events(
                blocks=2,
                drop_predicate=lambda cond, dropped: cond.kind == "single" and len(dropped) == 0,
            )
        runs = list((self.root / "outputs_miss_real").glob("*_data"))
        self.assertEqual(len(runs), 1)
        self.assertFalse((runs[0] / "raw_data" / "spatiotemporal" / "03_post_spont").exists())

    def test_formal_rcb_fails_when_all_sham_events_missing(self):
        self.system["data"]["root"] = str(self.root / "outputs_miss_all_sham")
        with self.assertRaisesRegex(ValueError, "sham缺失事件过多"):
            self._run_formal_with_dropped_events(
                blocks=3,
                drop_predicate=lambda cond, dropped: cond.kind == "sham",
            )


if __name__ == "__main__":
    unittest.main()
