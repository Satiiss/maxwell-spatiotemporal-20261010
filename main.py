"""One entry point for GUI, dry-run, mock run and explicit hardware execution."""
from __future__ import annotations

import argparse
import importlib
import importlib.metadata
import logging
import math
import os
import platform
from pathlib import Path
import subprocess
import sys
from datetime import datetime

ROOT = Path(__file__).resolve().parent


def load_configuration(directory):
    import yaml
    directory = Path(directory)
    with (directory / "system.yaml").open(encoding="utf-8") as handle:
        system = yaml.safe_load(handle)
    with (directory / "stimulation.yaml").open(encoding="utf-8") as handle:
        stimulation = yaml.safe_load(handle)
    root = Path(system["data"]["root"])
    system["data"]["root"] = str(root if root.is_absolute() else ROOT / root)
    # User-entered relative paths are relative to the configuration directory.
    manual = system.get("manual_inputs") or {}
    paths = [(system["electrode_map"], "cfg_path"), (manual, "baseline_h5"),
             (manual, "baseline_bursts_csv"), (manual, "network_review_record"),
             (manual, "additional_probe_from"),
             (manual, "repeat_probe_from"),
             (system["maxwell"], "api_parent"), (system["maxwell"], "maxlab_root")]
    for mapping, key in paths:
        value = mapping.get(key)
        if value:
            p = Path(value).expanduser()
            mapping[key] = str(p if p.is_absolute() else directory.resolve() / p)
    return system, stimulation


def check_environment(hardware=False, api_parent=None):
    if api_parent:
        sys.path.insert(0, str(api_parent))
    modules = {"numpy": "numpy", "h5py": "h5py", "PyYAML": "yaml", "matplotlib": "matplotlib"}
    if hardware:
        modules["maxlab"] = "maxlab"
    missing = []
    for package, module in modules.items():
        try:
            imported = importlib.import_module(module)
            logging.info("依赖 %s: %s", package, getattr(imported, "__version__", "OK"))
        except ImportError as exc:
            missing.append(f"{package} ({exc})")
    if missing:
        raise RuntimeError("缺失依赖: " + "; ".join(missing) +
                           "; 请执行 pip install -r requirements.txt；maxlab请安装官方SDK并配置api_parent")
    logging.info("环境检查: OK")


def create_run(system):
    root = Path(system["data"]["root"])
    root.mkdir(parents=True, exist_ok=True)
    path = root / (datetime.now().strftime("%Y%m%d_%H%M%S") + "_data")
    # Do not silently reuse or suffix a timestamp directory.
    path.mkdir(exist_ok=False)
    return path


def validate(system, stimulation, hardware=False, probe_only=False):
    if probe_only:
        from analysis.utils.probe import minimum_probe_successes, validate_paired_config
        minimum_probe_successes(stimulation["probe"])
        if system["manual_inputs"].get("additional_probe"):
            from python.additional_probe import validate_additional_probe
            validate_additional_probe(system, stimulation, hardware=hardware)
        if system["manual_inputs"].get("repeat_probe"):
            from python.additional_probe import validate_repeat_probe
            validate_repeat_probe(system, stimulation, hardware=hardware)
        if stimulation['probe']['threshold_rule'] == 'paired_pre_stim_ratio':
            validate_paired_config(stimulation['probe'])
        if stimulation["probe"].get("order", "sequential") not in ("sequential", "unit_interleaved"):
            raise ValueError("probe.order只能为sequential或unit_interleaved")
        if stimulation["probe"].get("order") == "unit_interleaved" and not math.isclose(
                float(stimulation["probe"]["frequency_hz"]), 2.0):
            raise ValueError("已确认的交替Probe要求全局2Hz，即每0.5秒刺激下一位点")
        tail = float(stimulation["probe"].get("recording_tail_sec", 1.0))
        if not math.isfinite(tail) or tail < .5:
            raise ValueError("probe.recording_tail_sec必须至少0.5秒；停止录制前需要保留spike处理时间")
    from python.schedule import Condition, waveform_commands, next_onset_interval, pulse_duration_sec
    p = stimulation["protocol"]
    trials = (stimulation["probe"]["trials_per_electrode"] if probe_only
              else stimulation["formal"]["trials_per_condition"])
    if isinstance(trials, bool) or not isinstance(trials, int) or trials < 1:
        raise ValueError("trial数必须为正整数")
    if not probe_only and stimulation["formal"]["temporal_interval_mode"] not in ("after_second", "onset_to_onset"):
        raise ValueError("时序间隔模式必须显式设置")
    if not probe_only:
        schedule_mode=stimulation['formal'].get('schedule_mode','legacy')
        if schedule_mode == 'pair_batches':
            from python.pair_batches import validate_batch_config
            validate_batch_config(stimulation['formal'])
        elif schedule_mode == 'dt_sessions':
            from python.dt_sessions import validate_session_config
            validate_session_config(stimulation['formal'])
        elif schedule_mode == 'rcb_short':
            from python.rcb_short import validate_rcb_config
            validate_rcb_config(stimulation['formal'], stimulation['protocol'])
        elif schedule_mode != 'legacy' or stimulation['formal']['condition_order'] != 'cyclic':
            raise ValueError('未识别的正式调度；旧方案要求cyclic')
    if system["routing"]["mode"] != "pool_fast" or not system["routing"]["require_unique_stim_units"]:
        raise ValueError("交叉条件必须快切，且禁止共用stim unit")
    if float(system["routing"]["settle_wait_ms"]) < 0:
        raise ValueError("settle wait不能为负")
    if not isinstance(system["maxwell"]["raw_recording"], bool):
        raise ValueError("raw_recording必须为布尔值")
    if probe_only and not system["maxwell"]["raw_recording"]:
        raise ValueError("本次方案需要保留原始波形排查伪迹及第一脉冲污染，请启用raw_recording")
    if p["sequence_initial_delay_samples"] < 0:
        raise ValueError("初始序列延迟不能为负")
    waveform_commands(Condition("validation_probe", "probe", (1,), ("a",)), p, 2.98, 1)
    for dt in ([] if probe_only else stimulation["formal"]["dt_ms"]):
        if dt <= 0:
            raise ValueError("dt必须为正")
        c = Condition("validation", "temporal", (1, 2), ("a", "b"), float(dt))
        waveform_commands(c, p, 2.98, 1)
        next_onset_interval(c, stimulation["formal"], pulse_duration_sec(p))
    if hardware:
        if platform.system() != "Linux":
            raise RuntimeError("MaxLab真实执行路径面向Linux设备电脑；Windows可模拟、预览或配置")
        cfg = system["electrode_map"].get("cfg_path")
        if not cfg or not Path(cfg).is_file():
            raise ValueError("请填写实际electrode_map.cfg_path；当前允许留空生成代码")
        if not system["culture"].get("id") or system["culture"].get("div") is None:
            raise ValueError("真实实验前须填写culture.id与culture.div")
        if probe_only:
            from analysis.utils.io import parse_cfg
            from python.site_selection import build_local_units
            manual = system["manual_inputs"]
            build_local_units(parse_cfg(cfg), manual["candidate_centers"],
                manual["minimum_center_distance_pitches"] * manual["electrode_pitch_um"],
                ranks=manual.get("candidate_ranks"))
        if probe_only and stimulation["probe"]["threshold_rule"] not in ("mean_plus_3sd", "mean_plus_3variance", "paired_pre_stim_ratio"):
            raise ValueError("probe.threshold_rule尚未明确：选择三倍标准差、三倍方差或paired_pre_stim_ratio")
        for key in (("baseline_h5", "baseline_bursts_csv", "network_review_record") if probe_only else ()):
            value = system["manual_inputs"].get(key)
            if value and not Path(value).is_file():
                raise ValueError(f"{key}文件不存在")


def build_cpp(system):
    sdk = system["maxwell"].get("maxlab_root") or os.getenv("MAXLAB_ROOT")
    if not sdk:
        raise ValueError("编译C++读取器需要maxwell.maxlab_root或MAXLAB_ROOT")
    build_dir = ROOT / "cpp" / "build"
    subprocess.run(["cmake", "-S", str(ROOT / "cpp"), "-B", str(build_dir), f"-DMAXLAB_ROOT={sdk}"], check=True)
    subprocess.run(["cmake", "--build", str(build_dir)], check=True)
    executable = build_dir / ("spike_monitor.exe" if os.name == "nt" else "spike_monitor")
    if not executable.is_file():
        raise RuntimeError("C++构建后未找到读取器")
    system["maxwell"]["monitor_executable"] = str(executable)


def make_plan(system, stimulation, probe_only=False, formal_units=None):
    if probe_only:
        from analysis.utils.probe import minimum_probe_successes
        centers = system["manual_inputs"]["candidate_centers"]
        units = []
        cfg = system["electrode_map"].get("cfg_path")
        if cfg and Path(cfg).is_file() and centers:
            from analysis.utils.io import parse_cfg
            from python.site_selection import build_local_units
            manual = system["manual_inputs"]
            units = build_local_units(parse_cfg(cfg), centers,
                manual["minimum_center_distance_pitches"] * manual["electrode_pitch_um"],
                ranks=manual.get("candidate_ranks"))
        return dict(execution_scope="probe_only", stages=[], formal_trial_count=0,
                    culture=system["culture"], candidate_units=units,
                    min_success_trials=minimum_probe_successes(stimulation["probe"]),
                    additional_probe=bool(system["manual_inputs"].get("additional_probe")),
                    repeat_probe=bool(system["manual_inputs"].get("repeat_probe")),
                    candidate_ranks=system["manual_inputs"].get("candidate_ranks"),
                    probe_order=stimulation["probe"].get("order", "sequential"),
                    formal_nominal_duration_sec=0,
                    raw_uncompressed_bytes_at_1024_channels_20khz=0,
                    probe_trial_count=(len(centers) if centers else 6) * 4 * stimulation["probe"]["trials_per_electrode"],
                    pending_inputs=["cfg_path", "culture", "candidate_centers", "probe.threshold_rule"],
                    full_analysis_deferred=True)
    from python.schedule import formal_conditions, round_robin, Condition, next_onset_interval, pulse_duration_sec
    formal = stimulation["formal"]
    if formal.get("schedule_mode") == "rcb_short":
        from python.rcb_short import default_rcb_placeholder, build_rcb_schedule, rcb_plan
        units, ref = (formal_units if isinstance(formal_units, tuple) else default_rcb_placeholder(formal_units))
        schedule_details = rcb_plan(build_rcb_schedule(units, ref, formal), system, stimulation, ref)
        return dict(execution_scope="full", temporal_interval_mode=formal["temporal_interval_mode"],
                    trial_interval_sec=formal["trial_interval_sec"],
                    sequence_initial_delay_sec=stimulation["protocol"]["sequence_initial_delay_samples"] * 50e-6,
                    routing_settle_sec=float(system["routing"]["settle_wait_ms"]) / 1000,
                    switch_policy="complete_sequence_and_rest_before_switch",
                    recording_mode="raw" if system["maxwell"]["raw_recording"] else "spikes_events",
                    time_origin_source="raw_frame_numbers" if system["maxwell"]["raw_recording"] else "h5_boundary_events",
                    raw_uncompressed_bytes_at_1024_channels_20khz=(
                        schedule_details["formal_nominal_duration_sec"] * 1024 * 20000 * 2
                        if system["maxwell"]["raw_recording"] else 0),
                    full_raw_reference_bytes_at_1024_channels_20khz=(
                        schedule_details["formal_nominal_duration_sec"] * 1024 * 20000 * 2),
                    spikes_events_size_estimate_bytes=None,
                    pending_inputs=["cfg_path", "culture", "formal_selection"],
                    full_analysis_deferred=True, **schedule_details)
    units = formal_units or [dict(electrodes=[10 * i, 10 * i + 1]) for i in range(1, 4)]
    stages = formal_conditions(units, stimulation["formal"]["dt_ms"])
    rounds = formal["trials_per_condition"]
    pulse_duration = pulse_duration_sec(stimulation["protocol"])
    initial_delay = stimulation["protocol"]["sequence_initial_delay_samples"] * 50e-6
    settle = float(system["routing"]["settle_wait_ms"]) / 1000
    stage_rows = [dict(stage=stage, conditions=len(conditions), trials=len(conditions) * rounds,
                       nominal_duration_sec=sum(next_onset_interval(c, formal, pulse_duration) + initial_delay + settle
                                                for c in conditions) * rounds)
                  for stage, conditions in stages]
    duration = sum(r["nominal_duration_sec"] for r in stage_rows) + formal["pre_spontaneous_sec"] + formal["post_spontaneous_sec"]
    duration += (len(stage_rows) - 1) * formal["rest_between_stages_sec"] + formal["rest_after_last_stage_sec"]
    duration += formal["recording_tail_sec"]
    schedule_details={}
    if formal.get('schedule_mode')=='dt_sessions':
        from python.dt_sessions import build_session_schedule, session_plan
        schedule_details=session_plan(build_session_schedule(units,formal),system,stimulation)
        stage_rows=schedule_details['stages']
        duration=schedule_details['formal_nominal_duration_sec']
    if formal.get('schedule_mode')=='pair_batches':
        from python.pair_batches import build_batch_schedule,batch_plan
        schedule_details=batch_plan(build_batch_schedule(units,formal),system,stimulation)
        stage_rows=schedule_details['stages']
        duration=schedule_details['formal_nominal_duration_sec']
    return dict(execution_scope="full", stages=stage_rows, formal_trial_count=sum(r["trials"] for r in stage_rows),
                formal_nominal_duration_sec=duration, temporal_interval_mode=formal["temporal_interval_mode"],
                trial_interval_sec=formal["trial_interval_sec"], sequence_initial_delay_sec=initial_delay,
                routing_settle_sec=settle, switch_policy="complete_sequence_and_rest_before_switch",
                recording_mode="raw" if system["maxwell"]["raw_recording"] else "spikes_events",
                time_origin_source="raw_frame_numbers" if system["maxwell"]["raw_recording"] else "h5_boundary_events",
                raw_uncompressed_bytes_at_1024_channels_20khz=(duration * 1024 * 20000 * 2
                    if system["maxwell"]["raw_recording"] else 0),
                full_raw_reference_bytes_at_1024_channels_20khz=duration * 1024 * 20000 * 2,
                spikes_events_size_estimate_bytes=None,
                pending_inputs=["cfg_path", "culture", "formal_selection"],
                full_analysis_deferred=True, **{k:v for k,v in schedule_details.items()
                    if k not in ('formal_trial_count','formal_nominal_duration_sec','stages')})


def execute(system, stimulation, mode="mock", reporter=None, dry_run=False, quick=False, compile_cpp=False,
            probe_only=True, formal_from=None, routing_check=False, probe_order=None,
            formal_selection=None, formal_routing_check=False):
    from python.utils.progress import Reporter
    from python.utils.persistence import atomic_json
    import yaml
    import copy
    system, stimulation = copy.deepcopy(system), copy.deepcopy(stimulation)
    if formal_from is not None and formal_selection is not None:
        raise ValueError("独立正式选点与旧formal-from入口不能同时使用")
    formal_requested = formal_from is not None or formal_selection is not None
    if formal_selection is not None and probe_order is not None:
        raise ValueError("独立正式选点不使用probe_order")
    if routing_check and formal_requested:
        raise ValueError("路由检查不能与正式实验同时运行")
    if formal_routing_check and not formal_requested:
        raise ValueError("正式路由检查必须提供独立正式选点")
    if formal_requested:
        probe_only = False
    elif not probe_only:
        raise ValueError("Probe和正式实验必须分开启动；正式实验请提供--formal-selection或--formal-from")
    if probe_only:
        if probe_order is not None:
            stimulation["probe"]["order"] = probe_order
        stimulation["probe"].setdefault("order", "sequential")
        stimulation["probe"].setdefault("recording_tail_sec", 1.0)
        if stimulation["probe"].get("enforce_artifact_qc"):
            logging.warning("按最新Probe要求，伪迹仅作诊断；本次覆盖旧enforce_artifact_qc为false并保存快照")
        stimulation["probe"]["enforce_artifact_qc"] = False
    system["experiment"]["execution_scope"] = ("formal_routing_check" if formal_routing_check else
                                                "probe_routing_check" if routing_check else
                                                ("probe_only" if probe_only else "formal_only"))
    handoff = None
    if formal_from is not None:
        if probe_order is not None:
            stimulation["probe"]["order"] = probe_order
        from python.probe_handoff import load_probe_handoff
        handoff = load_probe_handoff(formal_from, system, stimulation, hardware=mode == "hardware")
    if formal_selection is not None:
        if stimulation["formal"].get("schedule_mode") == "rcb_short":
            from python.rcb_short import load_rcb_selection
            handoff = load_rcb_selection(formal_selection, system, stimulation, hardware=mode == "hardware")
        else:
            from python.formal_selection import load_formal_selection
            handoff = load_formal_selection(formal_selection, system, stimulation, hardware=mode == "hardware")
        system["maxwell"]["raw_recording"] = handoff[1]["recording_mode"] == "raw"
    reporter = reporter or Reporter()
    run_dir = create_run(system)
    formatter = logging.Formatter("%(asctime)s %(levelname)s %(message)s")
    file_handler = logging.FileHandler(run_dir / "log.txt", encoding="utf-8")
    file_handler.setFormatter(formatter)
    logger = logging.getLogger()
    logger.setLevel(logging.INFO)
    logger.addHandler(file_handler)
    try:
        check_environment(hardware=mode == "hardware" and not dry_run, api_parent=system["maxwell"].get("api_parent"))
        validate(system, stimulation, hardware=mode == "hardware" and not dry_run, probe_only=probe_only)
        if mode == "hardware" and not dry_run and probe_only and not routing_check:
            from python.acquisition_settings import validate_baseline_acquisition
            validate_baseline_acquisition(system)
        plan = make_plan(system, stimulation, probe_only=probe_only,
                         formal_units=handoff if (handoff and stimulation["formal"].get("schedule_mode") == "rcb_short")
                         else (handoff[0] if handoff else None))
        if handoff is not None:
            from dataclasses import asdict
            from python.schedule import formal_conditions
            from python.utils.persistence import write_csv
            plan.update(execution_scope="formal_only", probe_trial_count=0, formal_units=handoff[0], pending_inputs=[])
            if formal_from is not None:
                plan["source_probe_run"] = str(Path(formal_from).resolve())
            atomic_json(run_dir / "formal_selection.json", dict(units=handoff[0], reference=handoff[1]))
            if formal_selection is not None:
                import shutil
                shutil.copy2(formal_selection, run_dir / ("formal_selection_source" + Path(formal_selection).suffix))
            if stimulation['formal'].get('schedule_mode') == 'rcb_short':
                from python.pair_batches import condition_manifest, schedule_manifest
                from python.rcb_short import build_rcb_schedule
                schedule = build_rcb_schedule(handoff[0], handoff[1], stimulation['formal'])
                write_csv(run_dir / 'formal_condition_plan.csv', condition_manifest(schedule))
                write_csv(run_dir / 'formal_schedule_plan.csv', schedule_manifest(schedule))
            elif stimulation['formal'].get('schedule_mode') in ('pair_batches','dt_sessions'):
                from python.pair_batches import build_batch_schedule,condition_manifest,schedule_manifest
                if stimulation['formal'].get('schedule_mode')=='dt_sessions':
                    from python.dt_sessions import build_session_schedule
                    schedule=build_session_schedule(handoff[0],stimulation['formal'])
                else:
                    schedule=build_batch_schedule(handoff[0],stimulation['formal'])
                write_csv(run_dir/'formal_condition_plan.csv',condition_manifest(schedule))
                write_csv(run_dir/'formal_schedule_plan.csv',schedule_manifest(schedule))
            else:
                write_csv(run_dir / "formal_condition_plan.csv", [dict(stage=stage, **asdict(c))
                    for stage, conditions in formal_conditions(handoff[0], stimulation["formal"]["dt_ms"])
                    for c in conditions])
        if formal_routing_check:
            plan.update(execution_scope="formal_routing_check", planned_formal_trial_count=plan["formal_trial_count"],
                        stages=[], formal_trial_count=0,
                        formal_nominal_duration_sec=0, stimulation_sent=False,
                        raw_uncompressed_bytes_at_1024_channels_20khz=0)
        if formal_routing_check:
            n_sites = sum(len(u["electrodes"]) for u in handoff[0]) if handoff else 6
            logging.info("run=%s | 仅检查正式%d电极联合路由；不发刺激、不采集H5", run_dir, n_sites)
        elif routing_check:
            plan.update(execution_scope="probe_routing_check", probe_trial_count=0, stimulation_sent=False)
        atomic_json(run_dir / "experiment_plan.json", plan)
        if routing_check:
            logging.info("run=%s | 仅检查原候选unit的四位点独立路由；不发送刺激、不采集H5", run_dir)
        elif probe_only:
            logging.info("run=%s | 仅运行Probe，完成后停止；不会进入正式实验", run_dir)
        else:
            logging.info("run=%s | 正式trial=%d | 名义时长=%.1fmin | recording_mode=%s",
                         run_dir, plan["formal_trial_count"], plan["formal_nominal_duration_sec"] / 60,
                         plan["recording_mode"])
            if system["maxwell"]["raw_recording"]:
                logging.info("raw未压缩估计=%.1fGB", plan["raw_uncompressed_bytes_at_1024_channels_20khz"] / 1e9)
            else:
                logging.info("仅保存全部记录电极spikes、事件和元数据；raw波形0字节，总大小取决于实际spike数")
        if dry_run:
            snapshot = run_dir / "config_snapshot"
            snapshot.mkdir()
            for name, cfg in (("system", system), ("stimulation", stimulation)):
                (snapshot / f"{name}.yaml").write_text(yaml.safe_dump(cfg, allow_unicode=True), encoding="utf-8")
            if probe_only and plan["candidate_units"]:
                from analysis.utils.io import parse_cfg
                from python.figures import unit_map
                from python.utils.persistence import write_csv
                from shutil import copy2
                cfg_path = Path(system["electrode_map"]["cfg_path"])
                archived_cfg = run_dir / (datetime.now().strftime("%Hh%Mm%Ss") + ".cfg")
                copy2(cfg_path, archived_cfg)
                unit_map(parse_cfg(archived_cfg), plan["candidate_units"], run_dir / "pre_experiment/candidate_units")
                write_csv(run_dir / "pre_experiment/candidate_sites.csv", [dict(
                    unit_id=u["unit_id"], center=u["center"], electrodes=";".join(map(str, u["electrodes"])),
                    distances_um=";".join(map(str, u["distances_um"]))) for u in plan["candidate_units"]])
            atomic_json(run_dir / "dry_run.json", dict(status="plan_only", hardware_contacted=False, **plan))
            return run_dir
        if mode == "hardware":
            if compile_cpp or system["maxwell"]["monitor_enabled"]:
                build_cpp(system)
            from python.maxwell_setup import MaxLabBackend
            backend = MaxLabBackend(system, reporter)
        else:
            if quick:
                system["mock"]["trials_per_condition_override"] = 2
                system["mock"]["baseline_duration_override_sec"] = 40
            from python.mock_backend import MockBackend
            backend = MockBackend(system, reporter)
        from python.experiment_runner import ExperimentRunner
        runner = ExperimentRunner(system, stimulation, run_dir, backend, reporter,
                                  probe_only=probe_only, formal_handoff=handoff, routing_check=routing_check,
                                  formal_routing_check=formal_routing_check)
        runner.run()
        return run_dir
    except BaseException as exc:
        logging.exception("运行失败或中止；run=%s", run_dir)
        atomic_json(run_dir / "failure.json", dict(error=str(exc), error_type=type(exc).__name__, run_dir=str(run_dir)))
        raise
    finally:
        file_handler.close()
        logger.removeHandler(file_handler)


def main():
    parser = argparse.ArgumentParser(description="MaxWell 单电极/同步/时序刺激实验")
    parser.add_argument("--config-dir", type=Path, default=ROOT / "config")
    parser.add_argument("--mode", choices=["mock", "hardware"], default="mock")
    parser.add_argument("--enable-hardware", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--quick", action="store_true", help="只缩短模拟数据；不改变真实协议")
    parser.add_argument("--headless", action="store_true")
    parser.add_argument("--gui", action="store_true")
    parser.add_argument("--build-cpp", action="store_true")
    stage = parser.add_mutually_exclusive_group()
    stage.add_argument("--probe-only", action="store_true", help="仅执行Probe（默认）；完成后停止，待人工审阅")
    stage.add_argument("--formal-from", type=Path, help="独立启动正式实验，读取已审阅的Probe结果目录，不重复Probe")
    stage.add_argument("--formal-selection", type=Path, help="独立选点Python/JSON；支持跨轮Probe证据及人工选点")
    stage.add_argument("--probe-routing-check", action="store_true", help="只检查候选unit能否四位点独立路由，不发送刺激")
    parser.add_argument("--formal-routing-check", action="store_true", help="结合正式选点只检查六电极联合路由，不刺激")
    parser.add_argument("--probe-order", choices=["sequential", "unit_interleaved"],
                        help="Probe顺序；交替模式为A/B/C/D每0.5秒换一位点，各位点每2秒一次")
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    try:
        system, stimulation = load_configuration(args.config_dir)
        if args.probe_order is not None:
            stimulation["probe"]["order"] = args.probe_order
        wants_gui = args.gui or (system["gui"]["enabled"] and not args.headless and not args.dry_run)
        if wants_gui and (args.probe_routing_check or stimulation.get("probe", {}).get("order") == "unit_interleaved"):
            raise ValueError("交替Probe和路由检查请使用--headless终端模式")
        if (args.formal_from or args.formal_selection or args.formal_routing_check) and wants_gui:
            raise ValueError("正式实验及正式路由检查请使用--headless；GUI仅运行Probe")
        if args.gui or (system["gui"]["enabled"] and not args.headless and not args.dry_run):
            from python.gui import launch
            return launch(system, stimulation, args)
        if args.mode == "hardware" and not args.enable_hardware and not args.dry_run:
            raise ValueError("真实执行请显式使用 --mode hardware --enable-hardware")
        output = execute(system, stimulation, args.mode, dry_run=args.dry_run, quick=args.quick,
                         compile_cpp=args.build_cpp, probe_only=not (args.formal_from or args.formal_selection), formal_from=args.formal_from,
                         routing_check=args.probe_routing_check, probe_order=args.probe_order,
                         formal_selection=args.formal_selection, formal_routing_check=args.formal_routing_check)
        print(f"运行结果目录: {output.resolve()}")
        return 0
    except KeyboardInterrupt:
        logging.error("用户中断")
        return 130
    except Exception:
        logging.exception("启动/执行失败")
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
