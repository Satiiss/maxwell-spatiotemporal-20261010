"""Fourth-batch 4-site randomized complete block (RCB) short-interval schedule."""
from __future__ import annotations

from collections import Counter
import copy
import json
import math
import random
from dataclasses import asdict
from pathlib import Path
import runpy

from analysis.utils.io import parse_cfg
from .formal_selection import _read_probe_evidence
from .pair_batches import condition_manifest, schedule_manifest
from .schedule import Condition, next_onset_interval, pulse_duration_sec
from .utils.persistence import atomic_json, sha256, write_csv

DEFAULT_DT_MS = [1, 2, 3, 5, 10, 20]
DEFAULT_BLOCKS = 60
DEFAULT_SEED = 20261227


def configure_rcb_short(
    stimulation,
    *,
    dt_ms=None,
    blocks=DEFAULT_BLOCKS,
    seed=DEFAULT_SEED,
    pre_spontaneous_sec=180.0,
    post_spontaneous_sec=180.0,
    pilot_blocks=None,
):
    """Return a deep copy configured for 4-site randomized complete block acquisition."""
    result = copy.deepcopy(stimulation)
    selected_dt = list(DEFAULT_DT_MS if dt_ms is None else dt_ms)
    if pilot_blocks is not None:
        if isinstance(pilot_blocks, bool) or not isinstance(pilot_blocks, int) or pilot_blocks < 1:
            raise ValueError("pilot_blocks必须为正整数")
        run_blocks = pilot_blocks
        pre_sec = 0.0
        post_sec = 0.0
        pilot_mode = True
    else:
        run_blocks = blocks
        pre_sec = float(pre_spontaneous_sec)
        post_sec = float(post_spontaneous_sec)
        pilot_mode = False
    result["formal"].update(
        schedule_mode="rcb_short",
        dt_ms=selected_dt,
        trials_per_condition=run_blocks,
        blocks=run_blocks,
        pilot_mode=pilot_mode,
        random_seed=int(seed),
        condition_order="randomized_complete_block",
        temporal_interval_mode="after_second",
        pre_spontaneous_sec=pre_sec,
        post_spontaneous_sec=post_sec,
    )
    validate_rcb_config(result["formal"], result["protocol"])
    return result


def validate_rcb_config(cfg, protocol=None):
    if cfg.get("condition_order") != "randomized_complete_block":
        raise ValueError("第四批RCB方案要求condition_order='randomized_complete_block'")
    if cfg.get("temporal_interval_mode") != "after_second":
        raise ValueError("第四批RCB方案要求末脉冲结束后静息（after_second）")
    blocks = cfg.get("blocks", cfg.get("trials_per_condition"))
    if isinstance(blocks, bool) or not isinstance(blocks, int) or blocks < 1:
        raise ValueError("blocks/trials_per_condition必须为正整数")
    if isinstance(cfg.get("random_seed"), bool) or not isinstance(cfg.get("random_seed"), int):
        raise ValueError("random_seed必须为整数")
    dt = cfg.get("dt_ms")
    if (
        not isinstance(dt, list)
        or not dt
        or any(
            isinstance(x, bool)
            or not isinstance(x, (int, float))
            or not math.isfinite(x)
            or x <= 0
            for x in dt
        )
        or len({float(x) for x in dt}) != len(dt)
    ):
        raise ValueError("dt_ms必须为非空、不重复的有限正数列表")
    if protocol is not None:
        min_dt_ms = pulse_duration_sec(protocol) * 1000.0
        too_short = [float(x) for x in dt if float(x) + 1e-9 < min_dt_ms]
        if too_short:
            raise ValueError(
                f"以下间隔短于当前双相脉冲总时长 {min_dt_ms:.2f} ms：{too_short}；"
                "会产生波形重叠（如300 µs/phase下0.25 ms重叠0.35 ms），请改用>=1 ms或先重新验证脉宽"
            )
    for key in ("pre_spontaneous_sec", "post_spontaneous_sec", "recording_tail_sec", "trial_interval_sec"):
        x = cfg.get(key)
        if isinstance(x, bool) or not isinstance(x, (int, float)) or not math.isfinite(x) or x < 0:
            raise ValueError(f"{key}必须是有限非负秒数")
    if cfg["trial_interval_sec"] < 0.2:
        raise ValueError("第四批至少保留200 ms响应窗；默认末脉冲后静息1.0 s")


def default_rcb_placeholder(formal_units=None):
    if formal_units and isinstance(formal_units, list):
        sites = [e for u in formal_units for e in u["electrodes"]]
    else:
        sites = [11, 12, 21, 31]
    units = [
        dict(formal_unit=1, source_unit="u1", electrodes=sites[:2], site_metrics=[]),
        dict(formal_unit=2, source_unit="u2", electrodes=[sites[2]], site_metrics=[]),
        dict(formal_unit=3, source_unit="u3", electrodes=[sites[3]], site_metrics=[]),
    ]
    pairs = [
        dict(pair_id="u1-a__u1-b", labels=["u1-a", "u1-b"], electrodes=sites[:2], relation="local"),
        dict(pair_id="u2-a__u3-a", labels=["u2-a", "u3-a"], electrodes=sites[2:4], relation="cross"),
    ]
    return units, dict(
        selection_mode="rcb_short_4site_selection",
        pair_layout="3unit_2_1_1",
        selected_pairs=pairs,
        recording_mode="raw",
    )


def load_rcb_selection(path, system, stimulation, hardware=False):
    path = Path(path).expanduser().resolve()
    selection = (
        runpy.run_path(str(path))["SELECTION"]
        if path.suffix == ".py"
        else json.loads(path.read_text(encoding="utf-8"))
    )
    units, reference = validate_rcb_selection(selection, system, stimulation, path.parent, hardware=hardware)
    reference.update(selection_file=str(path), selection_sha256=sha256(path))
    return units, reference


def _resolve_pairs(labeled_units, selection):
    """Map 4 unique labeled sites into exactly 2 non-overlapping stimulus pairs."""
    counts = [len(u["electrodes"]) for u in labeled_units]
    if counts == [2, 1, 1]:
        u1, u2, u3 = labeled_units
        return "3unit_2_1_1", [
            dict(
                pair_id=f"{u1['labels'][0]}__{u1['labels'][1]}",
                labels=list(u1["labels"]),
                electrodes=list(u1["electrodes"]),
                relation="local",
            ),
            dict(
                pair_id=f"{u2['labels'][0]}__{u3['labels'][0]}",
                labels=[u2["labels"][0], u3["labels"][0]],
                electrodes=[u2["electrodes"][0], u3["electrodes"][0]],
                relation="cross",
            ),
        ]
    if counts == [3, 1]:
        u1, u2 = labeled_units
        return "2unit_3_1", [
            dict(
                pair_id=f"{u1['labels'][0]}__{u1['labels'][1]}",
                labels=u1["labels"][:2],
                electrodes=u1["electrodes"][:2],
                relation="local",
            ),
            dict(
                pair_id=f"{u1['labels'][2]}__{u2['labels'][0]}",
                labels=[u1["labels"][2], u2["labels"][0]],
                electrodes=[u1["electrodes"][2], u2["electrodes"][0]],
                relation="cross",
            ),
        ]
    if counts == [2, 2]:
        pair_mode = selection.get("pair_mode")
        u1, u2 = labeled_units
        if pair_mode == "two_local":
            return "2unit_2_2_two_local", [
                dict(
                    pair_id=f"{u1['labels'][0]}__{u1['labels'][1]}",
                    labels=list(u1["labels"]),
                    electrodes=list(u1["electrodes"]),
                    relation="local",
                ),
                dict(
                    pair_id=f"{u2['labels'][0]}__{u2['labels'][1]}",
                    labels=list(u2["labels"]),
                    electrodes=list(u2["electrodes"]),
                    relation="local",
                ),
            ]
        if pair_mode == "two_cross":
            return "2unit_2_2_two_cross", [
                dict(
                    pair_id=f"{u1['labels'][0]}__{u2['labels'][0]}",
                    labels=[u1["labels"][0], u2["labels"][0]],
                    electrodes=[u1["electrodes"][0], u2["electrodes"][0]],
                    relation="cross",
                ),
                dict(
                    pair_id=f"{u1['labels'][1]}__{u2['labels'][1]}",
                    labels=[u1["labels"][1], u2["labels"][1]],
                    electrodes=[u1["electrodes"][1], u2["electrodes"][1]],
                    relation="cross",
                ),
            ]
        raise ValueError(
            "2个unit各选2个电极（[2,2]）时，必须在SELECTION中显式指定 "
            "pair_mode='two_local' 或 pair_mode='two_cross'"
        )
    raise ValueError(
        f"RCB四位点选点仅支持3个unit[2,1,1]（优先）或2个unit兜底[3,1]/[2,2]，当前为{counts}；禁止共用同一电极"
    )


def validate_rcb_selection(selection, system, stimulation, base_dir, hardware=False):
    base = Path(base_dir).resolve()
    culture = str(selection.get("culture_id") or "")
    if not culture or culture != str(system["culture"]["id"] or ""):
        raise ValueError("正式选点文件的culture_id必须与当前培养物一致")
    cfg = Path(system["electrode_map"]["cfg_path"])
    cfg_hash = sha256(cfg)
    mapping = {int(r["electrode"]): r for r in parse_cfg(cfg)}
    minimum = selection.get("minimum_success_trials", 6)
    recording_mode = selection.get("recording_mode", "raw")
    if recording_mode not in ("raw", "spikes_events"):
        raise ValueError("recording_mode只能为raw或spikes_events")
    if stimulation["formal"].get("pilot_mode") and recording_mode != "raw":
        raise ValueError("试跑模式（--pilot-blocks）必须启用recording_mode='raw'以核查0–8 ms原始电压波形")
    if isinstance(minimum, bool) or not isinstance(minimum, int) or not 1 <= minimum <= 10:
        raise ValueError("minimum_success_trials必须为1–10整数")
    chosen = selection.get("units")
    if not isinstance(chosen, list) or len(chosen) not in (2, 3):
        raise ValueError("RCB四位点选点必须填写3个unit（优先[2,1,1]）或2个unit（兜底[3,1]/[2,2]）")
    counts = [len(entry.get("electrodes", [])) for entry in chosen]
    if sum(counts) != 4:
        raise ValueError(f"RCB方案要求恰好4个独立刺激电极（不共用位点），当前共{sum(counts)}个")
    used, seen_units, source_cache, output, labeled_units = set(), set(), {}, [], []
    for index, entry in enumerate(chosen, 1):
        sites = entry.get("electrodes")
        if (
            not isinstance(sites, list)
            or not sites
            or any(isinstance(e, bool) or not isinstance(e, int) for e in sites)
            or len(set(sites)) != len(sites)
            or used.intersection(sites)
        ):
            raise ValueError("RCB正式选点必须为4个互不重复的整数电极ID；禁止共用同一电极")
        if any(e not in mapping for e in sites):
            raise ValueError("正式电极不属于当前CFG")
        source_path = entry.get("source_run")
        label = str(entry.get("source_unit") or entry.get("name") or f"manual_{index:02d}")
        exceptions = entry.get("exceptions", {})
        if not isinstance(exceptions, dict) or any(str(k) not in {str(e) for e in sites} for k in exceptions):
            raise ValueError("exceptions只能逐电极填写已选择位点的理由")
        metrics = []
        if source_path:
            source = Path(source_path).expanduser()
            source = (source if source.is_absolute() else base / source).resolve()
            identity = (str(source), label)
            if source not in source_cache:
                source_cache[source] = _read_probe_evidence(source, system, stimulation, cfg_hash, hardware)
            evidence = source_cache[source]
            allowed = evidence["members"].get(label)
            if allowed is None or not set(sites).issubset(allowed):
                raise ValueError("正式电极不属于所注明的源Probe unit")
            for electrode in sites:
                row = evidence["metrics"].get((label, electrode))
                if row is None or row.get("status") != "complete":
                    raise ValueError("引用的Probe位点没有完整实测记录")
                try:
                    total, successes = int(row["all_trials"]), int(row["success_trials"])
                    fraction, response = float(row["success_fraction"]), float(row["response_10_50ms_mean"])
                except (ValueError, TypeError) as exc:
                    raise ValueError("Probe次数或响应字段无效") from exc
                if (
                    total != 10
                    or not 0 <= successes <= total
                    or not math.isfinite(response)
                    or response < 0
                    or not math.isclose(fraction, successes / total)
                ):
                    raise ValueError("Probe必须有完整10次且次数/比例一致；缺失数据不能标成实测")
                reason = exceptions.get(electrode, exceptions.get(str(electrode), ""))
                if not isinstance(reason, str):
                    raise ValueError("人工例外理由必须为文本")
                passed = successes >= minimum
                if not passed and not reason.strip():
                    raise ValueError(
                        f"电极{electrode}仅{successes}/10，低于参考门槛；如人工选用须逐电极填写exceptions理由"
                    )
                saved_eligible = row.get("eligible", "").strip().lower()
                if saved_eligible not in ("", "true", "false"):
                    raise ValueError("源Probe eligible字段无效")
                metrics.append(
                    dict(
                        electrode=electrode,
                        success_trials=successes,
                        all_trials=total,
                        success_fraction=fraction,
                        response_10_50ms_mean=response,
                        source_eligible=(saved_eligible == "true") if saved_eligible else None,
                        meets_reference_policy=passed,
                        manual_exception_reason=reason.strip() or None,
                        threshold_rule=evidence["reference"]["probe_policy"]["threshold_rule"],
                    )
                )
        else:
            identity = (None, label)
            reason = entry.get("selection_reason")
            if not isinstance(reason, str) or not reason.strip():
                raise ValueError("无Probe来源的人工选点必须填写selection_reason；不会伪造Probe合格记录")
            metrics = [
                dict(
                    electrode=e,
                    success_trials=None,
                    all_trials=None,
                    meets_reference_policy=None,
                    selection_reason=reason.strip(),
                    evidence="manual_unscored",
                )
                for e in sites
            ]
        if identity in seen_units:
            raise ValueError("不能把同一源unit重复拆成多个正式unit")
        seen_units.add(identity)
        used.update(sites)
        site_labels = [f"u{index}-{'abc'[j]}" for j in range(len(sites))]
        labeled_units.append(dict(electrodes=list(sites), labels=site_labels))
        output.append(
            dict(
                formal_unit=index,
                source_unit=label,
                electrodes=list(sites),
                labels=site_labels,
                source_probe_run=str(source) if source_path else None,
                site_metrics=metrics,
            )
        )
    pair_layout, pairs = _resolve_pairs(labeled_units, selection)
    if len({e for p in pairs for e in p["electrodes"]}) != 4:
        raise ValueError("两对组合必须覆盖4个互不重叠的刺激电极")
    reference = dict(
        selection_mode="rcb_short_4site_selection",
        culture_id=culture,
        recording_mode=recording_mode,
        cfg_sha256=cfg_hash,
        minimum_success_trials=minimum,
        pair_layout=pair_layout,
        selected_pairs=pairs,
        sources=[v["reference"] for v in source_cache.values()],
        selected_units=output,
        source_files_modified=False,
    )
    return output, reference


def build_rcb_conditions(formal_units, reference, dt_ms):
    pairs = reference["selected_pairs"]
    singles = []
    for u in formal_units:
        labels = u.get("labels") or [f"u{u['formal_unit']}-{'abc'[j]}" for j in range(len(u["electrodes"]))]
        for e, lab in zip(u["electrodes"], labels):
            singles.append(Condition(lab, "single", (int(e),), (lab,), 0.0, "single"))
    sync = [
        Condition(
            f"{p['labels'][0]}__{p['labels'][1]}",
            "synchronous",
            (int(p["electrodes"][0]), int(p["electrodes"][1])),
            tuple(p["labels"]),
            0.0,
            p["relation"],
        )
        for p in pairs
    ]
    temporal = []
    for dt in dt_ms:
        for p in pairs:
            (la, lb), (ea, eb), rel = p["labels"], p["electrodes"], p["relation"]
            for (l1, l2), (e1, e2) in (((la, lb), (ea, eb)), ((lb, la), (eb, ea))):
                name = f"{l1}__{l2}__dt{float(dt):g}ms"
                temporal.append(Condition(name, "temporal", (int(e1), int(e2)), (l1, l2), float(dt), rel))
    sham = [Condition("sham", "sham", (), ("sham",), 0.0, "sham")]
    conditions = singles + sync + temporal + sham
    expected = 4 + 2 + 2 * len(dt_ms) * 2 + 1
    if len(conditions) != expected or len({c.name for c in conditions}) != expected:
        raise ValueError("RCB条件构造异常：数量或名称重复")
    return conditions


def build_rcb_schedule(formal_units, reference, cfg, *, blocks=None):
    validate_rcb_config(cfg)
    n_blocks = int(cfg["blocks"] if blocks is None else blocks)
    if n_blocks < 1:
        raise ValueError("区组数必须为正整数")
    all_sites = [e for u in formal_units for e in u["electrodes"]]
    if len(set(all_sites)) != 4:
        raise ValueError("RCB调度要求恰好4个互不重复的刺激位点")
    conditions = build_rcb_conditions(formal_units, reference, cfg["dt_ms"])
    stage_name = "rcb_pilot" if cfg.get("pilot_mode") else "rcb_formal"
    rng = random.Random(int(cfg["random_seed"]))
    steps = []
    for block_idx in range(1, n_blocks + 1):
        order = list(conditions)
        rng.shuffle(order)
        for pos, cond in enumerate(order, 1):
            pair_id = "__".join(sorted(cond.labels)) if cond.kind in ("synchronous", "temporal") else ""
            steps.append(
                dict(
                    action="trial",
                    stage=stage_name,
                    condition=cond,
                    round=block_idx,
                    block_index=block_idx,
                    position_in_block=pos,
                    batch_id=stage_name,
                    pair_id=pair_id,
                    checkpoint="",
                )
            )
    return steps


def rcb_plan(steps, system, stimulation, reference):
    cfg = stimulation["formal"]
    protocol = stimulation["protocol"]
    overhead = protocol["sequence_initial_delay_samples"] * 50e-6 + system["routing"]["settle_wait_ms"] / 1000.0
    pulse = pulse_duration_sec(protocol)
    stim_duration = sum(next_onset_interval(s["condition"], cfg, pulse) + overhead for s in steps if s["action"] == "trial")
    total_trials = sum(s["action"] == "trial" for s in steps)
    blocks = len({s["block_index"] for s in steps if s["action"] == "trial"})
    cond_per_block = total_trials // blocks if blocks else 0
    total_duration = (
        stim_duration
        + float(cfg["pre_spontaneous_sec"])
        + float(cfg["post_spontaneous_sec"])
        + float(cfg["recording_tail_sec"])
    )
    counts = Counter(s["stage"] for s in steps if s["action"] == "trial")
    return dict(
        schedule_mode="rcb_short",
        pilot_mode=bool(cfg.get("pilot_mode")),
        blocks=blocks,
        conditions_per_block=cond_per_block,
        random_seed=int(cfg["random_seed"]),
        dt_ms=[float(x) for x in cfg["dt_ms"]],
        pair_layout=reference["pair_layout"],
        selected_pairs=reference["selected_pairs"],
        formal_trial_count=total_trials,
        primary_trial_count=total_trials,
        reference_trial_count=0,
        stimulation_schedule_duration_sec=stim_duration,
        formal_nominal_duration_sec=total_duration,
        stages=[dict(stage=k, trials=v) for k, v in counts.items()],
        schedule_steps=[
            dict(s, condition=asdict(s["condition"])) if s["action"] == "trial" else dict(s)
            for s in steps
        ],
    )


def run_rcb_short(runner):
    """Execute 4-site randomized complete block acquisition using the existing H5 logger."""
    cfg = runner.stimulation["formal"]
    blocks = int(cfg["blocks"])
    if not runner.backend.realtime and runner.system["mock"].get("trials_per_condition_override"):
        blocks = int(runner.system["mock"]["trials_per_condition_override"])
    _, reference = runner.formal_handoff
    steps = build_rcb_schedule(runner.formal_units, reference, cfg, blocks=blocks)
    total = sum(s["action"] == "trial" for s in steps)
    runner.global_total = runner.completed_trials + total
    block_name = "spatiotemporal"
    directory = runner.run_dir / "raw_data" / block_name
    directory.mkdir(parents=True, exist_ok=True)
    plan = rcb_plan(steps, runner.system, runner.stimulation, reference)
    atomic_json(directory / "rcb_schedule.json", plan)
    write_csv(directory / "condition_manifest.csv", condition_manifest(steps))
    write_csv(directory / "schedule_manifest.csv", schedule_manifest(steps))

    sites = [e for u in runner.formal_units for e in u["electrodes"]]
    pool = runner.backend.route(sites)
    if len(pool) != 4 or len(set(pool.values())) != 4:
        raise ValueError("第四批RCB四电极必须独立路由到4个不同刺激单元")

    if float(cfg["pre_spontaneous_sec"]) > 0:
        runner.spontaneous(
            directory / "01_pre_spont", block_name, "01_pre_spont", float(cfg["pre_spontaneous_sec"])
        )
    runner.start_segment(directory / "02_stim", block_name, "02_stim", total)
    deadline = None
    count = 0
    for idx, s in enumerate(steps, 1):
        runner.reporter.check()
        runner._trial_context = {
            "batch_id": s["batch_id"],
            "pair_id": s["pair_id"],
            "checkpoint": s["checkpoint"],
            "block_index": s["block_index"],
            "position_in_block": s["position_in_block"],
            "random_seed": int(cfg["random_seed"]),
            "schedule_index": idx,
        }
        count += 1
        c = s["condition"]
        period = next_onset_interval(c, cfg, pulse_duration_sec(runner.stimulation["protocol"]))
        deadline = runner.one_trial(c, s["round"], period, count, total, s["stage"], deadline)
    if runner.backend.realtime and deadline is not None:
        runner.reporter.wait_until(deadline)
    runner._formal_sequence = None
    runner._trial_context = {}
    runner.backend.disconnect_active() if runner.backend.realtime else runner.backend.switch(())
    runner.reporter.wait(float(cfg["recording_tail_sec"]), "刺激段尾部录制", realtime=runner.backend.realtime)
    if not runner.backend.realtime:
        runner.backend.advance(float(cfg["recording_tail_sec"]))
    _, manifest_rows = runner.finish_segment(total, allow_missing_sham=not bool(cfg.get("pilot_mode")))
    if float(cfg["post_spontaneous_sec"]) > 0:
        runner.spontaneous(
            directory / "03_post_spont", block_name, "03_post_spont", float(cfg["post_spontaneous_sec"])
        )
    summary = {k: v for k, v in plan.items() if k != "schedule_steps"}
    summary["missing_sham_trial_ids"] = [
        int(r["trial_id"]) for r in manifest_rows if r["kind"] == "sham" and r["timing_source"] != "h5_events"
    ]
    return summary
