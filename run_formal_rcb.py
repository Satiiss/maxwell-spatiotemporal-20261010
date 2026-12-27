"""Standalone entry for 4-site randomized complete block (RCB) short-interval sessions.

Edit only the configuration section below. Default invocation is dry-run (no hardware).
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parent

# Edit only this section. Paths inside SELECTION are relative to this file.
CONFIG_DIR = "config"  # Set to your current culture's configuration directory.
INTER_SEQUENCE_REST_SEC = 1.0  # Seconds after the last complete pulse ends.
DT_MS = [1, 2, 3, 5, 10, 20]  # Non-zero intervals; 0 ms sync and sham are included automatically.
BLOCKS = 60  # Complete randomized blocks (31 conditions/block -> 1,860 trials).
RANDOM_SEED = 20261227
PRE_SPONTANEOUS_SEC = 180
POST_SPONTANEOUS_SEC = 180

SELECTION = {
    "culture_id": "",  # Must match CONFIG_DIR/system.yaml.
    "recording_mode": "raw",  # Keep "raw" to inspect 0-8 ms waveforms and analog recovery.
    "minimum_success_trials": 6,  # Reference policy; does not rewrite Probe scores.
    # Optional ONLY when using the [2, 2] 2-unit fallback: "two_local" or "two_cross".
    # "pair_mode": "two_local",
    "units": [
        # Preferred 3-unit, 4-independent-electrode layout ([2, 1, 1]):
        # Pair 1 (local): u1-a / u1-b
        # Pair 2 (cross): u2-a / u3-a
        # {"source_run": "data/YOUR_PROBE_RUN", "source_unit": "candidate_01",
        #  "electrodes": [ID_U1A, ID_U1B], "exceptions": {}},
        # {"source_run": "data/YOUR_PROBE_RUN", "source_unit": "candidate_02",
        #  "electrodes": [ID_U2A], "exceptions": {}},
        # {"source_run": "data/YOUR_PROBE_RUN", "source_unit": "candidate_03",
        #  "electrodes": [ID_U3A], "exceptions": {}},
        #
        # Fallback 2-unit [3, 1]: Pair 1=(u1-a, u1-b), Pair 2=(u1-c, u2-a).
        # Fallback 2-unit [2, 2]: also set "pair_mode": "two_local" or "two_cross".
        # Without Probe evidence, omit "source_run" and set "name" + "selection_reason".
    ],
}
# End editable section. No default experimental electrodes are selected.


def main():
    import argparse
    import json
    import logging
    from main import load_configuration, execute

    parser = argparse.ArgumentParser(description="第四批四位点随机完全区组采集入口；默认仅预演，不连接设备")
    parser.add_argument("--enable-hardware", action="store_true", help="显式允许连接设备；未指定时仅预演")
    parser.add_argument("--routing-check", action="store_true", help="仅检查四电极联合路由，不发刺激、不采集H5")
    parser.add_argument(
        "--pilot-blocks",
        type=int,
        default=None,
        help="试跑区组数（建议3）；跳过前后自发活动并强制保存原始电压",
    )
    args = parser.parse_args()
    if args.routing_check and args.pilot_blocks is not None:
        raise ValueError("--routing-check 与 --pilot-blocks 不能同时使用")

    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    logging.getLogger("fontTools").setLevel(logging.WARNING)
    mode_desc = (
        "仅预演，不连接设备"
        if not args.enable_hardware
        else "仅执行零刺激四电极联合路由检查"
        if args.routing_check
        else f"执行试跑（{args.pilot_blocks} 个随机区组，保存原始电压）"
        if args.pilot_blocks is not None
        else "执行正式随机完全区组采集"
    )
    print(mode_desc)

    directory = Path(CONFIG_DIR).expanduser()
    system, stimulation = load_configuration(directory if directory.is_absolute() else ROOT / directory)
    if INTER_SEQUENCE_REST_SEC is not None:
        stimulation["formal"]["trial_interval_sec"] = INTER_SEQUENCE_REST_SEC
    from python.rcb_short import configure_rcb_short

    stimulation = configure_rcb_short(
        stimulation,
        dt_ms=DT_MS,
        blocks=BLOCKS,
        seed=RANDOM_SEED,
        pre_spontaneous_sec=PRE_SPONTANEOUS_SEC,
        post_spontaneous_sec=POST_SPONTANEOUS_SEC,
        pilot_blocks=args.pilot_blocks,
    )
    run = execute(
        system,
        stimulation,
        mode="hardware",
        formal_selection=Path(__file__),
        dry_run=not args.enable_hardware,
        formal_routing_check=args.routing_check,
    )
    plan = json.loads((run / "experiment_plan.json").read_text(encoding="utf-8"))
    for unit in plan.get("formal_units", []):
        print(f"正式unit {unit['formal_unit']} 来源={unit['source_unit']} 电极={unit['electrodes']}")
        for metric in unit["site_metrics"]:
            print("  ", metric)
    for idx, pair in enumerate(plan.get("selected_pairs", []), 1):
        print(f"配对 {idx} ({pair['relation']}): {pair['pair_id']} -> {pair['electrodes']}")
    print(
        f"模式={'pilot' if plan.get('pilot_mode') else 'formal'} | "
        f"区组={plan.get('blocks')} | 每区组条件={plan.get('conditions_per_block')} | "
        f"总试次={plan['formal_trial_count']} | 名义时长={plan['formal_nominal_duration_sec']/60:.1f}min"
    )
    print(f"随机种子={plan.get('random_seed')} | 录制模式={plan.get('recording_mode')} | 结果目录={run}")
    if args.enable_hardware and not args.routing_check and args.pilot_blocks is not None:
        print(f"下一步立即运行波形质检: python tools/check_rcb_pilot_waveforms.py {run}")


if __name__ == "__main__":
    main()
