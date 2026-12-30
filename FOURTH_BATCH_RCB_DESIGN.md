# 第四批：四位点随机完全区组短间隔实验（`rcb_short`）

本分支从 `third-batch-dt-sessions` 派生，保留原有的 Probe 入口与第二、第三批全部正式入口不变，新增独立入口 `run_formal_rcb.py` 与质检脚本。

## 1. Probe 筛选与早窗复核

`run_probe.py` 现已内置 `3–10 ms` 早窗响应、前后半程重复性与单次试次空间留一余弦相似度指标，默认采用只读提示模式（`ENFORCE_EARLY_WINDOW_QC = False`），保持原有 `10–50 ms` 配对 `6/10` 判定向后兼容；如需用早窗分级同步拦截不合格位点，可在 `run_probe.py` 顶部将 `ENFORCE_EARLY_WINDOW_QC` 改为 `True`。Probe 完成后，可运行只读复核工具查看分级并自动生成 RCB 四位点推荐：

```bash
python tools/review_probe_early_window.py data/YOUR_PROBE_RUN
```

脚本会在 `pre_experiment/`（或 `--out-dir` 指定目录）输出 `probe_early_window_review.csv`、`probe_early_window_recommendation.json` 与诊断图 `probe_early_window_review.png`，并打印可直接粘贴到 `run_formal_rcb.py` 的 `SELECTION["units"]` 片段；全程只读，不改动原始 Probe 文件。

## 2. 实验结构与参数

编辑 `run_formal_rcb.py` 顶部常量与 `SELECTION`：

- **位点布局**：恰好 4 个独立刺激电极，组成 2 对且不共用电极。
  - 优先 3 个 unit：`[2, 1, 1]`，组成 1 对同 unit 近距对 `u1-a / u1-b` 与 1 对跨 unit 远距对 `u2-a / u3-a`。
  - 兜底 2 个 unit：`[3, 1]` 组成 `u1-a / u1-b` 与 `u1-c / u2-a`；或 `[2, 2]` 并显式指定 `pair_mode: "two_local"` 或 `"two_cross"`。
- **刺激条件**：每区组 `31` 个条件，区组内按随机种子独立打乱顺序：
  - 4 个单点刺激；
  - 2 对同步刺激 `0 ms`；
  - 2 对 × 6 个非零间隔 `1, 2, 3, 5, 10, 20 ms` × 2 个方向共 24 次；
  - 1 次 `sham` 空白对照，仅写入事件时间戳，无电刺激输出。
- **间隔下限**：在 `300 µs` 单相脉宽、完整双相脉冲 `0.60 ms` 参数下，脚本自动拦截小于 `0.60 ms` 的间隔（如 `0.25 ms`），避免脉冲物理重叠。
- **原始电压留存**：默认 `"recording_mode": "raw"`，保存连续原始电压以核查 `0–8 ms` 恢复波形；试跑模式强制要求 `raw`。
- **时长估算**：60 个区组共 `1,860` 次试次，刺激段约 `31 min`，加前后各 `3 min` 自发活动与切换开销，总计约 `40–42 min`。

## 3. 实验室 Linux 启动流程

先激活环境 `conda activate maxlab`，并单独克隆本分支：

```bash
git clone --branch fourth-batch-rcb-short https://github.com/Satiiss/maxwell-spatiotemporal-20261010.git spatiotemporal_fourth_batch
cd spatiotemporal_fourth_batch
git rev-parse HEAD
```

按以下 5 步依次执行：

1. **预演计划，不连接设备**：
   ```bash
   python run_formal_rcb.py
   ```
2. **零刺激四电极联合路由检查**：
   ```bash
   python run_formal_rcb.py --routing-check --enable-hardware
   ```
3. **正式采集前试跑 3 个随机区组**，跳过前后自发活动、强制保存原始电压：
   ```bash
   python run_formal_rcb.py --pilot-blocks 3 --enable-hardware
   ```
4. **立即核查试跑波形与文件完整性**：
   ```bash
   python tools/check_rcb_pilot_waveforms.py data/YOUR_PILOT_RUN
   ```
   检查通过后，在 `qc/pilot_waveform_qc.png` 确认 `0, 1, 2, 3 ms` 脉冲间隔准确、`0–8 ms` 无饱和或长恢复拖尾，以及 `sham` 无伪迹。
5. **静置 1–2 分钟后启动完整 60 个区组正式采集**：
   ```bash
   python run_formal_rcb.py --enable-hardware
   ```

## 4. 回归测试

```bash
python -m unittest discover -s tests -p "test_rcb_short.py" -v
python -m unittest discover -s tests -v
```

软件模拟测试不替代真实硬件上的 DAC 时序与 `0–8 ms` 原始电压核查；不提交原始 H5、CFG 或实际培养物参数到 Git。
