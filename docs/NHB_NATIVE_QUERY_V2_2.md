# NHB CoverageMap V2.2 正式运行指南

新 Query 使用独立安装目录
`/home/share/lianglifeng/CoverageMap/Scirpt/nf/coverage-map-native-query-v2.2-7263d6e-20261203`。
评分与汇总使用 `7263d6e56945c1886b5ab89bc2608364c5be9802`。
规划入口固定到当前封存 NPZ 可识别的 `d8a815f897ae0a2cb17ae858782cc78172eba94e`，
它为每次新运行记录封存库、默认 release Rust 库和 LP64 OpenBLAS 的身份。

## 启动新任务

在 NHB 执行下列命令。启动脚本先验证发行文件与关键输入，再生成独立运行目录，
将完整命令、工作文件、结果和日志写入该次目录。

```bash
bash /home/share/lianglifeng/CoverageMap/Scirpt/nf/coverage-map-native-query-v2.2-7263d6e-20261203/QUERY_NHB.sh
```

当前入口使用既有 `TP_cram_genome.csv` 的 12,000 条 Query、对应 SQLite
和已封存的 Reference Geometry。正式参数是 1,000 draws、1 bp、matched
高深度目标 5×、每任务 8 CPU、每批 10 条 Query 和 compact 输出。Slurm
只使用 `cpu,tai`，由调度器选择节点。沿用原生 2,048 MiB 工作区与
32,768 MiB scratch 预算，计算节点 scratch 位于 `/disk`。
新任务的 `work/` 和 `results/` 位于共享盘的新目录，已有任务继续使用原运行目录。

需要检查入口和路径时，可以用同一个脚本执行 Nextflow 预览。

```bash
bash /home/share/lianglifeng/CoverageMap/Scirpt/nf/coverage-map-native-query-v2.2-7263d6e-20261203/QUERY_NHB.sh --preview
```

预览运行在该发行目录的独立验证子目录。它检查配置、入口和输入路径。
评分器科学等价性来自原 NHB 验收，封存库兼容性另由发布时的两条元数据计划验证。

## 检查运行状态

启动输出会打印本次的绝对 Run directory。该目录下的 `launch.log`
含完整启动命令，`nextflow.log` 含工作流状态，`results/` 收集结果和审计回执。
同一版本恢复时使用原 launch 目录和原 `work/`，按原启动参数加 `-resume`。
从早期版本切换时直接调用本指南的新任务入口。

安装目录保留 `VERSION.txt`、`RELEASE.sha256`、`CODE.sha256`、
`INPUTS.sha256`、`RUNTIME.sha256`、编译与依赖快照，
以及 `evidence/REPORT.md` 和完整验收表。版本详细说明见
[Native Query Engine V2.2](NATIVE_QUERY_V2_2.md)。
