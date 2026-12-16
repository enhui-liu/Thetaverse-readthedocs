# dev 证据闭合与兼容性修订

日期 2026-12-05。范围是当前本地 `dev` 工作树，基于 `bede78f`。本轮没有提交、推送、打 tag、发布 package index、部署网站或修改 DNS。

后续 public case 模型修订、preflight ready gate 加固和 Windows 全套回归诊断见 [dev 真实证据边界审计](dev-real-evidence-audit-2026-12-05.md)。本记录保留上一轮的判断与验证结果。

## 判断

上一轮把 tutorial、bundle 和红色网站做得更完整，但也暴露出新的问题。strict reader 改变了旧调用方行为，bundle 的 artifact 模式只有布尔开关，MIMAG path reader 仍丢失 marker，P1a preflight 的工具和数据库盘点不完整，tutorial 则出现了固定图数和重复叙述。

本轮不再增加功能面，转而关闭兼容性、协议和证据边界缺口。真实 P1a 仍然 blocked，因此没有把协议完善写成真实工作流完成。

## 兼容性修订

### 旧 ANI alias 保留历史行为

`assign_shared_unique_genomes` 保留旧默认 `min_gene_frac=0.3`、headerless DataFrame 支持和 AF 作为 gene fraction 的历史 fallback，同时发出 `DeprecationWarning` 与 `FutureWarning`。严格的 `screen_ani_hits` 不继承这个 fallback。

### quality filter 的 path 与 DataFrame 行为一致

`filter_mags_by_quality(path)` 不再先 canonicalize 再过滤，而是保留原表列并尊重显式列名。额外 metadata 不再丢失，path 与 DataFrame 可以返回一致 schema。

### reader 提供显式兼容模式

`read_mag_quality(strict=False)` 与 `read_ani_table(strict=False)` 保留旧容错行为并发出未来移除警告。新工作流默认 strict。chunked quality reader 明确 streaming 非原子，合法前缀可能先于后续错误产出。

### CoverM long 表恢复 legacy 默认

未传 `method` 时，long 表保留历史 value-header priority 和 duplicate summing。显式 `method` 默认拒绝重复行，可通过 `duplicate_policy="sum"` 显式恢复。wide 与 long 的 Relative Abundance 单位统一为 percent。

### ANI schema 保持稳定

`read_ani_table` 默认仍返回精确 `ANI_COLUMNS`。显式 `af` 与 `gene_frac` 通过 `include_fractions=True` 保留，`screen_ani_hits(path)` 内部开启该选项。headerless 超过五列时要求表头，不再静默丢列。

## Bundle 协议

新增显式 `bundle_mode`。

- `metadata-only` 不复制 artifact payload，artifact path 只是 redacted label，不是可移植引用。
- `self-contained` 将 payload 复制到 `artifacts/`，复制前验证已有 integrity record，复制后复算 payload integrity，reader 再次验证。
- manifest 新增 `bundle_mode`、`ro_crate` 和 `artifact_payload_integrity`。
- 旧 manifest 缺 `bundle_mode` 时按 `artifact_payloads` 是否非空推断。
- self-contained 要求 artifact 与 payload 集合一致、路径唯一且位于 `artifacts/` 下。
- 原绝对路径在覆盖前进入 loss report 和 local provenance sidecar。
- RO-Crate 在 self-contained 模式下增加 artifact `hasPart` 节点与 checksum，但不声称已是 Workflow Run RO-Crate。

目录 artifact checksum 改为长度前缀与逐文件 digest 的无歧义 v2 framing。旧记录仍可按 historical framing 验证。

## MIMAG path reader

新增 public `read_mimag_quality`。canonical `read_mag_quality` 合同不变，新 reader 保留识别的 5S、16S、23S rRNA、tRNA count 和 strain heterogeneity 列。缺 marker 仍为 missing，显式列名不存在会报错，CheckM `bin_stats_ext` 的 marker key 不被猜测。

`summarize_mimag_quality(path)` 改走该 reader。完整 marker 文件可以得到 pass，缺 marker 文件仍为 insufficient_evidence。

## P1a 与真实案例

P1a preflight 增加 GUNC 工具与数据库、CheckM2 `CHECKM2DB`、dRep help probe、数据库非空目录检查、container digest 和 input checksum。2026-12-05 最终 preflight 仍为 blocked，九种工具和三个数据库均未发现，container digest 未记录。

archived public MAG 案例 `GCA_016722045.1` 已单独登记验证边界。35 个 contig、140 个 gene loci 和 458 个 domain hit 的投影 hash 与 source record 一致。该案例只证明 annotation re-import、relation 和 provenance round-trip，不证明 assembly、binning、abundance、工具准确性或酶活性。数据许可仍需单独确认。

## Tutorial 收敛

- 修正 start-here 实体关系图，使其与 `contains`、`located_on`、`binned_into` 等真实 relation 一致。
- start-here 实际验证 fixture hash，不再只展示 hash。
- 删除 fixture 行数、workflow、phylum count、relation path、relation count、end-to-end quality/taxonomy、abundance heatmap 和 bundle inventory 等重复或 inventory 图。
- 删除 notebook 开头的 Step/Decision/Output checklist，保留一个分析问题。
- ANI screen 明确限制到 retained MAG，并写入 manifest。
- end-to-end 输入 hash 包含 fixture manifest。
- 新增 real-data runbook，串联 synthetic、archived public annotation 和 planned real workflow 三种状态。
- root tutorial 同步 CoverM long 默认行为与 percent 单位。

## 验证

最终组合目标回归 545 passed、1 skipped、19 deselected。文档契约 210 passed、19 deselected。nbmake 5 passed，archived public MAG notebook 1 passed。canonical output 与文件 inventory 全部一致。严格 Sphinx build 无 warning，website build 成功，runbook 与网站在移动端无横向溢出，axe-core 扫描均为 0 violations。

Windows 全套非 slow 回归两次在约 4% 处异常退出，退出码 127，没有测试失败明细；单独运行退出点附近的测试通过。当前没有可用 Linux distribution 或 container runtime，因此 Linux 完整回归仍未关闭。

## 自我锐评

本轮修复了真实存在的兼容性和协议缺陷，但没有获得真实 MAG 工作流证据。preflight 更加完整，反而更清楚地说明环境不具备 pilot 条件。

tutorial 删图后更专注，但 end-to-end 仍有巨型 code cell，后续应拆分机械断言而不增加叙述。bundle 模式协议已经可测试，但 metadata-only 的 artifact path 仍只是标签，不能误用为外部引用。

下一轮只有在固定真实输入、工具链、数据库和 container digest 之后才应进入 P1a。若环境仍不可用，应保留 blocked，不继续用 synthetic 成功替代真实证据。
