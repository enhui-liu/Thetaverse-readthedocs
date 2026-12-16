# dev 真实证据边界审计

日期 2026-12-05。范围是当前本地 `dev` 工作树，基于 `bede78f`。本轮没有提交、推送、打 tag、发布 package index、部署网站或修改 DNS。

## 判断

上一轮把兼容性、bundle 协议和 tutorial 做扎实了，但证据结构仍然偏向软件合同。继续增加 synthetic notebook 只会让页面更完整，不会缩小与真实 Workflow B 的距离。因此本轮停止扩张 tutorial 数量，只做三件事。

第一，把 Windows 全套回归的原生退出码捕获下来，避免把 shell 的 127 误当成 pytest 失败码，并修复非 ASCII checkout 下的测试 stub 编码。

第二，把 P1a preflight 改成真正的 fail-closed，并明确 P1a 不等于完整 Workflow B。工具、数据库、container digest、输入 checksum 或独立 baseline 任一缺失时，真实 pilot 保持 blocked。

第三，把已有的 archived public genome projection 做成可执行 walkthrough，同时把 local projection hash、recorded-only native hash、archived Assembly 关系和数据许可状态分开记录。

## Windows 全套回归

第一次原始退出码捕获结果为 `3221226505`，十六进制为 `0xC0000409`。这是 Windows 的 fail-fast 异常，不是 pytest 的标准断言失败码。日志在首个 matplotlib 绘图测试附近停止，没有 failure summary。

`tests/test_compat_anndata.py::test_pl_downstream_accepts_anndata` 在独立进程中通过。该结果只能说明孤立测试可通过，不能证明全套回归通过，也不能把原生异常归因于某一个科学函数。

使用 CI 等价的 Agg 后端和线程设置重跑后，全套回归完成，结果为 `3833 passed、18 failed、22 skipped、19 deselected`。18 个失败都来自 Windows `.bat` stub 启动失败或两则依赖该 stub 的 E4 trust 测试。日志显示 GBK 字节被按 UTF-8 解码。根因是测试 launcher 用 UTF-8 写入包含中文 checkout 路径的 `.bat`，cmd 没有先切换 code page。已有 CoverM helper 使用 `@chcp 65001`，因此没有失败。

本轮把同样的 code-page 前缀应用到 16 个测试文件的 18 处 Windows launcher，没有修改科学实现或测试断言。相关 16 个文件复跑结果为 `353 passed、6 skipped`。第三次全套回归结果为 `3856 passed、1 failed、22 skipped、19 deselected`。唯一失败是 05 notebook 被生成器重写后缺少嵌入输出。notebook 已用 inline backend 原地执行，六本 MAG notebook 的 canonical output 与文件 inventory 全部通过。最终全套回归结果为 `3857 passed、22 skipped、19 deselected`，原始返回码为 0。第一次原生 fail-fast 的确切模块仍未定位，不把 stub 修复写成该原生异常的根因修复。

CI 已改为通过 Python subprocess 调用 pytest，并打印原生返回码与十六进制值。这样后续 Windows 原生故障不会再被 shell 归一化成 127。当前没有可用的 Linux distribution 或 container runtime，因此 Linux 全套回归仍未关闭。

## P1a 与 Workflow B

P1a 是 reduced MAG smoke profile，覆盖 fastp、MEGAHIT、MetaBAT 2、CheckM2、dRep、CoverM、GTDB-Tk、Prodigal 和 GUNC，以及 GTDB-Tk、CheckM2 和 GUNC 数据库。它用于检查固定输入下的工具调用与输出合同，不承担完整 workflow 或生物学验证。

当前 reference B importer 仍是 per-sample。multi-sample coassembly 只有 profile 标签，没有完整执行实现。完整 Workflow B 还需要 host removal、mapping、assembly QC、alternative binners、refinement 和 annotation 依赖。preflight 把这些依赖列为 `not_inventoried`，没有把标签当成实现。

2026-12-05 的 real-environment inventory 为 blocked。九种工具和三个数据库均未发现，container digest 未记录，仓库内也没有真实 paired-end FASTQ。WSL 注册项存在，但虚拟磁盘缺失，无法启动。Docker、Podman、Singularity 和 Apptainer 均不可用。本轮没有安装系统组件，没有下载大型数据库，也没有运行 stub 后写成真实 pilot。

审计发现原 preflight 仍可被 `--no-probe`、空数据库文件、重复输入和全零 digest 组合成 ready。本轮把 ready 条件收紧为 executed tool probes、非空数据库、非 placeholder digest、至少两个不同且非空的输入 checksum。`--no-probe` 只能 inventory-only。数据库结构、数据库版本和 read-pair 或 sample pairing 仍明确标为未验证。输出路径与输入路径碰撞也在写入前拒绝。

真实 pilot 协议要求 direct CLI、ThetaVerse adapter 和 independent baseline 在相同输入、参数、版本与数据库上运行。wrapper fidelity 与 tool accuracy 分开评估。缺工具、数据库、container digest、input checksum 或 baseline 时保持 blocked。非零退出、输出畸形、checksum 不符或未声明的 normalization 记为该 profile failed。

可行的 provisioning 路线是使用可维护的 Linux x86_64 VM 或 Linux CI runner，在固定 container digest 下挂载已校验的输入与数据库。当前 Windows 本机没有完整 Linux 文件系统，直接修复 WSL 注册项或继续安装大型生信工具都不能替代真实环境验证。本轮因此没有修改系统组件。

## Archived public genome case

第六本 MAG notebook 使用 `GCA_016722045.1` 的历史注释投影。它验证 35 个 contig、140 个 CAZyme-associated gene loci 和 458 个 passing domain hit 的本地投影 checksum，并保留 archived hit identity。

该案例只验证 annotation re-import、gene–contig–archived-assembly–function relation、self-contained bundle reload 和 provenance topology round-trip。它不是 real workflow pilot，不验证 assembly、binning、abundance、dbCAN database identity、annotation accuracy 或 enzyme activity。

notebook 没有构造 Sample 或 MAG 实体。它构造一个 `strategy="archived"` 的 Assembly，并用 `contains` 关系连接 contig。`membership_scope=whole_assembly_projection` 与 `bin_status=not_assessed` 保存在 Assembly metadata 中。项目没有 `binned_into` 关系，因此 whole-assembly scope 不会被误写成 inferred binning。

native genome、GFF、proteins、domain hits 和 database 不在仓库内，因此只能记录 historical native hash，不能在本地重新验证。run manifest 把本地验证的 35、140、458 与 recorded-only 的 4856 genes 分开。数据许可状态为 unresolved，redistribution status 为 not cleared。公开可访问不等于可再分发。

## Tutorial 与文档

前五本 notebook 继续使用同一套 synthetic fixture universe。第六本单独标记为 archived public annotation case。MAG hub、tutorial index、task map、install、runbook、examples、interop、README 和 website 都区分这三种证据状态。

synthetic teaching data、archived public annotation case、real workflow pilot、biological validation 和 external usability 不再混写。E4、E5、E9 继续保持 open。

end-to-end notebook 已拆成 project construction、axis binding、statistical tables、manifest、export 和 reload cell，避免一个巨型 cell 同时承担建模、断言和导出。

## 自我锐评

本轮最大的改进不是新增页面，而是拒绝把 software contract 继续写成真实证据。P1a preflight 更严格后仍然 blocked，这是正确结果，不是交付失败。public case 更具体后也暴露了 native files、database、完整命令和 data license 的缺口，这些缺口必须保留。

当前仍有关键问题没有关闭。Windows 全套回归已在修复测试 stub 与 notebook 输出后通过，但第一次原生 fail-fast 的确切模块仍未定位。Linux 与 container 路径不可用。真实 P1a 没有运行。public case 不能重新执行 native annotation，也不能证明注释准确性。E9 没有外部参与者证据。

因此本轮交付只能定位为 dev preliminary 的软件合同、证据边界和可复现协议交付，不能定位为真实 MAG workflow 验证或生物学验证。
