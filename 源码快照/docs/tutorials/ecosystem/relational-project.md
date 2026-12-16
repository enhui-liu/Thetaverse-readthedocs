# 项目关系往返 Relational project roundtrip

## 任务目标

演示 MuThetaData 的实体、关系、证据与来源图随 H5MU 保存与恢复；在合成项目上验证只添加 assay 数据不会改写项目关系。

## 输入声明

本页使用现有测试中的 archived assembly 最小结构构造**本地合成契约示例**，在临时目录写入并回读 H5MU。它不是 S2 构造项目，也不代表真实科学证据。MuThetaData 含关系存储，assay 层可自由进出生态，项目层保留在 ThetaVerse。

## 最小代码

项目、assay 与 H5MU 文件只存在于当前单元的临时目录中，执行后自动删除；断言覆盖三张关系表、来源图和语义检查。

```python
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd
from IPython.display import display
from pandas.testing import assert_frame_equal

import thetaverse as tv

pd.set_option("display.max_columns", None)

with TemporaryDirectory() as tmp:
    root = Path(tmp)
    project = tv.integrate.build_project(
        "contract_demo",
        assemblies=pd.DataFrame(
            {
                "assembly_id": ["assembly_1"],
                "strategy": ["archived"],
                "bin_status": ["not_assessed"],
            }
        ),
        contigs=pd.DataFrame(
            {"contig_id": ["contig_1"], "assembly_id": ["assembly_1"], "length": [100]}
        ),
        genes=pd.DataFrame(
            {
                "gene_id": ["gene_1"],
                "contig_id": ["contig_1"],
                "assembly_id": ["assembly_1"],
                "start": [0],
                "end": [9],
                "strand": ["+"],
                "coordinate_system": ["0-based-half-open"],
            }
        ),
        mags=pd.DataFrame({"genome_id": ["mag_1"], "assembly_id": ["assembly_1"]}),
        membership=pd.DataFrame(
            {"contig_id": ["contig_1"], "genome_id": ["mag_1"], "assembly_id": ["assembly_1"]}
        ),
        annotations={
            "function": pd.DataFrame(
                {
                    "gene_id": ["gene_1"],
                    "assembly_id": ["assembly_1"],
                    "feature_id": ["K00001"],
                }
            )
        },
        annotation_contexts={
            "function": {
                "database": "fixture",
                "database_version": "v1",
                "source_tool": "fixture",
                "tool_version": "v1",
                "parameter_hash": "a" * 64,
                "input_hash": "b" * 64,
                "output_hash": "c" * 64,
                "assay_status": "performed",
                "feature_type": "FunctionConcept",
            }
        },
        name="local synthetic contract example",
    )
    mag_id = tv.integrate.canonical_id(
        "contract_demo", "MAG", "mag_1", scope="assembly_1"
    )
    assay = tv.ThetaData(
        pd.DataFrame(
            [[1.0, 0.0]],
            index=pd.Index([mag_id], name="genome_id"),
            columns=["K00001", "K00002"],
        ),
        obs=pd.DataFrame(index=pd.Index([mag_id], name="genome_id")),
        entity_type="MAG",
        measurement_type="gene_count",
        unit="gene_copies",
        assay_type="function",
    )

    before = [
        store.table.copy(deep=True)
        for store in [project.entities, project.relations, project.evidence]
    ]
    project.add_tdata("function", assay)
    for store, frame in zip([project.entities, project.relations, project.evidence], before):
        assert_frame_equal(store.table, frame)

    path = root / "project.h5mu"
    tv.io.write_h5mu(project, path)
    restored = tv.io.read_h5mu(path)
    roundtrip_rows = []
    for name in ("entities", "relations", "evidence"):
        original = getattr(project, name).table
        observed = getattr(restored, name).table
        assert_frame_equal(
            observed.where(observed.notna(), None),
            original.where(original.notna(), None),
        )
        roundtrip_rows.append({"object": name, "rows": len(original), "equal": True})

    assert restored.provenance_graph.to_dict() == project.provenance_graph.to_dict()
    assert restored.validate_semantics().issues == []
    assert restored["function"].X.equals(assay.X)

    entity_counts = (
        project.entities.table["entity_type"]
        .value_counts()
        .rename_axis("entity_type")
        .reset_index(name="count")
    )
    relation_view = restored.relations.table[
        ["source_type", "relation_type", "target_type", "relation_status"]
    ]
    print("本地合成契约示例：关系项目实体与 H5MU 往返")
    display(entity_counts)
    display(pd.DataFrame(roundtrip_rows))
    display(relation_view)
    display(restored["function"].X.rename_axis("genome_id"))
```

## 预期输出

运行后显示实体类型计数、三张关系表的往返检查、关系类型表和恢复后的 assay。本地合成契约示例产生 5 个实体、4 个关系和 4 条证据；恢复后实体表、关系表、证据表逐格一致，来源图字典一致，语义检查无问题。

## 局限与边界

该示例只验证序列化契约，不是 S2 构建项目或科学证据。外部删样本或特征后直接回读会被拒，应先在 MuThetaData 上 subset 或 merge。object 列的 None 与 NaN 表示经 JSON 归一，缺失仍是缺失。单 assay 的 H5AD 不含父项目，开放 bundle 仍是完整项目格式。

## 证据指针

`tests/test_io_interop.py` 和 `tests/test_io_anndata.py` 覆盖关系快照、项目往返和故障原子性。
