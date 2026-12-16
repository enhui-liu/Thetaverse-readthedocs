# BGC 产物摄取 BGC output ingest

## 任务目标

读取区域预测报告，转为带基因组标识与显式坐标的证据行。本页在本地合成输入上演示真实 reader 契约。

## 输入声明

以下示例只在临时目录创建最小合法输入，并调用真实 ThetaVerse reader；它是**本地合成契约示例**，不是真实基因组预测或生物学结果。区域报告使用 `records[].areas` JSON 或 `clusters.tsv`，`genome_id` 必填，`database_version` 可选。

## 最小代码

输入文件由 `TemporaryDirectory` 管理，执行后自动删除；代码不读取本地数据路径。

```python
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd
from IPython.display import display

from thetaverse import bgc

pd.set_option("display.max_columns", None)

with TemporaryDirectory() as tmp:
    root = Path(tmp)
    antismash_path = root / "antismash.json"
    antismash_path.write_text(
        json.dumps(
            {
                "version": "8",
                "records": [
                    {
                        "id": "contig_1",
                        "areas": [
                            {"start": 900, "end": 100, "products": ["NRPS", "terpene"]}
                        ],
                    }
                ],
            }
        ),
        encoding="utf-8",
    )
    gecco_path = root / "clusters.tsv"
    gecco_path.write_text(
        "sequence_id\tcluster_id\tstart\tend\ttype\taverage_p\n"
        "contig_1\tcluster_1\t10\t200\tNRP;Polyketide\t0.95\n",
        encoding="utf-8",
    )

    evidence = bgc.read_antismash(
        antismash_path, genome_id="GCA_000000", database_version="7.0"
    )
    gecco = bgc.read_gecco(gecco_path, genome_id="GCA_000000")
    columns = [
        "genome_id",
        "entity_id",
        "entity_type",
        "feature_id",
        "contig_id",
        "start",
        "end",
        "coordinate_system",
        "tool",
        "tool_version",
        "database_version",
    ]

    print("本地合成契约示例：antiSMASH JSON reader")
    display(evidence[columns])
    print("本地合成契约示例：GECCO TSV reader")
    display(gecco[columns + ["average_p"]])

    assert len(evidence) == 2
    assert evidence["entity_id"].nunique() == 1
    assert evidence["spans_origin"].all()
    assert evidence["coordinate_system"].eq("0-based-half-open").all()
    assert len(gecco) == 2
    assert gecco["entity_id"].nunique() == 1
    assert gecco["average_p"].eq(0.95).all()
    assert gecco["coordinate_system"].eq("GECCO-native").all()
```

## 预期输出

运行后显示 antiSMASH 与 GECCO 两张证据表。核心列为 genome_id、entity_id、entity_type、feature_id、contig_id、start、end，并保留 tool、版本、database_version 和 coordinate_system；JSON reader 为 0-based half-open，跨 origin 区间用 `spans_origin` 标记；TSV reader 保留 native 坐标约定。断言确认多产物区域仍是一个区域多行证据。

## 局限与边界

只摄取不执行，二进制运行不在框架职责内。Protoclusters 与 candidate clusters 不是额外实体。产物类型不推断生物活性。

## 证据指针

tests test_annotation_extensions.py test_native_annotation_formats.py。
