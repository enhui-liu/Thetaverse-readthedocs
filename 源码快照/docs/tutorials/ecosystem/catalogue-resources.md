# 目录与参考资源 Catalogue and reference resources

## 任务目标

演示如何从本地 gcMeta 格式编目文件读取基因组目录，比较跨生态的 supplied global species cluster 覆盖，并比较指定 profile layer 的功能特征 prevalence。本页输入为本地合成契约示例。

## 输入声明

本页只在临时目录创建最小合法 metadata、FASTA 与 MD5 manifest，并调用真实 ThetaVerse catalogue API；不下载数据，也不把合成输入当作真实资源审计。观察单位是基因组而不是临床样本。`annotation_evidence` 包含 genome_id、entity_id、feature_id，`complete_genomes` 明确哪些基因组完成了该注释层。

## 最小代码

所有输入与 MD5 manifest 都由代码在临时目录中生成，执行后自动删除；输出只用于验证 reader/API 契约。

```python
import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd
from IPython.display import display

from thetaverse import catalogue

pd.set_option("display.max_columns", None)

with TemporaryDirectory() as tmp:
    root = Path(tmp)
    metadata = pd.DataFrame(
        {
            "MAG": ["g1", "g2", "g3", "g4"],
            "Catalogue_group": ["Synthetic contract fixture"] * 4,
            "Catalogue_name": [
                "Acid Habitat",
                "Acid Habitat",
                "Saline-alkaline Habitat",
                "Saline-alkaline Habitat",
            ],
            "Catalogue_OTU_id": ["local1", "local2", "local1", "local2"],
            "Total_OTU_id": ["S1", "S2", "S2", "S3"],
            "GTDB_taxonomy": [
                "d__Bacteria;g__A;s__a",
                "d__Bacteria;g__B;s__b",
                "d__Bacteria;g__B;s__b",
                "d__Archaea;g__C;s__c",
            ],
            "Completeness": ["95", "91", "85", "80"],
            "Contamination": ["0", "1", "2", "3"],
        }
    )
    metadata_path = root / "metadata.tsv"
    metadata.to_csv(metadata_path, sep="\t", index=False)

    fasta = {}
    checksums = []
    for genome in ["g1", "g2"]:
        path = root / f"{genome}.fna"
        path.write_text(">contig_1\nACGTNN\n", encoding="ascii")
        fasta[genome] = path
        checksums.append(f"{hashlib.md5(path.read_bytes()).hexdigest()}  {path.name}")
    md5_path = root / "MD5SUMS"
    md5_path.write_text("\n".join(checksums) + "\n", encoding="ascii")

    annotation_evidence = pd.DataFrame(
        {
            "genome_id": ["g1", "g1", "g2", "g3"],
            "entity_id": ["gene1", "gene2", "gene3", "gene4"],
            "feature_id": ["K00001", "K00002", "K00001", "K00003"],
        }
    )
    cat = catalogue.from_gcmeta(
        metadata_path,
        fasta=fasta,
        md5=md5_path,
        require_checksums=True,
        conflicts="preserve",
        name="local synthetic contract example",
        release="synthetic-fixture",
    )
    cat.add_annotations("ko", annotation_evidence, complete_genomes=cat.genomes.index)
    biome_a, biome_b = "Acid Habitat", "Saline-alkaline Habitat"
    comparison = catalogue.compare_biomes(cat)
    prevalence = catalogue.functional_enrichment(
        cat,
        layer="ko",
        group_a=biome_a,
        group_b=biome_b,
        test=None,
        independent_units=False,
    )

    membership_view = cat.memberships[["genome_id", "catalogue_name"]].merge(
        cat.genomes[["global_species_cluster", "sequence_available"]],
        left_on="genome_id",
        right_index=True,
    )
    print("本地合成契约示例：catalogue membership 与 supplied global clusters")
    display(membership_view)
    print("本地合成契约示例：跨组 cluster 覆盖")
    display(comparison.summary)
    display(comparison.pairwise)
    print("本地合成契约示例：基因组功能特征 prevalence（仅描述）")
    display(prevalence)

    assert len(cat.genomes) == 4
    assert cat.source["verified_sequence_assets"] == 2
    assert cat.source["n_sequence_genomes"] == 2
    assert comparison.shared == ("S2",)
    assert prevalence.pvalue.isna().all()
```

## 预期输出

运行后显示目录成员与 supplied global clusters、跨组 cluster 覆盖、pairwise overlap 和功能特征 prevalence 四张表。`compare_biomes` 不执行新的 ANI 聚类；`functional_enrichment` 比较基因组携带/prevalence，不是 gene-set enrichment。默认 `test=None` 只作描述，Fisher 需要显式独立单位假设。断言确认 MD5 校验、共享 cluster 与未执行统计检验。

## 局限与边界

物种聚类由输入表提供，不隐含新的 ANI 聚类。功能 prevalence 不是基因集富集，也不能直接解释为生物学活性。合成输入只验证 reader/API 契约，不构成真实资源审计或科学发现；真实下载仍应走官方 FASTA metadata MD5 渠道，不做网页抓取。

## 证据指针

`tests/test_gcmeta_catalogue.py`，`examples/gcmeta_extremes.py`。
