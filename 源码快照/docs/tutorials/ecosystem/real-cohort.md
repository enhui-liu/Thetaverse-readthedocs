# 示例队列数据链

## 任务目标

以官方示例队列的属级直接读数演示数据读取、测量声明和管线接口。这里不声称完整真实队列复现已经完成。

## 输入声明

分类计数表（tax_count）的 `g__` 叶行，固定属级和直接计数来源。metadata 的 Group 列提供示例分组。文件哈希和工具版本应写入 provenance。

## 最小代码

```python
import thetaverse as tv
from example_data import load_example_counts

X, meta = load_example_counts()
counts = tv.ThetaData(
    X,
    obs=meta[["Group"]],
    entity_type="Sample",
    measurement_type="read_count",
    unit="reads",
    assay_type="taxonomy",
)
```

## 预期软件行为

对象形状、单位、轴序和声明一致。本页只展示示例数据链，不把历史运行、逐字节一致或跨平台复跑写成当前结果。

## 局限与边界

本示例仅 18 样本，聚类或模块估计的稳定性有限。聚类构成与差异属只作管线输出，不做疾病解读。历史运行中曾出现退化或索引错误，但当前仓库未将其作为本次复现结果；具体方法阈值应依据所用手册与参数确定。

## 证据指针

`tests/test_ecosystem_example_data.py` 覆盖示例计数表与 metadata 的对齐、schema 和非法值拒绝；`tests/test_io_anndata.py` 覆盖通用 AnnData/MuData 往返。它们不证明真实队列数值复现。
