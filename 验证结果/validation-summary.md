# 验证汇总

本包内容等于提交 e554757（已推送到 yuan），相对基线 fb2aec6 共 9 个文件。产物由 docs/_scripts/build_delivery_verification.py 生成，两次严格 Sphinx 构建写入临时目录并在退出时删除，证据目录内不含 _build 或 jupyter_execute。下列数字全部在 2026-12-16 的复核中重新取得，未沿用上一轮记录。

严格构建
- docs exit 0，advanced tutorials exit 0，零警告
- 见 strict-docs-build.log、strict-tutorials-build.log 与 strict-build.json

导航与静态审计（针对交付内 网站构建）
- 审计页面 561，全部可达，孤儿 0
- 侧栏最大链接 6，导航序列唯一，issues 0
- static audit 检查本地链接与资源 46315 个，issue 0，θ 字符残留 0

五个分区首页的子页入口（正文链接，构建产物内实测）
- Getting started 子页入口由 4/4 变为 4/4（补齐标题区骨架）
- Tutorials 子页入口由 20/21 变为 21/21
- How-to guides 子页入口由 19/23 变为 23/23
- API reference 子页入口由 24/24 变为 24/24（补齐分组标题）
- Development 子页入口由 2/29 变为 29/29
- Overview 的 5 个子页里 3 个不在正文，判定为设计如此，由常驻侧栏与顶栏可达

测试
- 导航契约与文档契约 311 passed, 19 deselected in 71.82s (0:01:11)，含本轮新增五条守卫
- 守卫突变检查五条全部命中，见 guard-mutation-check.txt
- 品牌与能力测试 1422 passed in 16.02s
- ruff check 通过

改动清单（相对基线）
- docs/_static/custom.css       |   6 ++
-  docs/api/index.md             | 102 ++++++++++++++++++--------------
-  docs/developer/index.md       |  66 +++++++++++++++++++++
-  docs/get_started/index.md     |  10 +++-
-  docs/index.md                 |  22 +++----
-  docs/tutorials/index.md       |  17 ++++--
-  docs/usage/index.md           |   6 +-
-  tests/test_docs.py            |   4 +-
-  tests/test_site_navigation.py | 134 ++++++++++++++++++++++++++++++++++++++++++
-  9 files changed, 300 insertions(+), 67 deletions(-)

补丁可重建性
- 在 fb2aec6 的干净 worktree 上 git apply 通过，9 个文件与工作区逐字节一致

浏览器实测
- 宽度 1280x800
  - 六个页面可见 H1 均为 1 个，横向溢出 0
  - Development 第一个入口块在 645 像素处（改前正文没有入口），分组卡片两列五张，卡内套卡 0
  - Getting started 第一个入口块在 478 像素处（改前 279）
  - API reference 第一个入口块在 597 像素处（改前 950）
  - Tutorials 第一个入口块在 663 像素处（改前 788）
  - How-to guides 614 像素处，Overview 806 像素处（两页本轮未动位置）
  - 移位后的状态段仍在页面上，Tutorials 在 1192 像素处、API 在 3274 像素处，带 2.4px 的警示色左边框
- 宽度 768x1024
  - Development 入口块 587 像素，分组卡片两列；Getting started 420，API 539，Tutorials 606，How-to 527，Overview 807；横向溢出 0
- 宽度 320x800
  - Development 入口块 813 像素，分组卡片单列；Getting started 586，API 761，Tutorials 816，How-to 699，Overview 778；横向溢出 0

无障碍
- axe 对六个首页 0 违规
- color-contrast 在标题区渐变背景上为 incomplete，手工按渐变两端颜色计算，标题 14.8，导语 11.28，栏目标签 9.74，分组卡片文字最低 8.63，未计为 axe 通过
- 暗色主题未测

锁定文件
- README 与三份框架图哈希全部匹配

教程运行结果
- notebook 57 本，问题 0，全部含已执行输出

未通过或不适用
- 本次未重跑任何 notebook、未改科学语义与单位轴序；已提交为 e554757 并推到 yuan，未打 tag、未发布 package index、未部署网站、未改 DNS
- 安全扫描钩子的完整审计未完成，不宣称项目安全
