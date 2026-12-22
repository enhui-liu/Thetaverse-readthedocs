# ThetaVerse 文档网站

本包是 ThetaVerse 文档网站的一版完整工程，可直接查看，也可直接在此基础上修改。

## 直接查看

用浏览器打开 `website/dist/index.html` 即可浏览整站。若浏览器对本地文件加载个别资源有限制，可在本目录运行 `python -m http.server 8000`，再访问 `http://127.0.0.1:8000/website/dist/`。

## 目录结构

- `docs/` 主文档树，含首页、安装指南、示例数据集、Feature coverage、教程、API 参考、发布说明、开发者指南与社区页面。
- 带代码的页面是同名 notebook，`.ipynb` 保存执行结果，`.md` 是可读伴生文件（构建时排除）。
- `tutorials/` 是仓库根的教程集合，构建时并入文档树的 `tutorials/advanced`。
- `website/build.py` 把两棵树合并成一次严格 Sphinx 构建，输出到 `website/dist`。
- `src/` 是 thetaverse 包本体。
- `docs/_static/custom.css` 定义配色、字号与排版；`docs/_templates` 与 `docs/conf.py` 定义页面外壳与导航。

## 改内容

在 `docs/` 或 `tutorials/` 下修改 `.md` 或 notebook 正文。改过带代码的页面后，用 `python docs/_scripts/notebook_pages.py sync` 重新生成并执行同名 notebook，再用 `check` 确认两者一致。

## 改排版

字号、行高、标题阶梯、代码块与阅读宽度都在 `docs/_static/custom.css` 顶部的 `--tv-*` 令牌与正文规则里。教程集合通过构建钩子把同一份样式复制为 `shared.css`，改一处两边同步生效。

## 重新构建

先装依赖 `pip install -e ".[docs,full,test]"`，再运行 `python website/build.py`。构建为严格模式，任何 Sphinx 警告都会失败。测试用 `pytest tests/test_docs.py`。

## 说明

`README.md` 与框架图是锁定资产，未获授权不要改动。包元数据 `0.4.0` 仍未发布，未打标签、未部署。
