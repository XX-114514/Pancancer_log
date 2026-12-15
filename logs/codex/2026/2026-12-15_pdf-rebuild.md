# 两份 web PDF 重排 · 2026-12-15

承接同日的正文改写（`2026-12-15_press-conference-revision.md`）与主图重绘（`2026-12-15_main-figure-redraw.md`）。两份 PDF 此前停留在 12-14 版本，本次按新正文与新图重排，并把排版代码入库。

## 事实

- 基线：`origin/main` 的 `44823eb8`。改动文件：
  - `scripts/build_preprint_pdf.py`（新增，排版脚本）
  - `assets/publication/six-figures/Atlas-EN-web.pdf`、`Atlas-ZH-web.pdf`（重建）
  - `assets/publication/six-figures/README.md`（新增 PDF 构建说明）
  - `.gitignore`（忽略 `.build-pdf/`）
- **此前没有任何 PDF 源文件入库。** 旧的两份 PDF 是 12-14 由某次会话用 XeLaTeX 生成后直接提交的二进制（`pdfinfo` 显示 Creator 为 LaTeX with hyperref、Producer 为 xdvipdfmx），`.tex` 从未进过仓库。本次把排版过程写成脚本并提交，PDF 自此可复现。
- 脚本把 `README.md` / `README.zh-CN.md` 直接转成 LaTeX 再由 XeLaTeX 排版：标题、正文、小节、图片、图注全部从 Markdown 读取，PDF 不可能与网页正文脱节。脚本只认这两份文件实际使用的 Markdown 子集，遇到不认识的结构直接报错而不是猜。
- 依赖：`xelatex`（TeX Live）、Arial Unicode MS 字体、Pillow。中文不依赖 xeCJK（本机未安装），断行用 XeTeX 原生的 `\XeTeXlinebreaklocale "zh"`——与旧版一致。
- 结果：英文 31 页、中文 30 页（旧版各 34 页）；3.7 MB / 4.0 MB（旧版 2.9 / 3.2 MB）。
- 核对：两份 PDF 的全部小节标题、`<details>` 标题与图注都能在 README 中逐条对上（脚本化比对，缺失 0 条）；两份日志均无 overfull box，无缺字。

## 解读

- 沿用旧版的版面（A4、青色小节标题、页眉 `PAN-CANCER ATLAS / 14 DEC 2026 / Working preprint`、页脚 `Xiong, Wang & Cai / Pan-cancer cell states`、Arial Unicode MS），只把配色换成与重绘主图同一套（ink `#15303F`、teal `#0E8A7D`、body `#2E4552`），使正文与图在同一视觉系统内。
- 六张主图按浮动体排版，并在每个编号小节末尾设浮动屏障，保证每张图留在讨论它的小节内，不会漂到后面几页；扩展数据与补图则随标题就地排版（标题前用 `needspace` 占位，避免标题与图被分页拆开）。
- 嵌入前把图downsample 到主图 1900 px、图版 1400 px 并转 256 色索引 PNG——这正是旧版的做法（`pdfimages -list` 可见旧版同为 1900/1400、index 8 bpc）。不做这一步，两份 PDF 各约 10 MB。
- 网页专用的内容（语言切换、PDF 下载链接、页内导航行、`[↑ Contents]`）在 PDF 中去掉；仓库内相对链接转成 GitHub blob 链接，使 PDF 单独分发时仍可点。
- 页数由 34 降到 31/30，是正文改写后更紧凑加上新版面的结果，不是内容减少——小节与图注逐条核对过。

## 待确认

- **署名日期仍是 2026 年 12 月 14 日**，与 README 一致（README 是唯一事实来源），但 PDF 内容已含 12-15 的改写正文与重绘主图，页眉也随之显示 `14 DEC 2026`。若要改成 12-15，改 README 第 5 行的日期后重跑脚本即可，两份 PDF 的页眉会自动跟随。
- 中文为对齐排版，字间距在个别行偏松——这是不装 xeCJK 时的固有现象，旧版同样如此，未改。
- 扩展数据与补图沿用 `atlas-web-20261214/` 下的旧渲染，字体与重绘的六张主图不同；若要全文统一，需在受控环境重出这些图。
