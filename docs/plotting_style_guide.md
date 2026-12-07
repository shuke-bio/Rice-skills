# 期刊风格绘图与配色选择

> 适用于 v3.15.0 及以后。目标：不再落回 ggplot2/matplotlib 默认灰底与默认色轮。
>
> 说明：这里定义的是**出版社/期刊的技术规格**（尺寸、字体、线宽、面板标签、导出格式），不是模仿某篇论文的视觉风格；同一期刊不同文章的风格也不同。主题和规格只能解决“版式底线”，多面板布局、统计标注、图注仍需按具体数据调整，不能承诺“一键自动发表级”。

## 1. 为什么之前会“回到默认”

- R 脚本虽然 `source()` 了 `plot_theme.R`，但不少脚本没有显式 `+ theme_nature()`；
- Python 部分绘图脚本没有调用 `setup_nature_style()`；
- 旧调色板偏低饱和，且默认分类色仍可能使用 ggplot2 的 hue 色轮。

现在 `plot_theme.R` 在被 source 时会把 `theme_nature()` 设为 ggplot2 默认主题，并把默认离散色设为当前期刊/图型配色；Python 脚本需调用一次 `setup_nature_style()`（新增/修改的绘图脚本已接入）。

## 2. 三种选色方式

### A. 直接使用期刊预设（最快）

```bash
# 查看所有风格、图型、色板
python scripts/utils/palette_picker.py --list

# 火山图：Nature 风格 + 火山图语义色
python scripts/utils/palette_picker.py --plot-type volcano

# 热图：Cell 风格 + 红蓝发散色
python scripts/utils/palette_picker.py --style PC --plot-type heatmap

# 指定色板
python scripts/utils/palette_picker.py --plot-type pca --preset okabe_ito
```

写入 `config/user_palette.json` 后，R/Python 主题自动读取，不需要改脚本。

### B. 弹窗逐色选择（本地桌面）

```bash
python scripts/utils/palette_picker.py --plot-type volcano --interactive
```

会打开 Tkinter 窗口，每个色块点击后弹出系统取色器；保存后写入
`config/user_palette.json`。无图形界面的服务器请用 A 或 C。

### C. 从参考图提取配色（不复制原图）

```bash
python scripts/utils/palette_picker.py --from-image ref.png --n 6
```

对**你自己提供**的参考图做中位切分量化，提取主色；只提取颜色，不复制图形、
文字或版式。这样可借鉴某篇论文的配色，而不涉及版权图复制。

## 3. 色板目录：8 套内置 + 276 套第三方 + 133 张连续色图

`config/plot_presets.json` 里的 8 套是**内置默认**，便于快速选择。完整仓库还带：

- `third_party/colors`：229 套顶刊/社区分类色（MIT）
- `third_party/ltc`：32 套自然风分类色（MIT）
- `third_party/ggpubfigs`：15 套色盲友好分类色（MIT）
- `third_party/colormaps`：133 张连续色图（CMasher BSD-3-Clause + colorcet CC BY 4.0）

为避免市场包超过 3 MB，市场版只带 `config/palette_catalog.json` 这个**紧凑索引**（276 + 133，保留名称/来源/许可证/代表色）；完整定义仍在完整版的 `third_party/`。

```bash
python scripts/utils/palette_picker.py --list          # 显示 276 / 133 数量与示例键
python scripts/utils/palette_picker.py --preset colors__nameless__1
python scripts/utils/palette_picker.py --preset ggpubfigs__bright_seven__1
python scripts/utils/palette_picker.py --preset cmasher__amber
```

## 4. 期刊与图型预设

| 风格 | 适用 |
|---|---|
| `NG` | Nature Genetics / Nature Portfolio：89/183 mm，5–7 pt，Arial/Helvetica，panel a/b/c |
| `NC` | Nature Communications：同 Nature Portfolio 规格 |
| `PBJ` | Plant Biotechnology Journal（Wiley）：80/169 mm，8 pt，panel A/B/C |
| `PC` | The Plant Cell（ASPB）：88/180 mm，8 pt |
| `NP` | New Phytologist（Wiley）：80/169 mm，8 pt |
| `JIPB` | Journal of Integrative Plant Biology（Wiley）：80/169 mm，8 pt |
| `TPJ` | The Plant Journal（Wiley）：80/169 mm，8 pt |
| `PCE` | Plant, Cell & Environment（Wiley）：80/169 mm，8 pt |
| `PP` | Plant Physiology（ASPB）：88/180 mm，8 pt |

| 图型 | 默认配色 |
|---|---|
| `volcano` | 蓝（下调）/ 灰（不显著）/ 红（上调） |
| `manhattan` | 深蓝/浅蓝交替 + 橙色 highlight |
| `heatmap` | 红-白-蓝发散；连续值用蓝序列 |
| `enrichment` | 红-白-蓝发散 |
| `pca` / `umap` | NPG / Okabe-Ito 分类色 |
| `box` / `bar` / `line` / `scatter` | NPG 分类色 |
| `spatial` | viridis 连续色 |

## 5. 在脚本中使用

R：

```r
source("scripts/utils/plot_theme.R")
# 默认已应用 theme_nature()；如需指定风格/图型：
p + theme_nature(style = "PC") + scale_fill_nature(plot_type = "bar")
```

Python：

```python
from plot_theme import setup_nature_style, nature_palette
setup_nature_style(style="NG", plot_type="volcano")
```

## 6. 环境变量（不改文件）

```bash
export RICE_PLOT_STYLE=PC            # 期刊规格
export RICE_PLOT_TYPE=heatmap        # 图型
export RICE_PLOT_PRESET=ggpubfigs__bright_seven__1   # 目录色板/色图键
export RICE_USER_PALETTE=/path/user_palette.json
export RICE_PLOT_PRESETS=/path/plot_presets.json
export RICE_PALETTE_CATALOG=/path/palette_catalog.json
```

`RICE_PLOT_PRESET` 会直接改变所有使用主题的 R/Python 图的分类色；已用 `config/user_palette.json` 时，显式 preset 优先。

## 7. 关于“自动检索文献图并仿制”

不实现自动抓取/复制文献图：多数图受版权保护，且自动仿制容易产生错误版式。
本仓库提供两条合规路径：

1. 期刊规格预设（NG/NC/PBJ/PC/NP/JIPB/TPJ/PCE/PP）；
2. 用户提供参考图，仅提取配色（`--from-image`），不复制图形内容。

如果后续需要“按图注/期刊自动推荐风格”，可以基于 DOI 元数据做规则推荐，但不下载或复刻原图。

## 8. 推荐检查清单

- 矢量 PDF/SVG 优先；位图 ≥300 dpi；
- 字体统一 Arial/Helvetica，最小 7 pt；
- 分类色 ≤6 种，颜色 + 形状/线型双编码；
- 热图不用 jet/rainbow，用 viridis 或红蓝发散；
- 同一变量全文同色；
- 坐标轴单位、样本数、误差棒定义、检验方法写进图注。
