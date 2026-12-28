# Landsat Processing

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**单景预处理、研究区镶嵌裁剪和 NDVI 计算均支持自定义地区。** 本项目以河南省为例，演示如何从单景预处理进一步完成分季镶嵌、边界裁剪和 30 米 NDVI 计算。仓库不包含影像或行政边界。

## 其他地区如何使用

**只做预处理时，无需行政边界，也无需修改代码。** `landsat_preprocess.py` 支持 Landsat 5、7、8、9 Collection 2 Level-2 地表反射率产品（L2SP 或 L2SR，T1 或 T2）。脚本按传感器应用质量掩膜和反射率转换，保留各景原有的坐标系与像元网格。河南示例的默认年份和月份不适用于这一步。

安装环境后，按下文的命名规则整理目标地区的影像，用以下命令先检查文件，再批量处理。将示例目录替换为自己的路径。

```bash
python landsat_preprocess.py --input data/my_region/raw --output outputs/my_region/processed --dry-run
python landsat_preprocess.py --input data/my_region/raw --output outputs/my_region/processed
```

### 自定义地区的镶嵌与 NDVI

以下示例假设已有 2025 年 4–6 月的预处理数据，以及仅包含目标区域的多边形文件。脚本保留原有的 `henan_` 文件名以兼容已有命令。无需修改 Python 源码。

```bash
python henan_landsat_mosaic.py --region MyRegion --boundary data/boundary/my_region.gpkg --input outputs/my_region/processed --year 2025 --season 04-06
python henan_landsat_ndvi.py --region MyRegion --year 2025 --season 04-06
```

示例镶嵌结果保存在 `outputs/mosaics/MyRegion_Landsat_2025_04_06/`，NDVI 保存在 `outputs/ndvi/2025/MyRegion_Landsat_NDVI_2025_04_06.tif`。如果改变镶嵌的 `--output`，请将同一目录作为 NDVI 的 `--input`。

| 设置 | 用法 |
|---|---|
| 地区名 | 两步使用相同的 `--region`。可使用中文、字母、数字、下划线和连字符。地区名只决定命名，实际空间范围取决于边界。 |
| 边界 | 镶嵌时同时指定 `--region` 和 `--boundary`。自定义文件默认合并全部多边形，即使存在 adcode 字段。若只取某一地区，可追加 `--filter-field NAME --filter-value MyRegion`，字段值按文本精确匹配。 |
| 年份 | 两步均可使用 `--year 2025` 或 `--start-year 2020 --end-year 2025`。省略年份时采用河南示例的 1994–2024 年。 |
| 月份 | `--season 07` 表示单月，输出后缀为 `07_07`。可重复指定多个窗口，例如 `--season 04-06 --season 11-02`。跨年按起始年命名，2025 年的 11–02 窗口包括 2026 年 1、2 月。省略时采用 5–6 月和 9–10 月。 |
| 投影及像元大小 | 镶嵌默认使用 EPSG:6933、30 米。可指定适合研究区的米制投影和像元边长，如 `--crs EPSG:32650 --resolution 30`。NDVI 继承镶嵌网格，红光、近红外和掩膜必须对齐。更小的像元不会增加源影像的真实细节。 |

沿用历史字段名 `province_mask` 和 `province_pixels`，分别表示当前研究区的掩膜和像元总数。研究区可以是省、市、县、流域或自定义多边形。大范围或跨日期变更线的区域应先分区检查投影、范围和磁盘开销。

## 安装

克隆仓库并创建独立的 Conda 环境。已有本地副本时，直接在仓库根目录执行最后两行。

```bash
git clone https://github.com/viciry/LandSat_Processing.git
cd LandSat_Processing
conda env create -f environment.yml
conda activate landsat-processing
```

## 准备数据

默认路径集中在 `example_paths.py`，相对于该文件解析。命令行传入的相对路径以当前工作目录为准。

- 仅在运行河南省镶嵌示例时，需将省界放在 `data/boundary/henan.shp`，保留配套文件和坐标系。
- 在 `data/raw/` 下每景建一个目录。示例景号为 `LC08_L2SP_122037_20240908_02_T1`。目录名和文件名前缀均用此类简化景号，不含产品处理日。
- 每景需要六个单波段 UInt16 GeoTIFF。比如红光文件名为 `LC08_L2SP_122037_20240908_02_T1_red.tif`。标准产品文件需要先按下表整理命名。请使用未应用比例因子和偏移量的原始整数值。

| 文件后缀 | Landsat 5/7 | Landsat 8/9 |
|---|---|---|
| _red.tif | SR_B3 | SR_B4 |
| _nir08.tif | SR_B4 | SR_B5 |
| _swir16.tif | SR_B5 | SR_B6 |
| _swir22.tif | SR_B7 | SR_B7 |
| _qa_pixel.tif | QA_PIXEL | QA_PIXEL |
| _qa_radsat.tif | QA_RADSAT | QA_RADSAT |

## 河南省示例

以下命令假设已准备上述示例景和河南省边界。先检查文件，再处理该景并生成当季结果。镶嵌会纳入预处理目录中该期所有匹配景。

```bash
python landsat_preprocess.py --dry-run
python landsat_preprocess.py --scene LC08_L2SP_122037_20240908_02_T1
python henan_landsat_mosaic.py --year 2024 --season 09-10
python henan_landsat_ndvi.py --year 2024 --season 09_10
python export_reflectance_report.py
```

不指定地区与边界时使用河南示例。示例边界有 adcode 字段时仅选取 410000。两步都接受连字符或下划线。全量运行前请备齐各期数据。即使只有一景也会按整个研究区外框建立网格，运行前请检查磁盘空间。输入或参数改变时请使用新的输出目录，以免跳过已有结果。

## 结果与限制

- `outputs/processed` 按景保存四波段。使用 QA_PIXEL 和 QA_RADSAT 筛选，反射率为 DN × 0.0000275 − 0.2。
- `outputs/mosaics` 按期保存四波段及来源、观测次数、研究区掩膜和统计表。通常以目标像元边长的 10 倍抽样，按有效比例排序，在目标网格上以最近邻对齐。每个位置取第一景四波段共同有效的观测。不同位置可能来自不同日期，农作物物候变化可能造成接缝。
- `outputs/ndvi` 按年保存 NDVI，沿用输入镶嵌网格。计算式为 (近红外 − 红光) / (近红外 + 红光)。区外、无有效观测或分母为零时记为 −9999。缺少覆盖率 CSV 时使用 valid_count 核对。
- `outputs/reports/reflectance.xlsx` 仅统计 Landsat 8/9 L2SP T1。有效占比以单景矩形范围为分母，与区内有效覆盖率口径不同。
- `experiments/cloud_edge_trial.py` 是仅用于河南示例的独立试验，依赖同一期的 sources 和 coverage 两份 CSV 及原始数据。只对缺测位置尝试放宽云边缘筛选，保留云和云影剔除规则。新增像元需人工复核。

## 使用注意事项

### 运行前

1. **先检查输入。** 同景六个文件的坐标系、行列数和像元位置必须一致。不要对已转换的反射率再次缩放。简化景号前请检查重名，尤其是同一景的不同处理版本。
2. **先跑一期。** `--dry-run` 主要检查文件清单，不能保证每个栅格块都可读。正式运行后检查 `outputs/processed/logs/processing_log.csv` 中的缺源文件和失败记录。批量镶嵌要求每个指定时段都有输入。
3. **注意磁盘空间。** 预处理默认保留 10 GiB，镶嵌默认保留 10 GB。NDVI 和报表没有相同的自动停止机制。更换输入或筛选规则时，请为后续各步指定新的输出目录，避免复用旧结果或覆盖报表。
4. **避免混用结果。** 不同地区请使用不同名称。重跑时，已有镶嵌若边界记录缺失、边界不同或网格不一致，程序会停止。旧版镶嵌仍可直接用于 NDVI。替换源景后请另选新的镶嵌和 NDVI 输出目录。

### 如何判断结果是否可靠

| 现象 | 建议检查 |
|---|---|
| 图上有空白 | 先看 `province_mask`。区内 `valid_count = 0` 表示该期没有四波段共同有效的观测，区外编码为 65535。云、云影、饱和以及源景覆盖不足都可能造成空缺。请勿将缺测值当作 NDVI 为零。 |
| 出现规则条带 | [USGS 的 Landsat 7 说明](https://www.usgs.gov/landsat-missions/landsat-7)记录了 2003 年 5 月 31 日扫描行校正器故障。此后的影像可能有条带缺口，缺少其他有效观测时，镶嵌仍会保留这些空缺。 |
| 相邻地区 NDVI 突变 | 将 `source_index` 的正整数编号与同一期 `*_sources.csv` 对照，查看实际成像日。两个月内可能跨越收割或播种，日期差异也会造成色差。每个像元四波段同源，全省成像日期可能不同。 |
| 覆盖率很高 | 覆盖率只反映区内有值的比例。结合 `valid_count` 查看可用观测次数，并抽查云边缘和接缝。脚本按整景抽样覆盖率排序，未逐像元评估薄云或优先选择最接近某一天的影像。 |
| NDVI 超出常见范围 | 脚本保留有效负反射率。检查红光、近红外及其和是否接近零，并查看 NDVI 文件的 `outside_unit_range` 标签。分母恰好为零时写入缺测值。 |

建议保留每期的来源清单和覆盖率表，以便复核。当前流程使用合成小样本做过联调，未对所有年份和传感器做完整回归测试。

### 数据管理

请将原始影像、预处理结果、镶嵌图、NDVI、边界和统计表保存在本地。仓库默认只跟踪指定的代码、配置和文档。提交前用 `git diff --cached --stat` 核对清单，不要强制添加数据文件。

## 本地测试

在已激活的环境中运行 `python -m unittest test_regions`。测试在临时目录生成模拟数据，验证自定义区域筛选、跨年选择、网格继承及 NDVI 数值，不需要下载卫星影像。

## 许可证

本项目代码和文档采用 [MIT 许可证](LICENSE)。自行准备的影像和边界数据遵循各自的数据使用条款。
