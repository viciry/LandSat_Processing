# Landsat Processing

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

以河南省为例，将 Landsat 5、7、8、9 Collection 2 Level-2 地表反射率产品按季镶嵌，输出 30 米反射率和 NDVI。默认时段为 1994–2024 年的 5–6 月和 9–10 月。仓库不包含影像或行政边界。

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

- 将河南省边界放在 `data/boundary/henan.shp`，保留配套文件和坐标系。若存在 adcode 字段，脚本只选取 410000。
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

## 运行一期

以下命令假设已准备上述示例景和河南省边界。先检查文件，再处理该景并生成当季结果。镶嵌会纳入预处理目录中该期所有匹配景。

```bash
python landsat_preprocess.py --dry-run
python landsat_preprocess.py --scene LC08_L2SP_122037_20240908_02_T1
python henan_landsat_mosaic.py --year 2024 --season 09-10
python henan_landsat_ndvi.py --year 2024 --season 09_10
python export_reflectance_report.py
```

镶嵌参数用连字符，NDVI 参数用下划线。全量运行前请备齐各期数据。省级网格即使只有一景也覆盖整个省界外框，运行前请检查磁盘空间。输入或参数改变时请使用新的输出目录，以免跳过已有结果。

## 结果与限制

- `outputs/processed` 按景保存四波段。使用 QA_PIXEL 和 QA_RADSAT 筛选，反射率为 DN × 0.0000275 − 0.2。
- `outputs/mosaics` 按期保存四波段及来源、观测次数、省界掩膜和统计表。按 300 米抽样有效比例排序，在 30 米网格上以最近邻对齐。每个位置取第一景四波段共同有效的观测。不同位置可能来自不同日期，农作物物候变化可能造成接缝。
- `outputs/ndvi` 按年保存 NDVI，使用默认 EPSG:6933 网格。计算式为 (近红外 − 红光) / (近红外 + 红光)。省外、无有效观测或分母为零时记为 −9999。缺少覆盖率 CSV 时使用 valid_count 核对。
- `outputs/reports/reflectance.xlsx` 仅统计 Landsat 8/9 L2SP T1。有效占比以单景矩形范围为分母，与省内有效覆盖率口径不同。
- `experiments/cloud_edge_trial.py` 是独立试验，依赖同一期的 sources 和 coverage 两份 CSV 及原始数据。只对缺测位置尝试放宽云边缘筛选，保留云和云影剔除规则。新增像元需人工复核。

## 许可证

本项目代码和文档采用 [MIT 许可证](LICENSE)。自行准备的影像和边界数据遵循各自的数据使用条款。
