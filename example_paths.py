"""默认目录相对于本文件。可在这里集中修改，也可以在命令行逐次指定路径。"""
from pathlib import Path

ROOT = Path(__file__).resolve().parent
# 输入示例。每景一个子目录，边界文件需有坐标系及配套的 .shx、.dbf、.prj。
RAW = ROOT / "data" / "raw"
BOUNDARY = ROOT / "data" / "boundary" / "henan.shp"

# 上一步的输出直接作为下一步的输入。更改某个目录时，所有脚本共用新值。
RESULTS = ROOT / "outputs"
PROCESSED = RESULTS / "processed"
MOSAICS = RESULTS / "mosaics"
NDVI = RESULTS / "ndvi"
REPORT = RESULTS / "reports" / "reflectance.xlsx"
TRIALS = RESULTS / "experiments"
