"""将 Landsat 5/7/8/9 Collection 2 Level-2 原始整数值转换为地表反射率。

输入示例为 data/raw/<景号>/<景号>_red.tif，同目录还需其他波段和两个 QA 文件。
先运行 python landsat_preprocess.py --dry-run 检查文件是否齐全。"""

import argparse
import csv
import re
import shutil
import sys
from collections import Counter
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import rasterio
from tqdm import tqdm

from example_paths import RAW, PROCESSED

BANDS = ("red", "nir08", "swir16", "swir22")
QUALITY = ("qa_pixel", "qa_radsat")
NODATA = -9999.0
SCALE = np.float32(0.0000275)
OFFSET = np.float32(-0.2)
# 本项目使用简化景号，日期只含成像日，不含产品处理日。
PRODUCT_ID = re.compile(r"(LT05|LE07|LC08|LC09)_L2S[PR]_\d{6}_\d{8}_02_T[12]")
# 每组规则依次为 QA_PIXEL 拒绝掩码、QA_RADSAT 公共位和各波段饱和位，位号从 0 起算。
# QA_PIXEL: fill, dilated cloud, cloud, shadow, snow; bit 2 is cirrus on L8/9.
# QA_RADSAT: dropped pixel (bit 9) on L5/7; terrain occlusion (bit 11) on L8/9.
TM_ETM = (0b111011, 9, dict(zip(BANDS, (2, 3, 4, 6))))
OLI = (0b111111, 11, dict(zip(BANDS, (3, 4, 5, 6))))
QA_RULES = {"LT05": TM_ETM, "LE07": TM_ETM, "LC08": OLI, "LC09": OLI}


def scene_paths(scene, directory, bands, grouped=False):
    """按景号和波段拼接文件名。读取已有结果时兼容按波段分目录的旧布局。"""
    paths = {}
    for band in bands:
        filename = f"{scene.name}_{band}.tif"
        path = directory / scene.name / filename if grouped else directory / filename
        if grouped and not path.exists():
            legacy = directory / band / filename
            if legacy.is_file():
                path = legacy
        paths[band] = path
    return paths


def raster_grid(dataset):
    """返回逐像元运算必须一致的坐标系、行列数和仿射变换。"""
    return dataset.crs, dataset.shape, dataset.transform


def plan_scene(scene, output, bands, overwrite=False):
    """检查已有波段的格式和网格，列出待处理波段及缺失的源文件。"""
    outputs = scene_paths(scene, output, bands, grouped=True)
    pending = []
    for band, path in outputs.items():
        if overwrite or not path.exists():
            pending.append(band)
            continue
        with rasterio.open(path) as ds:
            if ds.count != 1 or ds.crs is None or ds.dtypes[0] != "float32" or ds.nodata != NODATA:
                raise ValueError(f"已有结果格式异常，请核查后再重算: {path}")
            original = scene_paths(scene, scene, (band,))[band]
            if original.is_file():
                with rasterio.open(original) as src:
                    if raster_grid(ds) != raster_grid(src):
                        raise ValueError(f"已有结果与输入网格不一致: {path}")
    if not pending:
        return "已跳过", [], "所需波段结果齐全"
    required = scene_paths(scene, scene, (*bands, *QUALITY))
    missing = [p.name for p in required.values() if not p.is_file()]
    if missing:
        return "缺源文件", [], ", ".join(missing)
    return "待处理", pending, ""


def process_scene(scene, output, bands, overwrite=False):
    """整景分块处理，所有波段写完并关闭后再逐个移入结果目录。"""
    match = PRODUCT_ID.fullmatch(scene.name)
    if not match:
        raise ValueError(f"不支持的产品编号: {scene.name}")
    sensor = match.group(1)
    pixel_bits, common_sat_bit, band_bits = QA_RULES[sensor]
    paths = scene_paths(scene, scene, (*bands, *QUALITY))
    outputs = scene_paths(scene, output, bands, grouped=True)
    for p in outputs.values():
        p.parent.mkdir(parents=True, exist_ok=True)
        if p.exists() and not overwrite:
            raise FileExistsError(f"结果已存在: {p}")

    with TemporaryDirectory(prefix=".scene-", dir=output) as staging:
        temp = {band: Path(staging) / p.name for band, p in outputs.items()}
        with ExitStack() as stack:
            sources = {k: stack.enter_context(rasterio.open(p)) for k, p in paths.items()}
            ref = sources["qa_pixel"]
            if ref.crs is None:
                raise ValueError("影像缺少坐标系")
            for key, src in sources.items():
                if src.count != 1 or raster_grid(src) != raster_grid(ref):
                    raise ValueError(f"{key} 的波段数、尺寸、投影或像元位置不一致")
                if key in bands and (src.dtypes[0], src.scales[0], src.offsets[0]) != ("uint16", 1.0, 0.0):
                    raise ValueError(f"{key} 不是预期的未缩放 uint16 数据")
                if key in QUALITY and src.dtypes[0] != "uint16":
                    raise ValueError(f"{key} 不是预期的 uint16 质量波段")

            writers = {}
            for band in bands:
                profile = sources[band].profile.copy()
                profile.update(driver="GTiff", dtype="float32", nodata=NODATA, count=1,
                               compress="deflate", predictor=3, tiled=True,
                               blockxsize=256, blockysize=256, BIGTIFF="IF_SAFER")
                dst = stack.enter_context(rasterio.open(temp[band], "w", **profile))
                dst.update_tags(description="Landsat C2 L2 surface reflectance; QA masked",
                                scale_applied="0.0000275", offset_applied="-0.2",
                                satellite=sensor, source_scene=scene.name)
                writers[band] = dst

            pixel_src, sat_src = (sources[key] for key in QUALITY)
            for _, window in ref.block_windows(1):
                qa = pixel_src.read(1, window=window)
                sat = sat_src.read(1, window=window)
                # 云、云边缘、云影、雪和填充值等影响全部波段，水体标记本身不剔除。
                common_bad = ((qa & pixel_bits) != 0) | ((sat & (1 << common_sat_bit)) != 0)
                common_bad |= pixel_src.read_masks(1, window=window) == 0
                common_bad |= sat_src.read_masks(1, window=window) == 0
                for band in bands:
                    src = sources[band]
                    raw = src.read(1, window=window)
                    # 饱和按当前波段判断，四波段共同有效性留到镶嵌时检查。
                    bad = common_bad | ((sat & (1 << band_bits[band])) != 0)
                    bad |= (raw == 0) | (src.read_masks(1, window=window) == 0)
                    # 只对未缩放 DN 应用一次比例因子和偏移量，保留有效的负反射率。
                    result = raw.astype("float32") * SCALE + OFFSET
                    result[bad] = NODATA
                    writers[band].write(result, 1, window=window)

        for band in bands:
            if overwrite:
                temp[band].replace(outputs[band])
            else:
                # Windows rename fails if another run already published this file.
                temp[band].rename(outputs[band])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=RAW, help="原始数据目录")
    parser.add_argument("--output", type=Path, default=PROCESSED, help="输出目录")
    parser.add_argument("--scene", help="仅处理指定产品编号")
    parser.add_argument("--bands", nargs="+", choices=BANDS, default=BANDS, help="默认四个波段")
    parser.add_argument("--overwrite", action="store_true", help="明确要求覆盖已有结果时使用")
    parser.add_argument("--dry-run", action="store_true", help="仅盘点，不写结果或日志")
    parser.add_argument("--min-free-gib", type=float, default=10.0, help="剩余磁盘空间下限，默认 10 GiB")
    args = parser.parse_args()
    if not args.input.is_dir():
        parser.error(f"输入目录不存在: {args.input}")
    if not 0 <= args.min_free_gib < float("inf"):
        parser.error("--min-free-gib 必须是有限的非负数")
    bands = tuple(dict.fromkeys(args.bands))
    scenes = sorted(p for p in args.input.iterdir()
                    if p.is_dir() and PRODUCT_ID.fullmatch(p.name) and (not args.scene or p.name == args.scene))
    if not scenes:
        parser.error("未找到符合条件的 Landsat 5/7/8/9 Collection 2 Level-2 场景")

    tallies = Counter()
    with ExitStack() as stack:
        writer = stream = None
        if not args.dry_run:
            logs = args.output / "logs"
            logs.mkdir(parents=True, exist_ok=True)
            stream = stack.enter_context((logs / "processing_log.csv").open("a", encoding="utf-8-sig", newline=""))
            writer = csv.writer(stream)
            if stream.tell() == 0:
                writer.writerow(["scene", "bands", "status", "message"])

        for scene in tqdm(scenes, desc="盘点场景" if args.dry_run else "处理场景", unit="景"):
            pending = []
            try:
                status, pending, message = plan_scene(scene, args.output, bands, args.overwrite)
            except Exception as exc:
                status, message = "失败", str(exc)
            if status == "待处理" and not args.dry_run:
                if shutil.disk_usage(args.output).free < args.min_free_gib * 1024**3:
                    status, message = "空间不足", f"剩余空间低于 {args.min_free_gib:g} GiB，释放空间后可续跑"
                else:
                    try:
                        process_scene(scene, args.output, pending, args.overwrite)
                        status = "成功"
                    except Exception as exc:
                        status, message = "失败", str(exc)
            tallies[status] += 1
            if writer is not None:
                writer.writerow([scene.name, ",".join(pending or bands), status, message])
                stream.flush()
            if status in {"缺源文件", "失败", "空间不足"}:
                tqdm.write(f"{status} {scene.name}: {message}")
            if status == "空间不足":
                break

    order = ("待处理", "成功", "已跳过", "缺源文件", "失败", "空间不足")
    print(f"总场景 {len(scenes)}；" + "；".join(f"{key} {tallies[key]}" for key in order if tallies[key]))
    return int(any(tallies[key] for key in ("失败", "空间不足")))


if __name__ == "__main__":
    sys.exit(main())
