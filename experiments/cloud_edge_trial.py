"""可选试验，放宽云边缘筛选。仍排除云和云影，新增像元可能受云污染，需独立复核。"""
import argparse
import csv
import math
import shutil
import sys
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import rasterio as rio
from rasterio.enums import Resampling
from rasterio.vrt import WarpedVRT
from rasterio.warp import transform_bounds
from rasterio.windows import Window, bounds as window_bounds

PROJECT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT))
from landsat_preprocess import BANDS, NODATA, OFFSET, QA_RULES, SCALE

from example_paths import RAW, MOSAICS, TRIALS

EDGE = 1 << 1
TILE = 1024


def read_csv(path):
    """读取本期镶嵌产生的源景清单或覆盖率表。"""
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def reader(stack, source, grid, fill):
    """按原镶嵌网格最近邻读取，避免改变 QA 位值。"""
    return stack.enter_context(WarpedVRT(
        source, **grid, resampling=Resampling.nearest, nodata=fill,
        tolerance=0.01, warp_mem_limit=32,
    ))


def trial(stage, period, raw, mosaics):
    """仅尝试补齐省内空缺，记录新增像元来源和覆盖率变化。"""
    PERIOD = period
    BASE = mosaics / period
    PREFIX = f"{period}_cloudedge_trial"
    sources = read_csv(BASE / f"{PERIOD}_sources.csv")
    coverage, = read_csv(BASE / f"{PERIOD}_coverage.csv")
    with ExitStack() as stack:
        original = [stack.enter_context(rio.open(BASE / f"{PERIOD}_{b}.tif")) for b in BANDS]
        reference = original[0]
        index = stack.enter_context(rio.open(BASE / f"{PERIOD}_source_index.tif"))
        count = stack.enter_context(rio.open(BASE / f"{PERIOD}_valid_count.tif"))
        width, height = reference.width, reference.height
        grid = dict(crs=reference.crs, transform=reference.transform, width=width, height=height)
        records = []
        for source in sorted(sources, key=lambda s: int(s["source_index"])):
            name = source["scene_id"]
            src = {b: stack.enter_context(rio.open(raw / name / f"{name}_{b}.tif"))
                   for b in ("qa_pixel", "qa_radsat", *BANDS)}
            ref = src["qa_pixel"]
            if any((a.crs, a.transform, a.shape, a.dtypes) !=
                   (ref.crs, ref.transform, ref.shape, ("uint16",)) for a in src.values()):
                raise ValueError(f"Unexpected raw grid or encoding: {name}")
            rules = QA_RULES[name[:4]]
            # 仅放宽 QA_PIXEL 第 1 位，其他拒绝条件保持不变。
            reject = rules[0] & ~EDGE
            saturation = (1 << rules[1]) | sum(1 << bit for bit in rules[2].values())
            bounds = transform_bounds(ref.crs, reference.crs, *ref.bounds, densify_pts=41)
            quality = [reader(stack, src["qa_pixel"], grid, 1),
                       reader(stack, src["qa_radsat"], grid, 65535)]
            bands = [reader(stack, src[b], grid, 0) for b in BANDS]
            records.append((int(source["source_index"]), name, bounds, reject, saturation, quality, bands))

        profile = dict(**grid, driver="GTiff", count=1, tiled=True, blockxsize=256,
                       blockysize=256, compress="deflate", BIGTIFF="IF_SAFER")
        outputs = [stack.enter_context(rio.open(
            stage / f"{PREFIX}_{band}.tif", "w", **profile, dtype="float32", nodata=NODATA,
            predictor=3)) for band in BANDS]
        fill_source = stack.enter_context(rio.open(
            stage / f"{PREFIX}_fill_source.tif", "w", **profile, dtype="uint16", nodata=0,
            predictor=2))
        fill_source.set_band_description(1, "Source index of newly filled pixels")
        for band, output in zip(BANDS, outputs):
            output.set_band_description(1, band)
            output.update_tags(test="Original gaps only; relax QA_PIXEL bit 1", original_period=PERIOD)

        selected = np.zeros(len(records) + 1, dtype=np.int64)
        original_count = province_pixels = 0
        for row in range(0, height, TILE):
            for col in range(0, width, TILE):
                window = Window(col, row, min(TILE, width-col), min(TILE, height-row))
                qa_count = count.read(1, window=window)
                ids = index.read(1, window=window)
                # 只补省内观测次数为零的像元，省外编码 65535 不参与。
                gap = qa_count == 0
                province_pixels += np.count_nonzero(qa_count != 65535)
                original_count += np.count_nonzero(ids)
                if np.any((ids > 0) != ((qa_count > 0) & (qa_count != 65535))):
                    raise ValueError("Original source index disagrees with valid count")
                values = [band.read(1, window=window) for band in original]
                if any(np.any((band != NODATA) != (ids > 0)) for band in values):
                    raise ValueError("Original reflectance mask disagrees with source index")
                added = np.zeros(ids.shape, dtype=np.uint16)
                left, bottom, right, top = window_bounds(window, reference.transform)
                for source_id, _, bounds, reject, sat_mask, (qa, sat), bands in records:
                    if not gap.any():
                        break
                    if bounds[0] >= right or bounds[1] >= top or bounds[2] <= left or bounds[3] <= bottom:
                        continue
                    pixel = qa.read(1, window=window, masked=True)
                    allowed = gap & ~np.ma.getmaskarray(pixel) & ((pixel.data & EDGE) != 0)
                    allowed &= (pixel.data & reject) == 0
                    if not allowed.any():
                        continue
                    saturation = sat.read(1, window=window, masked=True)
                    allowed &= ~np.ma.getmaskarray(saturation) & ((saturation.data & sat_mask) == 0)
                    if not allowed.any():
                        continue
                    raw_values = [band.read(1, window=window, masked=True) for band in bands]
                    for data in raw_values:
                        allowed &= ~np.ma.getmaskarray(data) & (data.data != 0)
                    if not allowed.any():
                        continue
                    for old, data in zip(values, raw_values):
                        old[allowed] = data.data[allowed].astype(np.float32) * SCALE + OFFSET
                    selected[source_id] += np.count_nonzero(allowed)
                    added[allowed] = source_id
                    gap[allowed] = False
                for output, data in zip(outputs, values):
                    output.write(data, 1, window=window)
                fill_source.write(added, 1, window=window)
            print(f"Rows {min(row + TILE, height)}/{height}; added {int(selected.sum())}", flush=True)

    if (province_pixels, original_count) != (int(coverage["province_pixels"]), int(coverage["valid_pixels"])):
        raise ValueError("Original coverage counts did not reconcile")
    added_count = int(selected.sum())
    new_count = original_count + added_count
    summary = dict(
        province_pixels=int(province_pixels), original_valid=int(original_count),
        added_pixels=added_count, trial_valid=int(new_count), remaining_gap=int(province_pixels-new_count),
        original_coverage_pct=100*original_count/province_pixels,
        trial_coverage_pct=100*new_count/province_pixels,
        increase_pp=100*added_count/province_pixels,
    )
    with (stage / f"{PREFIX}_coverage.csv").open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(summary))
        writer.writeheader()
        writer.writerow(summary)
    with (stage / f"{PREFIX}_sources.csv").open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("source_index", "scene_id", "added_pixels"))
        for source_id, name, *_ in records:
            writer.writerow((source_id, name, int(selected[source_id])))
    print(summary, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--year", type=int, default=2012)
    parser.add_argument("--season", choices=("05_06", "09_10"), default="05_06")
    parser.add_argument("--raw", type=Path, default=RAW)
    parser.add_argument("--mosaics", type=Path, default=MOSAICS)
    parser.add_argument("--output", type=Path, default=TRIALS, help="试验结果根目录")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    period = f"Henan_Landsat_{args.year}_{args.season}"
    OUTPUT = args.output / f"{period}_CloudEdge_Trial"
    if shutil.disk_usage(OUTPUT.parent).free < 8_000_000_000:
        raise RuntimeError("Insufficient working space on the trial output drive")
    if OUTPUT.exists():
        raise FileExistsError(OUTPUT)
    with TemporaryDirectory(prefix=".Henan_cloud_edge_", dir=OUTPUT.parent) as temp:
        stage = Path(temp) / OUTPUT.name
        stage.mkdir()
        with rio.Env(GDAL_CACHEMAX=256 * 1024 * 1024):
            trial(stage, period, args.raw, args.mosaics)
        stage.rename(OUTPUT)
