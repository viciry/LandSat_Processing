"""使用同一期红光、近红外和研究区掩膜计算 NDVI。示例参数为 --year 2024 --season 05_06。"""
import argparse
import csv
import hashlib
import math
from concurrent.futures import ThreadPoolExecutor, as_completed
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import rasterio as rio
from rasterio.windows import Window

from example_paths import MOSAICS, NDVI

from regions import add_period_args, periods, prefix as period_prefix

NODATA = -9999.0
TILE = 1024


def paths(year, season, mosaics=MOSAICS, output=NDVI, region="Henan"):
    """优先使用镶嵌脚本生成的标准文件名，兼容 2024 年旧版前缀。"""
    season = season.replace("-", "_")
    period = period_prefix(region, year, season)
    folder = mosaics / period
    prefix = period
    if region == "Henan" and year == 2024 and not (folder / f"{period}_red.tif").exists():
        prefix = f"HN_2024_{season.replace('_', '-')}_Landsat"
    inputs = [folder / f"{prefix}_{band}.tif" for band in ("red", "nir08", "province_mask")]
    target = output / str(year) / f"{region}_Landsat_NDVI_{year}_{season}.tif"
    return inputs, target


def expected_coverage(red_path, season):
    """优先核对本期覆盖率表。旧成果缺表时，从有效观测次数独立统计。"""
    folder = red_path.parent
    path = folder / f"{folder.name}_coverage.csv"
    if path.is_file():
        with path.open(encoding="utf-8-sig", newline="") as stream:
            row, = [r for r in csv.DictReader(stream) if r["season"] == season.replace("_", "-")]
        return int(row["province_pixels"]), int(row["valid_pixels"])

    count_path = folder / red_path.name.replace("_red.tif", "_valid_count.tif")
    province = observed = 0
    with rio.open(count_path) as counts, rio.open(red_path) as red:
        if layout(counts) != layout(red) or counts.count != 1 or counts.nodata != 65535:
            raise ValueError(f"Unexpected valid_count grid or encoding: {count_path}")
        for window in windows(counts):
            values = counts.read(1, window=window)
            inside = values != 65535
            province += int(inside.sum())
            observed += int((inside & (values > 0)).sum())
    return province, observed


def windows(ds):
    """逐块读取，最右和最下的窗口按影像剩余尺寸缩小。"""
    for y in range(0, ds.height, TILE):
        for x in range(0, ds.width, TILE):
            yield Window(x, y, min(TILE, ds.width-x), min(TILE, ds.height-y))


def layout(ds):
    """比较坐标系、像元位置和栅格尺寸，避免错位相减。"""
    return ds.crs, ds.transform, ds.shape


def verify(path, reference, expected, inputs):
    """回读全部块核对摘要及像元数，每个有值的块再抽一个像元独立复算。"""
    digest = hashlib.sha256()
    valid = outside = checked = 0
    with rio.open(path) as ds:
        if (layout(ds) != layout(reference) or ds.count != 1 or
                ds.nodata != NODATA or ds.dtypes != ("float32",) or ds.descriptions != ("NDVI",)):
            raise ValueError(f"Unexpected NDVI metadata: {path}")
        tags = ds.tags()
        for window in windows(ds):
            data = ds.read(1, window=window)
            digest.update(data.tobytes())
            mask = data != NODATA
            if not np.isfinite(data).all():
                raise ValueError(f"Non-finite NDVI: {path}")
            valid += int(mask.sum())
            outside += int((mask & (np.abs(data) > 1)).sum())
            if mask.any():
                y, x = np.unravel_index(mask.argmax(), mask.shape)
                sample = Window(window.col_off+x, window.row_off+y, 1, 1)
                red, nir, province = (float(b.read(1, window=sample)[0, 0]) for b in inputs)
                if province != 1 or not math.isclose(float(data[y, x]), (nir-red)/(nir+red),
                                                     rel_tol=1e-6, abs_tol=1e-7):
                    raise ValueError(f"Sample mismatch: {path} at {sample}")
                checked += 1
        if (digest.hexdigest() != tags["pixel_sha256"] or valid != int(tags["valid_pixels"]) or
                outside != int(tags["outside_unit_range"]) or
                valid + int(tags["zero_denominator"]) != expected[1] or
                int(tags["province_pixels"]) != expected[0] or (valid > 0 and not checked)):
            raise ValueError(f"NDVI verification failed: {path}")
        return valid, outside, int(tags["zero_denominator"]), checked


def process(year, season, mosaics=MOSAICS, output_dir=NDVI, region="Henan"):
    """计算一期 NDVI，先写入临时目录，回读验证后再保存。"""
    paths_in, target = paths(year, season, mosaics, output_dir, region)
    expected = expected_coverage(paths_in[0], season)
    if not expected[1]:
        raise ValueError(f"{target.name}: 研究区内没有有效观测，无法计算 NDVI")
    with ExitStack() as stack:
        inputs = [stack.enter_context(rio.open(p)) for p in paths_in]
        red, nir, province = inputs
        if (red.crs is None or not red.crs.is_projected or not all(math.isfinite(r) and r > 0 for r in red.res) or
                any(layout(ds) != layout(red) or ds.count != 1 for ds in inputs) or
                any(ds.nodata != NODATA or ds.dtypes != ("float32",) for ds in (red, nir))):
            raise ValueError(f"Input grid or encoding mismatch: {target.name}")
        if target.exists():
            return target, verify(target, red, expected, inputs)
        target.parent.mkdir(parents=True, exist_ok=True)
        profile = dict(driver="GTiff", width=red.width, height=red.height, transform=red.transform,
                       crs=red.crs, count=1, dtype="float32", nodata=NODATA, tiled=True,
                       blockxsize=512, blockysize=512, compress="deflate", predictor=3, zlevel=4)
        digest = hashlib.sha256()
        province_pixels = valid = zero = outside = negative = 0
        with TemporaryDirectory(prefix=".ndvi_", dir=target.parent) as tmp:
            stage = Path(tmp) / target.name
            with rio.open(stage, "w", **profile) as output:
                output.set_band_description(1, "NDVI")
                for window in windows(red):
                    r = red.read(1, window=window).astype("float64")
                    n = nir.read(1, window=window).astype("float64")
                    inside = province.read(1, window=window) == 1
                    joint = inside & np.isfinite(r) & np.isfinite(n) & (r != NODATA) & (n != NODATA)
                    # 区外、任一波段缺测或分母为零时保留 NoData，分母为零单独计数。
                    denominator = n + r
                    mask = joint & (denominator != 0)
                    data = np.full(r.shape, NODATA, dtype="float32")
                    np.divide(n-r, denominator, out=data, where=mask)
                    if not np.array_equal(data != NODATA, mask) or not np.isfinite(data).all():
                        raise ValueError(f"Invalid NDVI values: {target.name}")
                    # 负反射率可使比值超出 [-1, 1]，记录异常数量，不截断数值。
                    abnormal = mask & (np.abs(data) > 1)
                    province_pixels += int(inside.sum())
                    zero += int((joint & ~mask).sum())
                    valid += int(mask.sum())
                    outside += int(abnormal.sum())
                    negative += int((abnormal & ((r < 0) | (n < 0))).sum())
                    digest.update(data.tobytes())
                    output.write(data, 1, window=window)
                if (province_pixels, valid+zero) != expected or outside != negative:
                    raise ValueError(f"Input coverage or out-of-range checks failed: {target.name}")
                output.update_tags(year=str(year), season=season, red_source=paths_in[0].name,
                                   nir_source=paths_in[1].name, formula="(NIR-Red)/(NIR+Red)",
                                   province_pixels=str(province_pixels), valid_pixels=str(valid),
                                   zero_denominator=str(zero), outside_unit_range=str(outside),
                                   negative_input_outliers=str(negative), pixel_sha256=digest.hexdigest())
            stats = verify(stage, red, expected, inputs)
            stage.rename(target)
        return target, stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=MOSAICS, help="各期镶嵌目录的上级目录")
    parser.add_argument("--output", type=Path, default=NDVI, help="按年份保存 NDVI 的根目录")
    add_period_args(parser)
    parser.add_argument("--workers", type=int, default=2, choices=range(1, 5))
    args = parser.parse_args()
    requested = [(y, s.replace("-", "_")) for y, s in periods(parser, args)]
    with rio.Env(GDAL_CACHEMAX=256*1024**2), ThreadPoolExecutor(max_workers=args.workers) as pool:
        jobs = [pool.submit(process, *period, args.input, args.output, args.region) for period in requested]
        for i, job in enumerate(as_completed(jobs), 1):
            target, (valid, outside, zero, checked) = job.result()
            print(f"{i}/{len(jobs)} {target.name} valid={valid} outside={outside} "
                  f"zero={zero} checked={checked} bytes={target.stat().st_size}", flush=True)
    # 只验证本次请求的地区与时段，允许同一根目录下并存多个地区。
    expected = [paths(*p, args.input, args.output, args.region)[1] for p in requested]
    if not all(path.is_file() and path.stat().st_size for path in expected):
        raise ValueError("Incomplete NDVI file inventory")
    print(f"{args.region}: verified {len(expected)} rasters")


if __name__ == "__main__":
    main()
