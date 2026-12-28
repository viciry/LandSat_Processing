"""按自定义研究区、年份和月份镶嵌四波段，默认使用河南示例。"""
import argparse
import csv
import hashlib
import math
import shutil
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryDirectory

import geopandas as gpd
import numpy as np
import rasterio as rio
from rasterio.enums import Resampling
from rasterio.features import geometry_mask
from rasterio.transform import from_origin
from rasterio.vrt import WarpedVRT
from rasterio.warp import transform as transform_coordinates, transform_bounds
from rasterio.windows import Window, bounds as window_bounds, transform as window_transform

from regions import add_period_args, periods, months, prefix as period_prefix
from example_paths import PROCESSED, BOUNDARY, MOSAICS

BANDS = ("red", "nir08", "swir16", "swir22")
SENSORS = ("LT05_", "LE07_", "LC08_", "LC09_")
NODATA = -9999.0
TILE = 1024
DEFAULT_MIN_FREE_GB = 10
# Leave room for the GDAL cache and the next tile's writes before checking again.
WRITE_HEADROOM_BYTES = 512 * 1024**2


class DiskSpaceStop(RuntimeError):
    pass


def check_output_space(output, min_free_bytes, write_headroom=WRITE_HEADROOM_BYTES):
    """在剩余空间下限之外，为下一块写入和缓存预留空间。"""
    free = shutil.disk_usage(output).free
    minimum = min_free_bytes + write_headroom
    if free <= minimum:
        raise DiskSpaceStop(f"{free / 1e9:.2f} GB free; preserving {min_free_bytes / 1e9:g} GB on the output drive")


def grid(bounds, res):
    """将左上角向外对齐到分辨率的整数倍，使各季使用相同网格。"""
    left, bottom, right, top = bounds
    x = math.floor(left / res) * res
    y = math.ceil(top / res) * res
    return from_origin(x, y, res, res), math.ceil((right - x) / res), math.ceil((y - bottom) / res)


def aligned_reader(stack, src, crs, target):
    """按窗口动态重投影，用最近邻保留原像元的反射率及缺测边界。"""
    transform, width, height = target
    return stack.enter_context(WarpedVRT(
        src, crs=crs, transform=transform, width=width, height=height,
        resampling=Resampling.nearest, src_nodata=NODATA, nodata=NODATA,
        tolerance=0.01, warp_mem_limit=32,
    ))


def common_valid(values):
    """同一景的四个波段均为有限数且均非缺测，才可作为候选。"""
    return np.all(np.isfinite(values) & (values != NODATA), axis=0)


def scene_score(sources, crs, target, province, footprint):
    """以研究区边界和源景外框的交集为分母，估算该景四波段共同有效比例。"""
    transform, width, height = target
    in_scene = province & geometry_mask(
        [footprint], out_shape=(height, width), transform=transform, invert=True
    )
    covered = int(in_scene.sum())
    if covered == 0:
        return 0.0, 0, 0
    # Score on a sample of the study area, with full-resolution selection below.
    rr, cc = np.where(in_scene)
    window = Window(int(cc.min()), int(rr.min()), int(np.ptp(cc)) + 1, int(np.ptp(rr)) + 1)
    with ExitStack() as sample_stack:
        values = np.stack([
            aligned_reader(sample_stack, src, crs, target).read(1, window=window)
            for src in sources
        ])
    ys, xs = window.toslices()
    usable = int((in_scene[ys, xs] & common_valid(values)).sum())
    return usable / covered, usable, covered


def discover(directory, dates):
    """按景归集四波段，优先使用按景分目录的数据，缺波段时停止。"""
    by_band = {band: {} for band in BANDS}
    for band in BANDS:
        for path in directory.glob(f"*/*_{band}.tif"):
            scene = path.name.removesuffix(f"_{band}.tif")
            if not scene.startswith(SENSORS) or len(scene.split("_")) < 4 or scene.split("_")[3][:6] not in dates:
                continue
            if path.parent.name not in (scene, band):
                continue
            if scene not in by_band[band] or path.parent.name == scene:
                by_band[band][scene] = path
    scenes = set().union(*(files.keys() for files in by_band.values()))
    for band, files in by_band.items():
        missing = sorted(scenes - files.keys())
        if missing:
            raise ValueError(f"{band} missing for: {', '.join(missing)}")
    return {scene: [by_band[band][scene] for band in BANDS] for scene in sorted(scenes)}


def recover_unreadable(scene_files, names, raw_root, work_dir, min_free_bytes):
    """仅在指定备用原始目录且读取权限不足时，临时重建对应景。"""
    from landsat_preprocess import process_scene, scene_paths

    for name in names:
        try:
            for path in scene_files[name]:
                with path.open("rb"):
                    pass
        except PermissionError:
            raw_scene = raw_root / name
            raw_bands = scene_paths(raw_scene, raw_scene, BANDS)
            with rio.open(raw_bands[BANDS[0]]) as src:
                # Allow for all four temporary Float32 rasters and compression overhead.
                recovery_headroom = len(BANDS) * src.width * src.height * 4 + WRITE_HEADROOM_BYTES
            check_output_space(work_dir.parent, min_free_bytes, recovery_headroom)
            work_dir.mkdir(exist_ok=True)
            print(f"{name}: recreating unreadable inputs from raw data for this period", flush=True)
            process_scene(raw_scene, work_dir, BANDS)
            scene_files[name] = list(scene_paths(raw_scene, work_dir, BANDS, grouped=True).values())


def run_season(output, prefix, season, names, scene_files, geometry, province_bounds, crs, target, year,
               min_free_bytes):
    """生成一期四波段镶嵌图、来源索引、观测次数、研究区边界掩膜及统计信息。"""
    transform, width, height = target
    coarse = grid(province_bounds, transform.a * 10)
    coarse_mask = geometry_mask([geometry], out_shape=(coarse[2], coarse[1]), transform=coarse[0], invert=True)
    if not coarse_mask.any() and width * height <= 4_000_000:
        coarse, coarse_mask = target, geometry_mask([geometry], out_shape=(height, width), transform=transform, invert=True)
    records = []
    province_pixels = observed_pixels = multi_pixels = 0
    with ExitStack() as stack:
        for name in names:
            sources = [stack.enter_context(rio.open(p)) for p in scene_files[name]]
            ref = sources[0]
            for src in sources:
                if (src.count, src.shape, src.crs, src.transform, src.nodata, src.dtypes) != (
                    1, ref.shape, ref.crs, ref.transform, NODATA, ("float32",)
                ) or src.crs is None:
                    raise ValueError(f"Unexpected input grid or encoding: {src.name}")
            b = transform_bounds(ref.crs, crs, *ref.bounds, densify_pts=41)
            west, south, east, north = province_bounds
            if b[0] >= east or b[1] >= north or b[2] <= west or b[3] <= south:
                continue
            # Source raster rectangle, with densified edges to account for projection.
            left, bottom, right, top = ref.bounds
            t = np.linspace(0, 1, 42)
            xs = np.concatenate([left + (right-left)*t, np.full_like(t, right),
                                 right - (right-left)*t, np.full_like(t, left)])
            ys = np.concatenate([np.full_like(t, bottom), bottom + (top-bottom)*t,
                                 np.full_like(t, top), top - (top-bottom)*t])

            x, y = transform_coordinates(ref.crs, crs, xs.tolist(), ys.tolist())
            footprint = {"type": "Polygon", "coordinates": [list(zip(x, y))]}
            score, usable, possible = scene_score(sources, crs, coarse, coarse_mask, footprint)
            readers = [aligned_reader(stack, src, crs, target) for src in sources]
            records.append((score, name, b, readers, usable, possible))
        # 抽样得分决定整景优先级，同分按景号排序。实际选取使用目标网格。
        if not records:
            raise ValueError(f"{prefix}: 没有影像与研究区外框相交")
        records.sort(key=lambda item: (-item[0], item[1]))
        profile = dict(driver="GTiff", width=width, height=height, count=1,
                       crs=crs, transform=transform, tiled=True, blockxsize=256,
                       blockysize=256, compress="deflate", BIGTIFF="IF_SAFER")
        outputs = {}
        for key in (*BANDS, "source_index", "valid_count", "province_mask"):
            if key in BANDS:
                options = dict(dtype="float32", nodata=NODATA, predictor=3)
            elif key == "source_index":
                options = dict(dtype="uint16", nodata=0, predictor=2)
            elif key == "valid_count":
                options = dict(dtype="uint16", nodata=65535, predictor=2)
            else:
                options = dict(dtype="uint8", nodata=0)
            ds = stack.enter_context(rio.open(output / f"{prefix}_{key}.tif", "w", **profile, **options))
            ds.set_band_description(1, key)
            ds.update_tags(year=year, season=season, order="QA coverage priority; one source per pixel",
                           resampling="nearest", crs=crs)
            outputs[key] = ds
        rows = math.ceil(height / TILE)
        print(f"{prefix}: {len(records)} scenes, target {width} x {height}", flush=True)
        source_totals = np.zeros(len(records) + 1, dtype=np.int64)
        for row_number, row in enumerate(range(0, height, TILE), 1):
            for col in range(0, width, TILE):
                check_output_space(output, min_free_bytes)
                w = Window(col, row, min(TILE, width-col), min(TILE, height-row))
                shape = (int(w.height), int(w.width))
                inside = geometry_mask([geometry], out_shape=shape, transform=window_transform(w, transform), invert=True)
                values = np.full((len(BANDS), *shape), NODATA, dtype=np.float32)
                index = np.zeros(shape, dtype=np.uint16)
                count = np.zeros(shape, dtype=np.uint16)
                if inside.any():
                    left, bottom, right, top = window_bounds(w, transform)
                    for source_id, (_, _, b, readers, _, _) in enumerate(records, 1):
                        if b[0] >= right or b[1] >= top or b[2] <= left or b[3] <= bottom:
                            continue
                        candidate = np.stack([reader.read(1, window=w) for reader in readers])
                        valid = inside & common_valid(candidate)
                        # 所有有效景都计次，只有第一景能填入该位置，四个波段同步写入。
                        count[valid] += 1
                        take = valid & (index == 0)
                        values[:, take] = candidate[:, take]
                        index[take] = source_id
                        source_totals[source_id] += int(take.sum())
                province_pixels += int(inside.sum())
                observed_pixels += int(np.count_nonzero(index))
                multi_pixels += int((count > 1).sum())
                # 区内无观测为 0，区外为 65535。来源编号从 1 开始，对应 sources.csv。
                count[~inside] = 65535
                for band, data in zip(BANDS, values):
                    outputs[band].write(data, 1, window=w)
                outputs["source_index"].write(index, 1, window=w)
                outputs["valid_count"].write(count, 1, window=w)
                outputs["province_mask"].write(inside.astype("uint8"), 1, window=w)
            if row_number % 5 == 0 or row_number == rows:
                print(f"{prefix}: {row_number}/{rows} tile rows", flush=True)
    if not province_pixels:
        raise ValueError("Province mask contains no pixels")
    with (output / f"{prefix}_sources.csv").open("w", newline="", encoding="utf-8-sig") as stream:
        writer = csv.writer(stream)
        writer.writerow(("source_index", "scene_id", "date", "sample_valid_fraction", "sample_valid",
                         "sample_total", "selected_pixels"))
        for i, (score, name, _, _, usable, total) in enumerate(records, 1):
            writer.writerow((i, name, name.split("_")[3], f"{score:.8f}", usable, total, source_totals[i]))
    if source_totals.sum() != observed_pixels:
        raise ValueError(f"{prefix}: source pixel totals do not match coverage")
    return dict(year=year, season=season, scenes=len(records), province_pixels=province_pixels,
                valid_pixels=observed_pixels, no_observation_pixels=province_pixels-observed_pixels,
                multiple_observation_pixels=multi_pixels, valid_percent=100*observed_pixels/province_pixels)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=PROCESSED)
    parser.add_argument("--boundary", type=Path, help="研究区多边形文件，默认使用河南示例边界")
    parser.add_argument("--output", type=Path, default=MOSAICS)
    add_period_args(parser)
    parser.add_argument("--filter-field", help="筛选边界的字段名，如 adcode 或 NAME")
    parser.add_argument("--filter-value", help="与字段精确匹配的值")
    parser.add_argument("--resolution", type=float, default=30, help="输出像元边长，单位米")
    parser.add_argument("--raw-fallback", type=Path,
                        help="Recreate unreadable source scenes temporarily from this raw directory")
    parser.add_argument("--min-free-gb", type=int, default=DEFAULT_MIN_FREE_GB,
                        help="Minimum decimal GB to preserve on the output drive (default: 10)")
    parser.add_argument("--crs", default="EPSG:6933", help="Projected CRS in metres, default equal-area EPSG:6933")
    parser.set_defaults(region=None)
    args = parser.parse_args()
    crs = rio.crs.CRS.from_user_input(args.crs)
    if not crs.is_projected or not math.isclose(crs.linear_units_factor[1], 1.0):
        parser.error("--crs must be projected with metre units")
    if args.boundary is not None and args.region is None:
        parser.error("自定义边界请同时指定 --region，避免误用河南示例名称")
    args.region = args.region if args.region is not None else "Henan"
    selected = periods(parser, args)
    if not math.isfinite(args.resolution) or args.resolution <= 0:
        parser.error("--resolution 必须是有限正数")
    if (args.filter_field is None) != (args.filter_value is None):
        parser.error("--filter-field 和 --filter-value 必须一起使用")
    if args.region != "Henan" and args.boundary is None:
        parser.error("自定义地区必须用 --boundary 指定边界")
    if args.min_free_gb < 1:
        parser.error("--min-free-gb must be at least 1")
    min_free_bytes = args.min_free_gb * 10**9
    # 一个成像月可以落入多个自定义窗口，跨年时只取下一年相应月份。
    groups = {key: [] for key in selected}
    by_month = {}
    for key in selected:
        for date in months(*key):
            by_month.setdefault(date, []).append(key)
    scene_files = discover(args.input, by_month)
    for name in scene_files:
        for key in by_month[name.split("_")[3][:6]]:
            groups[key].append(name)
    empty = [f"{year} {season}" for (year, season), names in groups.items() if not names]
    if empty:
        parser.error(f"No input scenes for: {', '.join(empty)}")
    boundary = gpd.read_file(args.boundary or BOUNDARY, engine="pyogrio")
    # 自定义文件默认合并全部多边形。只有内置河南示例沿用历史筛选规则。
    field, value = args.filter_field, args.filter_value
    if field is None and args.boundary is None and "adcode" in boundary:
        field, value = "adcode", "410000"
    if field is not None:
        if field not in boundary.columns:
            parser.error(f"找不到边界字段 {field}")
        boundary = boundary[boundary[field].notna() & (boundary[field].astype(str) == value)]
        if boundary.empty:
            parser.error(f"没有匹配的边界要素 {field}={value}")
    if boundary.empty or boundary.crs is None or boundary.geometry.is_empty.any() or not boundary.is_valid.all():
        parser.error("Boundary is empty, invalid, or missing its CRS")
    if not boundary.geometry.geom_type.isin(["Polygon", "MultiPolygon"]).all():
        parser.error("Boundary must contain polygons")
    geom = boundary.to_crs(crs.to_wkt()).geometry.union_all()
    if geom.is_empty or not geom.is_valid or not np.isfinite(geom.bounds).all():
        parser.error("边界投影后无效，请检查研究区和投影的适用范围")
    target = grid(geom.bounds, args.resolution)
    boundary_hash = hashlib.sha256(geom.wkb).hexdigest()
    args.output.mkdir(parents=True, exist_ok=True)
    with rio.Env(GDAL_CACHEMAX=256 * 1024 * 1024):
        for (year, season), names in groups.items():
            prefix = period_prefix(args.region, year, season)
            destination = args.output / prefix
            expected_tiffs = (*BANDS, "source_index", "valid_count", "province_mask")
            summary_name = f"{prefix}_coverage.csv"
            # 跳过前核对边界和网格。源景内容变化时仍需指定新目录。
            if destination.exists():
                expected = [f"{prefix}_{key}.tif" for key in expected_tiffs]
                expected.extend((f"{prefix}_sources.csv", summary_name))
                if all((destination / name).is_file() and (destination / name).stat().st_size
                       for name in expected):
                    with rio.open(destination / f"{prefix}_red.tif") as old:
                        if old.tags().get("boundary_sha256") != boundary_hash:
                            raise FileExistsError(f"边界不同或旧成果缺少边界记录，请更换输出目录: {destination}")
                        if old.crs != crs or (old.transform, old.width, old.height) != target:
                            raise FileExistsError(f"已有网格与当前参数不同，请更换输出目录: {destination}")
                    print(f"{prefix}: existing complete output, skipped", flush=True)
                    continue
                raise FileExistsError(f"Incomplete output already exists: {destination}")
            check_output_space(args.output, min_free_bytes)
            with TemporaryDirectory(prefix=f".{prefix}_", dir=args.output) as temp:
                stage = Path(temp) / prefix
                stage.mkdir()
                period_files = {name: scene_files[name] for name in names}
                if args.raw_fallback is not None:
                    recover_unreadable(period_files, names, args.raw_fallback, Path(temp) / "recovered",
                                       min_free_bytes)
                summary = run_season(stage, prefix, season, names, period_files, geom.__geo_interface__,
                                     geom.bounds, crs.to_string(), target, year, min_free_bytes)
                with rio.open(stage / f"{prefix}_red.tif", "r+") as red:
                    red.update_tags(boundary_sha256=boundary_hash, region=args.region)
                with (stage / summary_name).open("w", newline="", encoding="utf-8-sig") as stream:
                    writer = csv.DictWriter(stream, fieldnames=list(summary))
                    writer.writeheader()
                    writer.writerow(summary)
                check_output_space(args.output, min_free_bytes, write_headroom=0)
                stage.rename(destination)
            print(summary, flush=True)


if __name__ == "__main__":
    try:
        main()
    except DiskSpaceStop as error:
        print(f"Stopped for disk space: {error}", flush=True)
        raise SystemExit(75)
