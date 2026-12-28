"""使用临时合成栅格验证区域筛选、跨年镶嵌、投影与 NDVI。"""
import argparse
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import geopandas as gpd
import numpy as np
import rasterio as rio
from shapely.geometry import box

import henan_landsat_mosaic as mosaic
import henan_landsat_ndvi as ndvi
from regions import add_period_args, months, parse_season, periods


def run(module, *args):
    with patch.object(sys, "argv", [module.__name__, *map(str, args)]):
        module.main()


class RegionTest(unittest.TestCase):
    def test_periods(self):
        parser = argparse.ArgumentParser()
        add_period_args(parser)
        self.assertEqual(len(periods(parser, parser.parse_args([]))), 62)
        self.assertEqual(parse_season("7"), "07-07")
        self.assertEqual(list(months(2025, "11-02")), ["202511", "202512", "202601", "202602"])
        with self.assertRaises(argparse.ArgumentTypeError):
            parse_season("13-02")

    def test_region(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            boundary = root / "zones.gpkg"
            # 两块相邻的模拟行政区。自定义边界即使带 adcode 也不能默认只选河南。
            gpd.GeoDataFrame({"adcode": ["410000", "990000"]}, geometry=[
                box(499600, 4000000, 500000, 4000400),
                box(500000, 4000000, 500400, 4000400)], crs=32650).to_file(boundary)
            for i, date in enumerate(("20251201", "20260110")):
                scene = f"LC09_L2SP_123045_{date}_02_T1"
                folder = root / "processed" / scene
                folder.mkdir(parents=True)
                for band, value in zip(mosaic.BANDS, (0.2, 0.6, 0.3, 0.4)):
                    data = np.full((20, 40), value, dtype="float32")
                    data[:, i::2] = -9999
                    with rio.open(folder / f"{scene}_{band}.tif", "w", driver="GTiff",
                                  count=1, width=40, height=20, crs="EPSG:32650", nodata=-9999,
                                  transform=rio.transform.from_origin(499600, 4000400, 20, 20),
                                  dtype="float32") as dst:
                        dst.write(data, 1)
            base = ["--input", root / "processed", "--boundary", boundary,
                    "--output", root / "mosaics", "--crs", "EPSG:32650",
                    "--resolution", "20", "--min-free-gb", "1"]
            selected = ["--filter-field", "adcode", "--filter-value", "990000"]
            for region, filters, width in [("Zone", selected, 20), ("All", [], 40)]:
                common = ["--region", region, "--year", "2025", "--season", "12-01"]
                run(mosaic, *base, *common, *filters)
                run(ndvi, *common, "--input", root / "mosaics", "--output", root / "ndvi")
                result = root / "ndvi" / "2025" / f"{region}_Landsat_NDVI_2025_12_01.tif"
                with rio.open(result) as ds:
                    self.assertEqual(ds.shape, (20, width))
                    self.assertEqual(ds.crs.to_epsg(), 32650)
                    self.assertEqual(ds.res, (20, 20))
                    self.assertEqual(ds.bounds.right, 500400)
                    np.testing.assert_allclose(ds.read(1), 0.5, atol=1e-6)
            with self.assertRaises(FileExistsError):
                run(mosaic, *base, *common, *selected)


if __name__ == "__main__":
    unittest.main()
