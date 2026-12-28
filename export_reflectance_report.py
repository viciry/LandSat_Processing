r"""汇总 Landsat 8/9 C2 L2 预处理结果，导出逐景逐波段反射率、分辨率与投影信息。

仅汇总 LC08/LC09 的 L2SP、Collection 2、T1 产品，读取 outputs/processed 下的 GeoTIFF，不修改原始数据，也不需要额外安装
Excel 库（xlsx 由标准库直接生成）。

用法示例
    python export_reflectance_report.py
    python export_reflectance_report.py --scene LC08_L2SP_122037_20240908_02_T1
"""

from __future__ import annotations

import argparse
import math
import re
import sys
import zipfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime
from pathlib import Path
from xml.sax.saxutils import escape

import numpy as np
import rasterio
from rasterio.windows import Window

try:
    from tqdm import tqdm
except Exception:  # tqdm 不是必需依赖
    tqdm = None

from example_paths import PROCESSED as DEFAULT_PROCESSED, RAW as DEFAULT_RAW, REPORT as DEFAULT_OUTPUT

CHUNK = 2048

BAND_ORDER = ["red", "nir08", "swir16", "swir22"]
BANDS = {
    "red": ("B4 红光", "0.64–0.67"),
    "nir08": ("B5 近红外", "0.85–0.88"),
    "swir16": ("B6 短波红外1", "1.57–1.65"),
    "swir22": ("B7 短波红外2", "2.11–2.29"),
}

SCENE_RE = re.compile(r"^(LC08|LC09)_L2SP_(\d{3})(\d{3})_(\d{8})_02_T1$")
FILE_RE = re.compile(
    r"^(LC08|LC09)_L2SP_(\d{3})(\d{3})_(\d{8})_02_T1_"
    r"(red|nir08|swir16|swir22)\.tif$"
)

METHOD_CN = {
    "Transverse_Mercator": "横轴墨卡托（Transverse Mercator）",
    "Transverse Mercator": "横轴墨卡托（Transverse Mercator）",
}
UNIT_CN = {"metre": "米", "meter": "米", "degree": "度"}

# xlsx 样式编号，对应 STYLES_XML 中的 cellXfs 顺序
ST_DEFAULT = 0
ST_HEADER = 1
ST_TEXT_LEFT = 2
ST_TEXT_CENTER = 3
ST_NUM6 = 4
ST_INT = 5
ST_NUM2 = 6
ST_NUM3 = 7
ST_WRAP = 8
ST_TITLE = 9
ST_LABEL = 10
ST_STATUS_GREEN = 11
ST_STATUS_YELLOW = 12
ST_STATUS_RED = 13


# ---------------------------------------------------------------------------
# 场景与波段元数据
# ---------------------------------------------------------------------------

def scene_from_match(match: re.Match) -> str:
    """根据文件名中的传感器、轨道行列及成像日重建景号。"""
    return f"{match.group(1)}_L2SP_{match.group(2)}{match.group(3)}_{match.group(4)}_02_T1"


def parse_scene(name: str) -> dict | None:
    """解析符合本报表筛选条件的景号。"""
    match = SCENE_RE.fullmatch(name)
    if not match:
        return None
    code, path, row, date = match.groups()
    return {
        "name": name,
        "satellite": "Landsat 8" if code == "LC08" else "Landsat 9",
        "path": path,
        "row": row,
        "date": f"{date[:4]}-{date[4:6]}-{date[6:]}",
    }


def scan_processed(root: Path) -> tuple[dict[str, dict[str, Path]], set[str]]:
    """返回 {景名: {波段: 路径}} 与仅有 partial 文件的景名集合。"""
    found: dict[str, dict[str, Path]] = {}
    partial: set[str] = set()
    for path in root.glob("*/*.tif"):
        name = path.name
        is_partial = name.endswith(".partial.tif")
        match = FILE_RE.fullmatch(name.removesuffix(".partial.tif") + ".tif" if is_partial else name)
        if not match:
            continue
        scene = scene_from_match(match)
        band = match.group(5)
        if path.parent.name not in (scene, band):
            continue
        if is_partial:
            partial.add(scene)
            continue
        files = found.setdefault(scene, {})
        if band not in files or path.parent.name == scene:
            files[band] = path
    return found, partial


def expected_scenes(raw_dir: Path | None) -> set[str]:
    """从原始目录推算应有的景号，供报表核查漏处理的景。"""
    if not raw_dir or not raw_dir.is_dir():
        return set()
    return {
        p.name
        for p in raw_dir.iterdir()
        if p.is_dir() and SCENE_RE.fullmatch(p.name)
    }


def wkt_param(wkt: str, names: tuple[str, ...]) -> float | None:
    """兼容不同 WKT 写法，读取投影参数。"""
    for name in names:
        match = re.search(
            r'PARAMETER\s*\[\s*"' + re.escape(name) + r'"\s*,\s*([-+0-9.eE]+)',
            wkt,
        )
        if match:
            return float(match.group(1))
    return None


def crs_info(crs) -> dict:
    """提取坐标系、投影方法和单位，供报表展示。"""
    info = {
        "epsg": "",
        "name": "",
        "method": "",
        "datum": "",
        "unit": "",
        "central_meridian": None,
        "lat_origin": None,
        "scale": None,
        "false_easting": None,
        "false_northing": None,
        "wkt": "",
    }
    if crs is None:
        return info

    epsg = crs.to_epsg()
    info["epsg"] = f"EPSG:{epsg}" if epsg else crs.to_string()

    try:
        wkt = crs.to_wkt()
    except Exception:
        wkt = ""
    info["wkt"] = wkt

    match = re.search(
        r'^\s*(?:PROJCS|PROJCRS|GEOGCS|GEOGCRS|GEOCCS|COMPD_CS)\s*\[\s*"([^"]+)"',
        wkt,
    )
    info["name"] = match.group(1) if match else crs.to_string()

    match = re.search(r'DATUM\s*\[\s*"([^"]+)"', wkt)
    if match:
        info["datum"] = match.group(1).replace("_", " ")

    units = re.findall(r'UNIT\s*\[\s*"([^"]+)"', wkt)
    if units:
        info["unit"] = UNIT_CN.get(units[-1], units[-1])

    match = re.search(r'PROJECTION\s*\[\s*"([^"]+)"', wkt)
    if match:
        method = match.group(1).replace("_", " ")
        info["method"] = METHOD_CN.get(match.group(1), METHOD_CN.get(method, method))

    info["central_meridian"] = wkt_param(
        wkt, ("central_meridian", "Longitude of natural origin")
    )
    info["lat_origin"] = wkt_param(
        wkt, ("latitude_of_origin", "Latitude of natural origin")
    )
    info["scale"] = wkt_param(
        wkt, ("scale_factor", "Scale factor at natural origin")
    )
    info["false_easting"] = wkt_param(wkt, ("false_easting", "False easting"))
    info["false_northing"] = wkt_param(wkt, ("false_northing", "False northing"))

    # WKT 里没有参数时，从 PROJ 字典补齐 UTM 中央经线
    if info["central_meridian"] is None:
        try:
            proj = crs.to_dict()
            if proj.get("proj") == "utm" and proj.get("zone"):
                info["central_meridian"] = proj["zone"] * 6 - 183
        except Exception:
            pass
    return info


# ---------------------------------------------------------------------------
# 反射率统计
# ---------------------------------------------------------------------------

def compute_band_stats(path: Path) -> dict:
    """分块累计有效值和平方和。有效占比以整幅矩形栅格为分母。"""
    with rasterio.open(path) as src:
        if src.count < 1:
            raise ValueError(f"{path.name} 没有波段")
        nodata = src.nodata
        width, height = src.width, src.height
        total = width * height
        count = 0
        value_sum = 0.0
        square_sum = 0.0
        vmin = math.inf
        vmax = -math.inf

        for row_off in range(0, height, CHUNK):
            win_h = min(CHUNK, height - row_off)
            for col_off in range(0, width, CHUNK):
                win_w = min(CHUNK, width - col_off)
                arr = src.read(
                    1, window=Window(col_off, row_off, win_w, win_h)
                )
                if nodata is not None and not (
                    isinstance(nodata, float) and math.isnan(nodata)
                ):
                    valid = arr != nodata
                else:
                    valid = np.ones(arr.shape, dtype=bool)
                if arr.dtype.kind == "f":
                    valid &= np.isfinite(arr)
                values = arr[valid]
                if values.size == 0:
                    continue
                values = values.astype(np.float64, copy=False)
                count += values.size
                value_sum += float(values.sum())
                # 累计平方和，在所有分块处理完后计算总体标准差。
                square_sum += float(np.square(values).sum())
                block_min = float(values.min())
                block_max = float(values.max())
                if block_min < vmin:
                    vmin = block_min
                if block_max > vmax:
                    vmax = block_max

        if count:
            mean = value_sum / count
            variance = max(square_sum / count - mean * mean, 0.0)
            std = math.sqrt(variance)
        else:
            mean = std = None
            vmin = vmax = None

        transform = src.transform
        bounds = src.bounds
        return {
            "width": width,
            "height": height,
            "total": total,
            "count": count,
            "valid_ratio": (count / total * 100.0) if total else None,
            "min": vmin,
            "max": vmax,
            "mean": mean,
            "std": std,
            "res_x": src.res[0],
            "res_y": src.res[1],
            "epsg": crs_info(src.crs)["epsg"],
            "crs": crs_info(src.crs),
            "bounds": (bounds.left, bounds.bottom, bounds.right, bounds.top),
            "transform": (transform.c, transform.f),
            "nodata": nodata,
            "dtype": src.dtypes[0],
            "scale": src.tags().get("scale_applied", ""),
            "offset": src.tags().get("offset_applied", ""),
        }


def analyze(scene_map: dict[str, dict[str, Path]], workers: int) -> dict[str, dict[str, dict]]:
    """按波段文件并行统计，结果按景号和波段索引。"""
    tasks = [
        (scene, band, path)
        for scene, bands in scene_map.items()
        for band, path in bands.items()
    ]
    results: dict[str, dict[str, dict]] = {}
    with ThreadPoolExecutor(max_workers=max(1, workers)) as pool:
        futures = {
            pool.submit(compute_band_stats, path): (scene, band)
            for scene, band, path in tasks
        }
        progress = as_completed(futures)
        if tqdm is not None:
            progress = tqdm(progress, total=len(futures), desc="统计波段", unit="个")
        for future in progress:
            scene, band = futures[future]
            results.setdefault(scene, {})[band] = future.result()
    return results


# ---------------------------------------------------------------------------
# 极简 xlsx 生成（只依赖标准库）
# ---------------------------------------------------------------------------

STYLES_XML = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<styleSheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">
<numFmts count="4">
<numFmt numFmtId="164" formatCode="0.000000"/>
<numFmt numFmtId="165" formatCode="#,##0"/>
<numFmt numFmtId="166" formatCode="0.00"/>
<numFmt numFmtId="167" formatCode="0.000"/>
</numFmts>
<fonts count="4">
<font><sz val="10"/><name val="微软雅黑"/><family val="2"/></font>
<font><b/><sz val="10"/><color rgb="FFFFFFFF"/><name val="微软雅黑"/><family val="2"/></font>
<font><b/><sz val="14"/><name val="微软雅黑"/><family val="2"/></font>
<font><b/><sz val="10"/><name val="微软雅黑"/><family val="2"/></font>
</fonts>
<fills count="6">
<fill><patternFill patternType="none"/></fill>
<fill><patternFill patternType="gray125"/></fill>
<fill><patternFill patternType="solid"><fgColor rgb="FF1F4E78"/><bgColor indexed="64"/></patternFill></fill>
<fill><patternFill patternType="solid"><fgColor rgb="FFC6EFCE"/><bgColor indexed="64"/></patternFill></fill>
<fill><patternFill patternType="solid"><fgColor rgb="FFFFEB9C"/><bgColor indexed="64"/></patternFill></fill>
<fill><patternFill patternType="solid"><fgColor rgb="FFFFC7CE"/><bgColor indexed="64"/></patternFill></fill>
</fills>
<borders count="2">
<border><left/><right/><top/><bottom/><diagonal/></border>
<border><left style="thin"><color rgb="FFBFBFBF"/></left><right style="thin"><color rgb="FFBFBFBF"/></right><top style="thin"><color rgb="FFBFBFBF"/></top><bottom style="thin"><color rgb="FFBFBFBF"/></bottom><diagonal/></border>
</borders>
<cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs>
<cellXfs count="14">
<xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/>
<xf numFmtId="0" fontId="1" fillId="2" borderId="1" xfId="0" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1"><alignment horizontal="center" vertical="center" wrapText="1"/></xf>
<xf numFmtId="0" fontId="0" fillId="0" borderId="1" xfId="0" applyBorder="1" applyAlignment="1"><alignment horizontal="left" vertical="center" wrapText="1"/></xf>
<xf numFmtId="0" fontId="0" fillId="0" borderId="1" xfId="0" applyBorder="1" applyAlignment="1"><alignment horizontal="center" vertical="center" wrapText="1"/></xf>
<xf numFmtId="164" fontId="0" fillId="0" borderId="1" xfId="0" applyNumberFormat="1" applyBorder="1" applyAlignment="1"><alignment horizontal="right" vertical="center"/></xf>
<xf numFmtId="165" fontId="0" fillId="0" borderId="1" xfId="0" applyNumberFormat="1" applyBorder="1" applyAlignment="1"><alignment horizontal="right" vertical="center"/></xf>
<xf numFmtId="166" fontId="0" fillId="0" borderId="1" xfId="0" applyNumberFormat="1" applyBorder="1" applyAlignment="1"><alignment horizontal="right" vertical="center"/></xf>
<xf numFmtId="167" fontId="0" fillId="0" borderId="1" xfId="0" applyNumberFormat="1" applyBorder="1" applyAlignment="1"><alignment horizontal="right" vertical="center"/></xf>
<xf numFmtId="0" fontId="0" fillId="0" borderId="1" xfId="0" applyBorder="1" applyAlignment="1"><alignment horizontal="left" vertical="top" wrapText="1"/></xf>
<xf numFmtId="0" fontId="2" fillId="0" borderId="0" xfId="0" applyFont="1"/>
<xf numFmtId="0" fontId="3" fillId="0" borderId="1" xfId="0" applyFont="1" applyBorder="1" applyAlignment="1"><alignment horizontal="left" vertical="center" wrapText="1"/></xf>
<xf numFmtId="0" fontId="0" fillId="3" borderId="1" xfId="0" applyFill="1" applyBorder="1" applyAlignment="1"><alignment horizontal="center" vertical="center"/></xf>
<xf numFmtId="0" fontId="0" fillId="4" borderId="1" xfId="0" applyFill="1" applyBorder="1" applyAlignment="1"><alignment horizontal="center" vertical="center"/></xf>
<xf numFmtId="0" fontId="0" fillId="5" borderId="1" xfId="0" applyFill="1" applyBorder="1" applyAlignment="1"><alignment horizontal="center" vertical="center"/></xf>
</cellXfs>
<cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles>
</styleSheet>
"""


def col_name(index: int) -> str:
    """将列号转换为 Excel 列标。"""
    name = ""
    while index:
        index, rem = divmod(index - 1, 26)
        name = chr(65 + rem) + name
    return name


def _cell_xml(ref: str, value, style: int) -> str:
    """按数据类型生成单元格，文本经过 XML 转义。"""
    if value is None:
        return f'<c r="{ref}" s="{style}"/>' if style else ""
    if isinstance(value, str):
        return (
            f'<c r="{ref}" s="{style}" t="inlineStr">'
            f'<is><t xml:space="preserve">{escape(value)}</t></is></c>'
        )
    if isinstance(value, bool):
        return f'<c r="{ref}" s="{style}" t="b"><v>{int(value)}</v></c>'
    if isinstance(value, (int, np.integer)):
        return f'<c r="{ref}" s="{style}"><v>{int(value)}</v></c>'
    number = float(value)
    if not math.isfinite(number):
        return f'<c r="{ref}" s="{style}"/>'
    return f'<c r="{ref}" s="{style}"><v>{repr(number)}</v></c>'


def _sheet_xml(sheet: dict) -> str:
    """组装单张工作表的行列、样式和筛选设置。"""
    rows = sheet["rows"]
    freeze = sheet.get("freeze", True)
    autofilter = sheet.get("autofilter", True)
    widths = sheet.get("widths") or []
    row_heights = sheet.get("row_heights") or {}
    header_height = sheet.get("header_height", 32)

    parts = [
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>',
        '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">',
    ]
    if freeze:
        parts.append(
            '<sheetViews><sheetView workbookViewId="0">'
            '<pane ySplit="1" topLeftCell="A2" activePane="bottomLeft" state="frozen"/>'
            '<selection pane="bottomLeft" activeCell="A2" sqref="A2"/>'
            "</sheetView></sheetViews>"
        )
    else:
        parts.append('<sheetViews><sheetView workbookViewId="0"/></sheetViews>')
    parts.append('<sheetFormatPr defaultRowHeight="15"/>')

    if widths:
        cols = []
        for index, width in enumerate(widths, start=1):
            cols.append(
                f'<col min="{index}" max="{index}" width="{width}" customWidth="1"/>'
            )
        parts.append("<cols>" + "".join(cols) + "</cols>")

    parts.append("<sheetData>")
    for row_index, row in enumerate(rows, start=1):
        height = row_heights.get(row_index)
        if height is None and row_index == 1:
            height = header_height
        attrs = f' r="{row_index}"'
        if height:
            attrs += f' ht="{height}" customHeight="1"'
        cells = []
        for column_index, cell in enumerate(row, start=1):
            value, style = cell if isinstance(cell, tuple) else (cell, ST_DEFAULT)
            cells.append(_cell_xml(f"{col_name(column_index)}{row_index}", value, style))
        if cells:
            parts.append(f"<row{attrs}>{''.join(cells)}</row>")
        else:
            parts.append(f"<row{attrs}/>")
    parts.append("</sheetData>")

    if autofilter and rows:
        last_col = col_name(max(len(row) for row in rows))
        parts.append(f'<autoFilter ref="A1:{last_col}{len(rows)}"/>')
    parts.append("</worksheet>")
    return "".join(parts)


def write_xlsx(path: Path, sheets: list[dict]) -> None:
    """将工作表、样式及文件关系写入 XLSX 压缩包。"""
    path.parent.mkdir(parents=True, exist_ok=True)
    overrides = "".join(
        f'<Override PartName="/xl/worksheets/sheet{i}.xml" '
        'ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>'
        for i in range(1, len(sheets) + 1)
    )
    content_types = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
        '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
        '<Default Extension="xml" ContentType="application/xml"/>'
        '<Override PartName="/xl/workbook.xml" '
        'ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>'
        '<Override PartName="/xl/styles.xml" '
        'ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>'
        + overrides
        + "</Types>"
    )
    root_rels = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        '<Relationship Id="rId1" '
        'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" '
        'Target="xl/workbook.xml"/>'
        "</Relationships>"
    )
    sheet_tags = []
    sheet_rels = []
    for index, sheet in enumerate(sheets, start=1):
        sheet_tags.append(
            f'<sheet name="{escape(sheet["name"])}" sheetId="{index}" r:id="rId{index}"/>'
        )
        sheet_rels.append(
            f'<Relationship Id="rId{index}" '
            'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" '
            f'Target="worksheets/sheet{index}.xml"/>'
        )
    sheet_rels.append(
        f'<Relationship Id="rId{len(sheets) + 1}" '
        'Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" '
        'Target="styles.xml"/>'
    )
    workbook = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
        'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">'
        '<bookViews><workbookView activeTab="0"/></bookViews>'
        "<sheets>" + "".join(sheet_tags) + "</sheets>"
        "</workbook>"
    )
    workbook_rels = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        + "".join(sheet_rels)
        + "</Relationships>"
    )

    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as archive:
        archive.writestr("[Content_Types].xml", content_types)
        archive.writestr("_rels/.rels", root_rels)
        archive.writestr("xl/workbook.xml", workbook)
        archive.writestr("xl/_rels/workbook.xml.rels", workbook_rels)
        archive.writestr("xl/styles.xml", STYLES_XML)
        for index, sheet in enumerate(sheets, start=1):
            archive.writestr(f"xl/worksheets/sheet{index}.xml", _sheet_xml(sheet))


# ---------------------------------------------------------------------------
# 报表内容
# ---------------------------------------------------------------------------

def finite(value):
    """处理非有限数值，避免将其写入数值单元格。"""
    if value is None:
        return None
    value = float(value)
    return value if math.isfinite(value) else None


def scene_status(bands: dict[str, Path], partial: set[str], scene: str) -> str:
    """依据完整波段和临时文件判断处理状态。"""
    missing = [band for band in BAND_ORDER if band not in bands]
    if not missing:
        return "完整"
    if bands:
        return "不完整（缺 " + "/".join(missing) + "）"
    if scene in partial:
        return "处理中断（仅有 partial 文件）"
    return "未处理"


def build_report(
    scene_names: list[str], scene_map: dict[str, dict[str, Path]],
    stats: dict[str, dict[str, dict]], partial: set[str],
    expected_count: int, processed_dir: Path, raw_dir: Path | None,
) -> list[dict]:
    """将场景清单和统计结果整理为工作表。"""
    overview_rows = [[
        ("序号", ST_HEADER), ("景名", ST_HEADER), ("卫星", ST_HEADER),
        ("WRS路径", ST_HEADER), ("WRS行", ST_HEADER), ("成像日期", ST_HEADER),
        ("波段数", ST_HEADER), ("数据状态", ST_HEADER),
        ("red平均反射率", ST_HEADER), ("nir08平均反射率", ST_HEADER),
        ("swir16平均反射率", ST_HEADER), ("swir22平均反射率", ST_HEADER),
        ("宽度(像元)", ST_HEADER), ("高度(像元)", ST_HEADER),
        ("分辨率X(m)", ST_HEADER), ("分辨率Y(m)", ST_HEADER),
        ("EPSG", ST_HEADER), ("坐标系名称", ST_HEADER),
        ("投影方式", ST_HEADER), ("坐标单位", ST_HEADER),
        ("平均有效像元比例(%)", ST_HEADER),
    ]]
    band_rows = [[
        ("序号", ST_HEADER), ("景名", ST_HEADER), ("卫星", ST_HEADER),
        ("成像日期", ST_HEADER), ("波段", ST_HEADER), ("波段描述", ST_HEADER),
        ("波长范围(µm)", ST_HEADER), ("反射率最小值", ST_HEADER),
        ("反射率最大值", ST_HEADER), ("反射率平均值", ST_HEADER),
        ("反射率标准差", ST_HEADER), ("有效像元数", ST_HEADER),
        ("总像元数", ST_HEADER), ("有效像元比例(%)", ST_HEADER),
        ("分辨率X(m)", ST_HEADER), ("分辨率Y(m)", ST_HEADER),
        ("EPSG", ST_HEADER), ("坐标系名称", ST_HEADER),
    ]]
    projection_rows = [[
        ("序号", ST_HEADER), ("景名", ST_HEADER), ("数据状态", ST_HEADER),
        ("EPSG", ST_HEADER), ("坐标系名称", ST_HEADER), ("投影方法", ST_HEADER),
        ("基准面", ST_HEADER), ("坐标单位", ST_HEADER),
        ("中央经线(°)", ST_HEADER), ("原点纬度(°)", ST_HEADER),
        ("比例因子", ST_HEADER), ("假东(m)", ST_HEADER), ("假北(m)", ST_HEADER),
        ("左上角X", ST_HEADER), ("左上角Y", ST_HEADER),
        ("像元X(m)", ST_HEADER), ("像元Y(m)", ST_HEADER),
        ("左边界X", ST_HEADER), ("下边界Y", ST_HEADER),
        ("右边界X", ST_HEADER), ("上边界Y", ST_HEADER),
        ("投影WKT", ST_HEADER),
    ]]

    complete = 0
    for sequence, scene in enumerate(scene_names, start=1):
        meta = parse_scene(scene) or {
            "name": scene, "satellite": "", "path": "", "row": "", "date": "",
        }
        bands = scene_map.get(scene, {})
        band_stats = stats.get(scene, {})
        status = scene_status(bands, partial, scene)
        if status == "完整":
            complete += 1

        first_band = next((band for band in BAND_ORDER if band in band_stats), None)
        first_stats = band_stats[first_band] if first_band else None
        ratios = [band_stats[band]["valid_ratio"] for band in BAND_ORDER if band in band_stats]
        avg_ratio = sum(ratios) / len(ratios) if ratios else None

        status_style = {
            "完整": ST_STATUS_GREEN,
        }.get(status, ST_STATUS_YELLOW if status.startswith(("不完整", "处理中断")) else ST_STATUS_RED)

        if first_stats:
            crs = first_stats["crs"]
            overview_rows.append([
                (sequence, ST_INT), (scene, ST_TEXT_LEFT),
                (meta["satellite"], ST_TEXT_CENTER), (meta["path"], ST_TEXT_CENTER),
                (meta["row"], ST_TEXT_CENTER), (meta["date"], ST_TEXT_CENTER),
                (len(bands), ST_INT), (status, status_style),
                (finite(band_stats["red"]["mean"]) if "red" in band_stats else None, ST_NUM6),
                (finite(band_stats["nir08"]["mean"]) if "nir08" in band_stats else None, ST_NUM6),
                (finite(band_stats["swir16"]["mean"]) if "swir16" in band_stats else None, ST_NUM6),
                (finite(band_stats["swir22"]["mean"]) if "swir22" in band_stats else None, ST_NUM6),
                (first_stats["width"], ST_INT), (first_stats["height"], ST_INT),
                (finite(first_stats["res_x"]), ST_NUM3),
                (finite(first_stats["res_y"]), ST_NUM3),
                (crs["epsg"], ST_TEXT_CENTER), (crs["name"], ST_TEXT_LEFT),
                (crs["method"], ST_TEXT_LEFT), (crs["unit"], ST_TEXT_CENTER),
                (finite(avg_ratio), ST_NUM2),
            ])
        else:
            overview_rows.append([
                (sequence, ST_INT), (scene, ST_TEXT_LEFT),
                (meta["satellite"], ST_TEXT_CENTER), (meta["path"], ST_TEXT_CENTER),
                (meta["row"], ST_TEXT_CENTER), (meta["date"], ST_TEXT_CENTER),
                (0, ST_INT), (status, status_style),
                (None, ST_NUM6), (None, ST_NUM6), (None, ST_NUM6), (None, ST_NUM6),
                (None, ST_INT), (None, ST_INT), (None, ST_NUM3), (None, ST_NUM3),
                (None, ST_TEXT_CENTER), (None, ST_TEXT_LEFT),
                (None, ST_TEXT_LEFT), (None, ST_TEXT_CENTER), (None, ST_NUM2),
            ])

        if first_stats:
            crs = first_stats["crs"]
            left, bottom, right, top = first_stats["bounds"]
            projection_rows.append([
                (sequence, ST_INT), (scene, ST_TEXT_LEFT), (status, ST_TEXT_CENTER),
                (crs["epsg"], ST_TEXT_CENTER), (crs["name"], ST_TEXT_LEFT),
                (crs["method"], ST_TEXT_LEFT), (crs["datum"], ST_TEXT_LEFT),
                (crs["unit"], ST_TEXT_CENTER),
                (finite(crs["central_meridian"]), ST_NUM2),
                (finite(crs["lat_origin"]), ST_NUM2),
                (finite(crs["scale"]), ST_NUM6),
                (finite(crs["false_easting"]), ST_NUM2),
                (finite(crs["false_northing"]), ST_NUM2),
                (finite(first_stats["transform"][0]), ST_NUM3),
                (finite(first_stats["transform"][1]), ST_NUM3),
                (finite(first_stats["res_x"]), ST_NUM3),
                (finite(first_stats["res_y"]), ST_NUM3),
                (finite(left), ST_NUM3), (finite(bottom), ST_NUM3),
                (finite(right), ST_NUM3), (finite(top), ST_NUM3),
                (crs["wkt"], ST_WRAP),
            ])
        else:
            projection_rows.append([
                (sequence, ST_INT), (scene, ST_TEXT_LEFT), (status, ST_TEXT_CENTER),
            ] + [(None, ST_DEFAULT)] * 18 + [(None, ST_WRAP)])

        for band in BAND_ORDER:
            band_stat = band_stats.get(band)
            if not band_stat:
                continue
            label, wavelength = BANDS[band]
            crs = band_stat["crs"]
            band_rows.append([
                (sequence, ST_INT), (scene, ST_TEXT_LEFT),
                (meta["satellite"], ST_TEXT_CENTER), (meta["date"], ST_TEXT_CENTER),
                (band, ST_TEXT_CENTER), (label, ST_TEXT_LEFT),
                (wavelength, ST_TEXT_CENTER),
                (finite(band_stat["min"]), ST_NUM6),
                (finite(band_stat["max"]), ST_NUM6),
                (finite(band_stat["mean"]), ST_NUM6),
                (finite(band_stat["std"]), ST_NUM6),
                (band_stat["count"], ST_INT), (band_stat["total"], ST_INT),
                (finite(band_stat["valid_ratio"]), ST_NUM2),
                (finite(band_stat["res_x"]), ST_NUM3),
                (finite(band_stat["res_y"]), ST_NUM3),
                (crs["epsg"], ST_TEXT_CENTER), (crs["name"], ST_TEXT_LEFT),
            ])

    missing = [scene for scene in scene_names
               if scene_status(scene_map.get(scene, {}), partial, scene) != "完整"]
    notes = [
        [("Landsat 8/9 C2 L2 预处理结果波段汇总说明", ST_TITLE)],
        [],
        [("生成时间", ST_LABEL), (datetime.now().strftime("%Y-%m-%d %H:%M:%S"), ST_DEFAULT)],
        [("预处理结果目录", ST_LABEL), (str(processed_dir), ST_DEFAULT)],
        [("原始景目录", ST_LABEL), (str(raw_dir) if raw_dir else "未使用", ST_DEFAULT)],
        [("原始景数量", ST_LABEL), (f"{expected_count} 景", ST_DEFAULT)],
        [("本表景数量", ST_LABEL), (f"{len(scene_names)} 景", ST_DEFAULT)],
        [("完整景数量", ST_LABEL), (f"{complete} 景", ST_DEFAULT)],
        [("未完整景", ST_LABEL), ("、".join(missing) if missing else "无", ST_DEFAULT)],
        [],
        [("波段与波长", ST_LABEL), ("", ST_DEFAULT)],
        [("B4 红光 (red)", ST_DEFAULT), ("0.64–0.67 µm，30 m", ST_DEFAULT)],
        [("B5 近红外 (nir08)", ST_DEFAULT), ("0.85–0.88 µm，30 m", ST_DEFAULT)],
        [("B6 短波红外1 (swir16)", ST_DEFAULT), ("1.57–1.65 µm，30 m", ST_DEFAULT)],
        [("B7 短波红外2 (swir22)", ST_DEFAULT), ("2.11–2.29 µm，30 m", ST_DEFAULT)],
        [],
        [("反射率来源", ST_LABEL), ("预处理时已按 SR = DN × 0.0000275 − 0.2 转换，并剔除 QA_PIXEL / QA_RADSAT 标记的无效像元；无效值 -9999。", ST_DEFAULT)],
        [("统计口径", ST_LABEL), ("仅统计有效像元，给出最小值、最大值、平均值、标准差和有效像元比例。", ST_DEFAULT)],
        [("景概览反射率", ST_LABEL), ("各波段平均反射率与「波段反射率」表中的“反射率平均值”一致，均按有效像元统计。", ST_DEFAULT)],
        [("分辨率与投影", ST_LABEL), ("直接从预处理 GeoTIFF 元数据读取像元大小、CRS/EPSG、投影参数和完整 WKT。", ST_DEFAULT)],
        [("数据类型", ST_LABEL), ("float32 地表反射率栅格（未做拉伸）。", ST_DEFAULT)],
    ]

    return [
        {
            "name": "景概览",
            "rows": overview_rows,
            "widths": [6, 34, 11, 9, 7, 12, 8, 22, 15, 15, 15, 15, 11, 11, 11, 11, 11, 26, 30, 9, 18],
            "freeze": True,
            "autofilter": True,
        },
        {
            "name": "波段反射率",
            "rows": band_rows,
            "widths": [6, 34, 11, 12, 9, 16, 14, 14, 14, 14, 14, 13, 13, 15, 11, 11, 11, 26],
            "freeze": True,
            "autofilter": True,
        },
        {
            "name": "投影信息",
            "rows": projection_rows,
            "widths": [6, 34, 22, 11, 26, 30, 12, 8, 12, 11, 10, 11, 11, 13, 13, 11, 11, 13, 13, 13, 13, 80],
            "freeze": True,
            "autofilter": True,
            "row_heights": {row: 60 for row in range(2, len(projection_rows) + 1)},
        },
        {
            "name": "说明",
            "rows": notes,
            "widths": [24, 110],
            "freeze": False,
            "autofilter": False,
        },
    ]


# ---------------------------------------------------------------------------
# 入口
# ---------------------------------------------------------------------------

def main() -> int:
    parser = argparse.ArgumentParser(description="导出 Landsat 8/9 L2SP T1 预处理结果的波段反射率、分辨率和投影汇总表")
    parser.add_argument("--processed", type=Path, default=DEFAULT_PROCESSED, help="预处理结果目录")
    parser.add_argument("--raw", type=Path, default=DEFAULT_RAW, help="原始景目录，用于统计总景数和缺失景")
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT, help="输出 xlsx 路径")
    parser.add_argument("--scene", nargs="+", help="只处理指定景（可多个），用于测试")
    parser.add_argument("--workers", type=int, default=4, help="并行读取的波段数，默认 4")
    args = parser.parse_args()

    if not args.processed.is_dir():
        parser.error(f"预处理目录不存在: {args.processed}")

    scene_map, partial = scan_processed(args.processed)
    expected = expected_scenes(args.raw)
    total_expected = len(expected)

    if args.scene:
        wanted = set(args.scene)
        unknown = wanted - set(scene_map) - partial - expected
        if unknown:
            parser.error("未找到这些景: " + ", ".join(sorted(unknown)))
        scene_map = {scene: bands for scene, bands in scene_map.items() if scene in wanted}
        partial = {scene for scene in partial if scene in wanted}
        expected = {scene for scene in expected if scene in wanted}

    scene_names = sorted(set(scene_map) | expected | partial)
    if not scene_names:
        print("没有找到可汇总的景。", file=sys.stderr)
        return 1

    print(f"待汇总景数: {len(scene_names)}；完整景: "
          f"{sum(1 for scene in scene_names if len(scene_map.get(scene, {})) == len(BAND_ORDER))}")
    stats = analyze(scene_map, args.workers)

    sheets = build_report(
        scene_names, scene_map, stats, partial,
        total_expected if total_expected else len(scene_names),
        args.processed, args.raw,
    )
    write_xlsx(args.output, sheets)
    print(f"已生成: {args.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
