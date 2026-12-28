"""镶嵌与 NDVI 共用的地区名、年份和月份窗口。"""
import argparse
import re


def parse_season(value):
    """单月、连续月份和跨年窗口都转换为 MM-MM。"""
    match = re.fullmatch(r"([0-9]{1,2})(?:[-_]([0-9]{1,2}))?", value)
    if not match:
        raise argparse.ArgumentTypeError("月份示例为 07、04-06 或 11-02")
    first, last = int(match[1]), int(match[2] or match[1])
    if not (1 <= first <= 12 and 1 <= last <= 12):
        raise argparse.ArgumentTypeError("月份必须在 1 至 12 之间")
    return f"{first:02d}-{last:02d}"


def add_period_args(parser):
    parser.add_argument("--region", default="Henan", help="输出地区名，默认 Henan")
    parser.add_argument("--year", type=int, help="单个起始年份")
    parser.add_argument("--start-year", type=int, help="批量起始年份，默认 1994")
    parser.add_argument("--end-year", type=int, help="批量结束年份，默认 2024")
    parser.add_argument("--season", type=parse_season, action="append",
                        help="可重复指定，如 --season 04-06 --season 11-02，默认 05-06 和 09-10")


def periods(parser, args):
    """时段按起始年命名。限制地区名字符，避免将其解释为路径。"""
    if not re.fullmatch(r"[\w-]+", args.region):
        parser.error("--region 只能包含文字、数字、下划线或连字符")
    if args.year is not None and (args.start_year is not None or args.end_year is not None):
        parser.error("--year 不能和年份范围同时使用")
    first = 1994 if args.start_year is None else args.start_year
    last = 2024 if args.end_year is None else args.end_year
    if args.year is not None:
        first = last = args.year
    if not 1000 <= first <= last <= 9998:
        parser.error("请检查四位起止年份，结束年份不能早于起始年份")
    seasons = dict.fromkeys(args.season or ("05-06", "09-10"))
    return [(y, s) for y in range(first, last + 1) for s in seasons]


def months(year, season):
    """返回本期实际覆盖的 YYYYMM，跨年时将后半段归入下一年。"""
    start, end = map(int, season.split("-"))
    for offset in range((end - start) % 12 + 1):
        extra, month = divmod(start - 1 + offset, 12)
        yield f"{year + extra:04d}{month + 1:02d}"


def prefix(region, year, season):
    return f"{region}_Landsat_{year}_{season.replace('-', '_')}"
