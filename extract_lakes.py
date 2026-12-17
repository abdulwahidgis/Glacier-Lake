"""Detect glacial lakes from Sentinel-2 time series (Microsoft Planetary Computer, no account needed)
and update docs/data/lakes.json. Runs monthly via GitHub Actions."""
import os, json, calendar, datetime as dt, warnings
import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree
from pyproj import Transformer
import planetary_computer as pc
from pystac_client import Client
import odc.stac

warnings.filterwarnings("ignore")
AOI = [float(v) for v in os.getenv("AOI", "71.0,34.5,77.5,37.1").split(",")]  # lon_min,lat_min,lon_max,lat_max
BLOCK = float(os.getenv("BLOCK_DEG", "0.5"))
N_MONTHS = int(os.getenv("MONTHS", "2"))          # how many past complete months to (re)process
MNDWI_T = float(os.getenv("MNDWI_T", "0.2"))      # water threshold
MIN_ELEV = float(os.getenv("MIN_ELEV", "2000"))   # m
MAX_SLOPE = float(os.getenv("MAX_SLOPE", "8"))    # degrees
MIN_KM2 = float(os.getenv("MIN_KM2", "0.005"))
MIN_VALID = 0.9                                   # share of clear pixels needed around a lake
RES = 20
OUT = "docs/data/lakes.json"
BAD_SCL = [0, 1, 3, 8, 9, 10, 11]                 # nodata, saturated, shadow, cloud, cirrus, snow
TF = Transformer.from_crs("EPSG:6933", "EPSG:4326", always_xy=True)
CAT = Client.open("https://planetarycomputer.microsoft.com/api/stac/v1", modifier=pc.sign_inplace)


def months_back(n):
    t, out = dt.date.today().replace(day=1), []
    for _ in range(n):
        t = (t - dt.timedelta(days=1)).replace(day=1)
        out.append(t.strftime("%Y-%m"))
    return sorted(out)


def blocks():
    x0, y0, x1, y1 = AOI
    for x in np.arange(x0, x1, BLOCK):
        for y in np.arange(y0, y1, BLOCK):
            yield [round(x, 4), round(y, 4), round(min(x + BLOCK, x1), 4), round(min(y + BLOCK, y1), 4)]


def month_water(bbox, m, gb):
    y, mo = map(int, m.split("-"))
    items = list(CAT.search(collections=["sentinel-2-l2a"], bbox=bbox,
                            datetime=f"{m}-01/{m}-{calendar.monthrange(y, mo)[1]}",
                            query={"eo:cloud_cover": {"lt": 60}}).items())
    if not items:
        return None
    kw = dict(bands=["B03", "B11", "SCL"], groupby="solar_day", chunks={"x": 1024, "y": 1024})
    ds = odc.stac.load(items, geobox=gb, **kw) if gb is not None else \
        odc.stac.load(items, bbox=bbox, crs="EPSG:6933", resolution=RES, **kw)
    off = 1000 if m >= "2022-02" else 0           # processing-baseline 04.00 reflectance offset
    ok = ~ds.SCL.isin(BAD_SCL)
    g = ((ds.B03.astype("float32") - off).clip(min=0) / 1e4).where(ok).median("time", skipna=True).values
    s = ((ds.B11.astype("float32") - off).clip(min=0) / 1e4).where(ok).median("time", skipna=True).values
    valid = np.isfinite(g) & np.isfinite(s) & ((g + s) > 0)
    water = valid & (((g - s) / (g + s + 1e-6)) > MNDWI_T)
    return water, valid, ds.odc.geobox, ds.x.values, ds.y.values


def process_block(bbox, months):
    res, gb, xs, ys = {}, None, None, None
    for m in months:
        r = month_water(bbox, m, gb)
        if r:
            res[m] = (r[0], r[1]); gb, xs, ys = r[2], r[3], r[4]
    if not res:
        return []
    ditems = list(CAT.search(collections=["cop-dem-glo-30"], bbox=bbox).items())
    dem = odc.stac.load(ditems, bands=["data"], geobox=gb, resampling="bilinear").data.mean("time").values.astype("float32")
    gy, gx = np.gradient(dem, RES)
    terrain = (dem > MIN_ELEV) & (np.degrees(np.arctan(np.hypot(gx, gy))) < MAX_SLOPE)
    res = {m: (w & terrain, v) for m, (w, v) in res.items()}
    union = np.any([w for w, _ in res.values()], axis=0)
    lab, n = ndimage.label(union, structure=np.ones((3, 3)))
    if n == 0:
        return []
    objs, sizes = ndimage.find_objects(lab), np.bincount(lab.ravel(), minlength=n + 1)
    cnt = {m: np.bincount(lab[w], minlength=n + 1) for m, (w, _) in res.items()}
    min_px, out = MIN_KM2 * 1e6 / (RES * RES), []
    for i in range(1, n + 1):
        if sizes[i] < min_px:
            continue
        sl = objs[i - 1]
        rr, cc = np.nonzero(lab[sl] == i)
        r, c = rr + sl[0].start, cc + sl[1].start
        lon, lat = TF.transform(float(xs[c].mean()), float(ys[r].mean()))
        sl2 = (slice(max(sl[0].start - 5, 0), sl[0].stop + 5), slice(max(sl[1].start - 5, 0), sl[1].stop + 5))
        ser = {m: round(float(cnt[m][i]) * RES * RES / 1e6, 4) for m, (_, v) in res.items() if v[sl2].mean() >= MIN_VALID}
        if ser:
            out.append({"lat": round(lat, 5), "lon": round(lon, 5), "elev": int(np.nanmean(dem[r, c])), "series": ser})
    return out


def merge(reg, new):
    tree = cKDTree([[l["lon"], l["lat"]] for l in reg]) if reg else None
    for nl in new:
        if tree is not None:
            d, k = tree.query([nl["lon"], nl["lat"]])
            if d < 0.003:                           # ~300 m: same lake
                reg[k]["series"].update(nl["series"]); continue
        nl["id"] = f"GLO_{nl['lon']:.5f}_{nl['lat']:.5f}"
        reg.append(nl)


def main():
    reg = []
    if os.path.exists(OUT):
        d = json.load(open(OUT))
        if not d.get("sample"):
            reg = d["lakes"]
    months = months_back(N_MONTHS)
    print("Months:", months)
    for i, b in enumerate(blocks()):
        try:
            merge(reg, process_block(b, months))
        except Exception as e:                      # one bad block must not stop the run
            print("block failed", b, e)
        print(f"block {i} done, lakes so far: {len(reg)}", flush=True)
    allm = sorted({m for l in reg for m in l["series"]})
    json.dump({"updated": dt.datetime.utcnow().strftime("%Y-%m-%d"), "months": allm, "lakes": reg},
              open(OUT, "w"), separators=(",", ":"))
    print("Saved", len(reg), "lakes")


if __name__ == "__main__":
    main()
