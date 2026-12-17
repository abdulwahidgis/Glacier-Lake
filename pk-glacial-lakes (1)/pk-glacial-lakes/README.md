# Pakistan Glacial Lake Observatory (auto-updating)

Detects glacial lakes from **Sentinel-2 time series** (free, via Microsoft Planetary Computer, no account/API key) and
shows them on a web dashboard. GitHub updates everything automatically every month.

## One-time setup (about 10 minutes)
1. Create a free account at github.com, then **New repository** (public), e.g. `pk-glacial-lakes`.
2. Upload everything in this folder (keep the folder structure, including the hidden `.github` folder).
3. Repo **Settings → Pages → Build from branch → `main` / `/docs` → Save**. Your dashboard URL appears there.
4. Repo **Actions** tab → **Update glacial lakes → Run workflow**, set months to `13` for the first run (needed so each lake has a same-month comparison from a year earlier).
   Takes roughly 1-5 hours. When finished, `docs/data/lakes.json` is replaced with real detections (sample banner disappears).
5. Done. It runs by itself on the 5th of every month.

## Weekly instead of monthly
Edit the cron line in `.github/workflows/update.yml` to `"0 3 * * 1"` and keep `months` at 2.
(Clouds mean most lakes only get a clean reading about once a month in summer; winter snow cover limits detection.)

## Settings (env vars in the workflow or defaults in `pipeline/extract_lakes.py`)
`AOI` area (default: Karakoram/Hindu Kush/NW Himalaya 71-77.5E, 34.5-37.1N), `MNDWI_T` (0.2), `MIN_ELEV` (2000 m),
`MAX_SLOPE` (8°), `MIN_KM2` (0.005). To cover southern/eastern high areas, widen `AOI`.

## Method
Monthly cloud-masked (SCL) median composite -> MNDWI=(Green-SWIR1)/(Green+SWIR1) -> threshold -> Copernicus DEM mask
(elevation, slope) -> connected components = lakes -> area per month. Lakes are matched to earlier runs within ~300 m.

## Known limits
- Lakes crossing a 0.5° processing block edge can be split in two; ice-covered or turbid lakes can be missed; cast shadows,
  and wet debris may give false lakes. Review results before operational use.
- Hazard level is a simple growth proxy, not a GLOF risk model.

## GLOF risk score and regions
Each lake gets a 0-100 **screening index** (Low < 35, Medium 35-60, High >= 60) in `pipeline/risk.py`:
area growth year-on-year (30%), ice/glacier proximity within 1.5 km, from Sentinel-2 snow/ice class in Jul-Oct (20%),
surrounding slope (15%), dam type (20%), lake size (15%). Missing inputs are skipped and the rest re-weighted.
- **Dam type** cannot be detected reliably from imagery. Add known lakes to `docs/data/lake_attributes.csv`
  (`name,lat,lon,dam_type` with moraine / ice / landslide / bedrock; matched within ~1 km). Unlisted lakes count as "unknown" (0.5).
- **Regions** (Gilgit-Baltistan, Khyber Pakhtunkhwa, Azad Kashmir) come from open geoBoundaries data fetched at each run; if
  that download fails, lakes show no region until the next run. Boundaries are indicative only.
- Not included: lake volume/depth, downstream villages and infrastructure, glacier surge status. This is a prioritisation tool, not a hazard assessment.
