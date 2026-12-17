"""GLOF screening index (0-100). Transparent weighted score; edit W / DAM to taste."""
import math
W = {"growth": .30, "ice": .20, "slope": .15, "dam": .20, "size": .15}
DAM = {"moraine": 1.0, "ice": 1.0, "landslide": .8, "bedrock": .2}   # unknown -> 0.5
clip = lambda x: max(0.0, min(1.0, x))


def growth(series):
    """% area change, latest month vs the same calendar month of an earlier year (removes seasonality)."""
    k = sorted(series)
    same = [m for m in k[:-1] if m[5:] == k[-1][5:]]
    if not same or series[same[0]] <= 0:
        return None
    return (series[k[-1]] - series[same[0]]) / series[same[0]] * 100


def risk(lake, dam=None):
    s = lake["series"]; area = s[sorted(s)[-1]]; g = growth(s)
    c = {"growth": None if g is None else clip(g / 100),
         "ice": None if lake.get("ice") is None else clip(lake["ice"] / 0.3),
         "slope": None if lake.get("slope") is None else clip((lake["slope"] - 10) / 25),
         "dam": DAM.get(dam, 0.5),
         "size": clip(math.log10(area / 0.01) / 2) if area > 0 else 0}
    used = {k: v for k, v in c.items() if v is not None}
    score = 100 * sum(W[k] * v for k, v in used.items()) / sum(W[k] for k in used)
    return {"risk": round(score), "risk_class": "High" if score >= 60 else "Medium" if score >= 35 else "Low",
            "comps": {k: None if v is None else round(v, 2) for k, v in c.items()},
            "growth_pct": None if g is None else round(g, 1), "dam_type": dam or "unknown"}
