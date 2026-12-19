r"""Build the planet pool and the stratified sample, following selection/CRITERIA.md exactly.

Run: .venv\Scripts\python.exe selection\build_sample.py
Network: NASA Exoplanet Archive TAP (once, cached) and MAST through lightkurve (once per host, cached).
"""
import re
import io
import urllib.parse
import urllib.request
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "selection"
TABLE4 = ROOT / "data/literature/ivshina_winn2022_table4.csv"
ARCHIVE_CACHE = OUT / "nasa_pscomppars_transiting.csv"
TESS_CACHE = OUT / "tess_120s_sectors.csv"

TIME_OK = {"BJD_TDB", "BJD TDB", "BJD_TT"}
BJD_2016 = 2457388.5
BJD_2018 = 2458119.5
ANALYSED = ["WASP-018", "WASP-019", "WASP-012", "WASP-004", "WASP-043", "HAT-P-12", "TrES-1"]
N_NEW = 23
# 2026-12-20: the user extended the sample to the whole pool (CRITERIA.md, "Extension"). With --all the same
# rule and the same random stream continue past 23 until the pool is used up, so draws 1-23 are unchanged.
if "--all" in __import__("sys").argv:
    N_NEW = 10**6
P_EDGES = [0, 1.5, 3, 10.0001]
T_EDGES = [0, 5500, 6250, 1e6]


def norm(name):
    """'WASP-004' -> 'wasp-4', 'CoRoT-01' -> 'corot-1', 'HD_097658' -> 'hd97658', 'KELT-4 A' -> 'kelt-4a'."""
    s = str(name).strip().lower().replace(" ", "").replace("_", "")
    return re.sub(r"(?<=\D)0+(?=\d)", "", s)          # leading zeros of a number only


# ---------------------------------------------------------------- table4: counts and implied period
t4 = pd.read_csv(TABLE4)
t4["ref"] = t4["Reference"].astype(str).str.strip()
t4["ok"] = t4["Time System"].isin(TIME_OK) & (t4["ref"] != "This work")
rows = []
for sys_name, g in t4.groupby("System"):
    ok = g[g["ok"]]
    allpts = g[g["Time System"] != "Time System"]
    E, T = allpts["Orbit number"].to_numpy(float), allpts["T_mid"].to_numpy(float)
    P_t4 = np.polyfit(E, T, 1)[0] if len(np.unique(E)) >= 2 else np.nan
    rows.append({"system": sys_name, "n_rows": len(g), "n_counted": len(ok),
                 "first_counted_bjd": ok["T_mid"].min() if len(ok) else np.nan, "P_table4": P_t4})
pool = pd.DataFrame(rows)

# ---------------------------------------------------------------- NASA Exoplanet Archive (cached)
if not ARCHIVE_CACHE.exists():
    q = ("select pl_name,hostname,pl_orbper,pl_radj,pl_bmassj,pl_ratdor,pl_imppar,st_teff,st_logg,st_met,"
         "st_rad,st_mass,sy_tmag,tic_id,ra,dec from pscomppars where tran_flag=1")
    url = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?" + urllib.parse.urlencode({"query": q, "format": "csv"})
    with urllib.request.urlopen(url, timeout=120) as r:
        ARCHIVE_CACHE.write_bytes(r.read())
arc = pd.read_csv(ARCHIVE_CACHE)
arc["host_norm"] = arc["hostname"].map(norm)
arc["host_key"] = arc["host_norm"].str.replace(r"a$", "", regex=True)   # 'kelt-4a' -> 'kelt-4' (component A)


def match(row):
    """Archive planet of this host with the period closest to the table4 period (within 0.1 %)."""
    k0 = norm(row.system)
    keys = [k0, re.sub(r"a$", "", k0), re.sub(r"[bc]$", "", k0)]   # 'tres-2a' -> 'tres-2', 'wasp-47b' -> 'wasp-47'
    for k in dict.fromkeys(keys):
        c = arc[(arc["host_norm"] == k) | (arc["host_key"] == k)]
        if not len(c):
            continue
        if np.isfinite(row.P_table4):
            j = (c["pl_orbper"] - row.P_table4).abs().idxmin()
            if abs(c.loc[j, "pl_orbper"] - row.P_table4) / row.P_table4 < 1e-3:
                return c.loc[j]
        elif len(c) == 1:                                # one table4 row, no period: unique planet only
            return c.iloc[0]
    return None


cols = ["pl_name", "hostname", "pl_orbper", "pl_radj", "pl_bmassj", "pl_ratdor", "pl_imppar",
        "st_teff", "st_logg", "st_met", "st_rad", "st_mass", "sy_tmag", "tic_id"]
m = [match(r) for r in pool.itertuples()]
for col in cols:
    pool[col] = [x[col] if x is not None else np.nan for x in m]
pool["c1_matched"] = pool["pl_name"].notna()
pool["c2_giant"] = pool["pl_radj"] >= 0.5
pool["c3_period"] = pool["pl_orbper"] <= 10
pool["c7_values"] = pool["pl_orbper"].notna() & pool["st_teff"].notna()


def apply(nmin, bjd_before):
    pool["c4_times"] = pool["n_counted"] >= nmin
    pool["c5_baseline"] = pool["first_counted_bjd"] < bjd_before
    return pool[["c1_matched", "c2_giant", "c3_period", "c4_times", "c5_baseline", "c7_values"]].all(axis=1)


# ---------------------------------------------------------------- TESS 120-s sectors (cached, only for candidates)
pre = apply(15, BJD_2018)                                 # widest fallback: query every host that could enter
tess = pd.read_csv(TESS_CACHE) if TESS_CACHE.exists() else pd.DataFrame(columns=["hostname", "n_sectors", "sectors", "error"])
tess = tess[tess["error"].fillna("") == ""]                # failed searches are retried, never kept as "0 sectors"
tic = dict(zip(pool["hostname"], pool["tic_id"]))
todo = sorted(set(pool.loc[pre, "hostname"]) - set(tess["hostname"]))
if todo:
    import lightkurve as lk
    new = []
    for i, h in enumerate(todo, 1):
        rec = {"hostname": h, "n_sectors": 0, "sectors": "", "error": ""}
        for name in [h, tic.get(h), tic.get(h)]:           # host name, then TIC id (twice: MAST timeouts)
            if not isinstance(name, str):
                continue
            try:
                sr = lk.search_lightcurve(name, mission="TESS", author="SPOC", exptime=120)
                secs = sorted(set(int(x.split()[-1]) for x in sr.mission)) if len(sr) else []
                rec.update(n_sectors=len(secs), sectors=" ".join(map(str, secs)), error="")
                break
            except Exception as err:
                rec["error"] = f"{name}: {str(err)[:70]}"
        new.append(rec)
        print(f"TESS search {i}/{len(todo)}: {h} -> {rec['n_sectors']} sectors {rec['error']}", flush=True)
    tess = pd.concat([tess, pd.DataFrame(new)], ignore_index=True)
    tess.to_csv(TESS_CACHE, index=False)
pool = pool.merge(tess[["hostname", "n_sectors", "sectors", "error"]], on="hostname", how="left")
pool["c6_tess"] = pool["n_sectors"].fillna(0) >= 2

# ---------------------------------------------------------------- pool, with the pre-decided fallback
for label, nmin, before in [("as written", 20, BJD_2016), ("fallback 1: >= 15 times", 15, BJD_2016),
                            ("fallback 2: >= 15 times, before 2018", 15, BJD_2018)]:
    pool["in_pool"] = apply(nmin, before) & pool["c6_tess"]
    print(f"Pool ({label}): {pool['in_pool'].sum()} planets")
    if pool["in_pool"].sum() >= 40:
        break
pool["criteria_used"] = label
pool.to_csv(OUT / "pool.csv", index=False)
print("TESS searches that failed:", int((tess["error"].fillna("") != "").sum()))

# ---------------------------------------------------------------- stratified random draw
P = pool[pool["in_pool"]].copy()
P["p_bin"] = pd.cut(P["pl_orbper"], P_EDGES, right=False, labels=["P<1.5", "1.5-3", "3-10"])
P["t_bin"] = pd.cut(P["st_teff"], T_EDGES, right=False, labels=["<5500", "5500-6250", ">=6250"])
P["cell"] = P["p_bin"].astype(str) + " | " + P["t_bin"].astype(str)
cells = [f"{p} | {t}" for p in ["P<1.5", "1.5-3", "3-10"] for t in ["<5500", "5500-6250", ">=6250"]]

done = P[P["system"].isin(ANALYSED)].assign(selected_by="literature", draw_order=0)
missing = sorted(set(ANALYSED) - set(done["system"]))
if missing:
    print("Already analysed but not in the pool (kept in the project, outside the sample):", missing)
left = P[~P["system"].isin(ANALYSED)]
count = {c: int((done["cell"] == c).sum()) for c in cells}
rng = np.random.default_rng(42)
drawn = []
for k in range(1, N_NEW + 1):
    open_cells = [c for c in cells if (left["cell"] == c).any()]
    if not open_cells:
        break
    c = min(open_cells, key=lambda x: (count[x], cells.index(x)))
    cand = left[left["cell"] == c].sort_values("system")
    pick = cand.iloc[rng.integers(len(cand))]
    drawn.append(pick.to_dict() | {"selected_by": "draw", "draw_order": k})
    left = left.drop(pick.name)
    count[c] += 1

sample = pd.concat([done, pd.DataFrame(drawn)], ignore_index=True)
keep = ["draw_order", "selected_by", "system", "pl_name", "cell", "pl_orbper", "pl_radj", "pl_bmassj", "st_teff",
        "st_logg", "st_met", "sy_tmag", "n_counted", "n_sectors", "sectors"]
sample[keep].to_csv(OUT / "sample.csv", index=False)

print("\nPlanets per cell (literature + draw):")
print(sample.groupby("cell")["selected_by"].value_counts().unstack(fill_value=0).reindex(cells, fill_value=0))
print("\nPool per cell:")
print(P["cell"].value_counts().reindex(cells, fill_value=0))
print("\nSample:")
print(sample[["draw_order", "selected_by", "pl_name", "cell", "pl_orbper", "st_teff", "n_counted", "n_sectors"]].to_string(index=False))
