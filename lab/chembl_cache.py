"""Single cached fetcher for ChEMBL actives, shared by every script here.

Caches were previously written by lab/noise_control.py and lab/viability_multi.py
independently, with two different filenames and two different truncation bugs. Any
script that needed them just opened the file and crashed (or worse, silently
skipped a target). One module, one cache, one place to fix a bug.

Cache files are gitignored (regenerable). Every caller must tolerate a cold cache:
fetch_cached() downloads on demand.
"""
import json
import os
import urllib.request

BASE = "https://www.ebi.ac.uk/chembl/api/data"
RESULTS = "results"


def _path(target, cut):
    return os.path.join(RESULTS, f"kicache_{target}_{cut}.json")


def fetch_cached(target, cut=100.0, max_pages=4):
    """Return sorted unique SMILES for a target with standard Ki <= cut.

    max_pages is a guard on the API loop, not a truncation of the data: ChEMBL
    returns 1000 records per page, so 4 pages = 4000 activities. The earlier
    limit=1200 bug stopped after 1.2 pages and silently truncated the largest
    targets (A2A 486 instead of 1218), which biased maxTanimoto DOWN and the left
    tail UP -- i.e. toward the hypothesis. Never truncate a set you compute a
    maximum over.
    """
    p = _path(target, cut)
    if os.path.exists(p):
        return json.load(open(p))
    out, offset = [], 0
    for _ in range(max_pages):
        q = (f"{BASE}/activity.json?target_chembl_id={target}"
             f"&standard_type=Ki&limit=1000&offset={offset}")
        try:
            with urllib.request.urlopen(q, timeout=60) as r:
                d = json.load(r)
        except Exception as e:
            print(f"    [fetch {target}: {e}]")
            break
        acts = d.get("activities", [])
        if not acts:
            break
        for a in acts:
            v, smi = a.get("standard_value"), a.get("canonical_smiles")
            if v is None or not smi:
                continue
            try:
                v = float(v)
            except (TypeError, ValueError):
                continue
            if v <= cut:
                out.append(smi)
        if not d.get("page_meta", {}).get("next"):
            break
        offset += 1000
    out = sorted(set(out))
    os.makedirs(RESULTS, exist_ok=True)
    json.dump(out, open(p, "w"))
    return out


def total_activities(target):
    """Total affinity records ChEMBL holds for the target (exploration proxy)."""
    try:
        q = f"{BASE}/activity.json?target_chembl_id={target}&limit=1"
        with urllib.request.urlopen(q, timeout=60) as r:
            d = json.load(r)
        return int(d.get("page_meta", {}).get("total_count", 0))
    except Exception:
        return 0


def fetch_band(target, lo=None, hi=None, cap=900, max_pages=8, cut_name=""):
    """SMILES of ChEMBL Ki records in a value band [lo, hi] (nM).

    Used to build ACTIVE (lo=None, hi=100) and INACTIVE (lo=10000) sets. Unlike
    fetch_cached this samples randomly with a fixed seed after downloading, because
    the API returns pages in arbitrary order: taking the first N pages would be a
    systematic (not random) subset of the target's chemistry.
    """
    import random

    p = os.path.join(RESULTS, f"band_{target}_{cut_name}.json")
    if os.path.exists(p):
        return json.load(open(p))

    seen, smis = set(), []
    for page in range(max_pages):
        q = (f"{BASE}/activity.json?target_chembl_id={target}"
             f"&standard_type=Ki&standard_units=nM&limit=1000&offset={page * 1000}")
        if hi is not None:
            q += f"&standard_value__lte={hi}"
        if lo is not None:
            q += f"&standard_value__gte={lo}"
        try:
            with urllib.request.urlopen(q, timeout=90) as r:
                d = json.load(r)
        except Exception as e:
            print(f"    [band {target} page {page}: {e}]")
            break
        acts = d.get("activities", [])
        if not acts:
            break
        for a in acts:
            v, smi = a.get("standard_value"), a.get("canonical_smiles")
            if v is None or not smi or smi in seen:
                continue
            try:
                v = float(v)
            except (TypeError, ValueError):
                continue
            if hi is not None and v > hi:
                continue
            if lo is not None and v < lo:
                continue
            seen.add(smi)
            smis.append(smi)
        if not d.get("page_meta", {}).get("next"):
            break

    smis = sorted(seen)
    if len(smis) > cap:
        rng = random.Random(20261216)
        smis = sorted(rng.sample(smis, cap))
    os.makedirs(RESULTS, exist_ok=True)
    json.dump(smis, open(p, "w"))
    return smis
