#!/usr/bin/env python3
"""Year-bin M v4: 3 early merged bins (including pre-2000); weight 0.5/0.5;
M2 effective = M2_norm^2."""
import csv, gzip, json, math, os, sys, time
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor

B = "/data2/temgroup/10.zhanganyun/six_species_final"
SCRIPT_DIR = "/data2/temgroup/10.zhanganyun/flashMGEpipeline/scripts"
sys.path.insert(0, SCRIPT_DIR)
import compute_M as cm  # noqa: E402

SPECIES = ["ecoli", "kpneumoniae", "saureus", "abaumannii", "paeruginosa", "efaecium"]
GROUPS = ["pre2000-2011", "2012-2014", "2015-2016"] + [str(y) for y in range(2017, 2026)]
M2_REF = 37.30057662895006
POWER = 2.0

def group_of(y):
    if y < 2012:
        return "pre2000-2011"
    if y <= 2014:
        return "2012-2014"
    if y <= 2016:
        return "2015-2016"
    if y <= 2025:
        return str(y)
    return None  # 2026 copied from 2025

def load_years():
    year = {}
    with open(os.path.join(B, "lists", "genome_year.tsv"), newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            year[r["genome_id"]] = (int(r["year"]), r["species_key"])
    return year

def presence_worker(args):
    key, gid = args
    base = os.path.join(B, "results", "mge", key, gid)
    pres = set()
    for c, s, e, t in cm.parse_isfinder(os.path.join(base, "isfinder.tsv")):
        pres.add(t)
    for c, s, e, t in cm.parse_ice(os.path.join(base, "ice_out", "ICE_details.tsv")):
        pres.add(t)
    pl_types, _ = cm.parse_plasmid(base)
    pres.update(pl_types)
    for c, s, e, t in cm.parse_integron(base):
        pres.add(t)
    for c, s, e, t in cm.parse_comp(os.path.join(base, "comp_tn.tsv")):
        pres.add(t)
    for c, s, e, t in cm.parse_tn3(os.path.join(base, "tn3_out", "genome.txt")):
        pres.add(t)
    return gid, list(pres)

def rankdata(vals):
    idx = sorted(range(len(vals)), key=lambda i: vals[i])
    ranks = [0.0] * len(vals)
    i = 0
    while i < len(vals):
        j = i + 1
        while j < len(vals) and vals[idx[j]] == vals[idx[i]]:
            j += 1
        avg = (i + 1 + j) / 2.0
        for k in range(i, j):
            ranks[idx[k]] = avg
        i = j
    return ranks

def corr(xs, ys):
    n = len(xs)
    if n < 3:
        return None
    mx = sum(xs) / n; my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs); syy = sum((y - my) ** 2 for y in ys)
    if sxx <= 0 or syy <= 0:
        return None
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / math.sqrt(sxx * syy)

def spearman(xs, ys):
    return corr(rankdata(xs), rankdata(ys))

def main():
    t0 = time.time()
    year_map = load_years()
    est_group = {}
    arg_group = {}
    for gid, (y, key) in year_map.items():
        g = group_of(y)
        if g is not None:
            est_group[gid] = g
            arg_group[gid] = g
        elif y == 2026:
            arg_group[gid] = "2025"
    print("genomes", len(year_map), "est", len(est_group), flush=True)

    tasks = [(key, gid) for gid, (y, key) in year_map.items() if gid in est_group]
    N_sg = Counter()
    for gid, g in est_group.items():
        y, key = year_map[gid]
        N_sg[(key, g)] += 1
    type_gsp = defaultdict(Counter)
    type_group_genomes = defaultdict(Counter)
    type_group_sp = defaultdict(lambda: defaultdict(set))
    with ProcessPoolExecutor(max_workers=64) as ex:
        for gid, pres in ex.map(presence_worker, tasks, chunksize=100):
            g = est_group[gid]
            y, key = year_map[gid]
            for t in pres:
                type_gsp[t][(g, key)] += 1
                type_group_genomes[t][g] += 1
                type_group_sp[t][g].add(key)
    print("presence", round(time.time() - t0, 1), flush=True)

    m2 = defaultdict(lambda: defaultdict(set))
    m2_arg_genomes = defaultdict(set)
    ctx_path = os.path.join(B, "M_scores", "arg_mge_context.tsv.gz")
    with gzip.open(ctx_path, "rt") as f:
        next(f)
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 8:
                continue
            gid = p[0]; cls = p[3]; mt = p[7]
            if gid not in est_group or not mt:
                continue
            g = est_group[gid]
            for t in set(mt.split(";")):
                m2[(g, t)][cls].add(gid)
                m2_arg_genomes[(g, t)].add(gid)
    print("m2", round(time.time() - t0, 1), flush=True)

    global_M = {}
    with open(os.path.join(B, "M_scores", "mge_type_M_scores.tsv"), newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            m1g = float(r["M1_norm"]); m2g = float(r["M2_norm"])
            global_M[r["mge_type"]] = {
                "M1": m1g, "M2": m2g,
                "Mprimary": 1 + 0.5 * m1g + 0.5 * (m2g ** POWER),
                "low": int(r["M2_low_evidence"]),
                "n": int(r["n_genomes"]),
            }

    rows = []
    by_group = {}
    for g in GROUPS:
        types = set(t for t, c in type_group_genomes.items() if c.get(g, 0) > 0)
        types.update(t for (gg, t) in m2 if gg == g)
        g_rows = []
        for t in sorted(types):
            n_g = type_group_genomes[t].get(g, 0)
            n_sp = len(type_group_sp[t].get(g, set()))
            m1_raw = 0.0
            for s in SPECIES:
                N = N_sg.get((s, g), 0)
                if N > 0:
                    m1_raw += type_gsp[t].get((g, s), 0) / N
            m1_norm = m1_raw / 6.0
            cmap = m2.get((g, t), {})
            counts = {c: len(gids) for c, gids in cmap.items()}
            K = len(counts); n_events = sum(counts.values())
            H = 0.0
            if n_events > 0:
                H = -sum((v / n_events) * math.log(v / n_events) for v in counts.values() if v > 0)
            m2_raw = K * H
            n_arg_g = len(m2_arg_genomes.get((g, t), ()))
            low_ev = (n_g < 20) or (n_arg_g < 5)
            m2_norm = 0.0 if low_ev else min(1.0, m2_raw / M2_REF)
            m2_pow = m2_norm ** POWER
            gg = global_M.get(t)
            low_global = gg["low"] if gg else 1
            m2_ge = 0.0 if low_global else min(1.0, m2_raw / M2_REF)
            r = {
                "period": g, "mge_type": t, "mge_class": t.split(":", 1)[0],
                "n_genomes": n_g, "n_species": n_sp,
                "M1_raw": round(m1_raw, 8), "M1_norm": round(m1_norm, 8),
                "K_classes": K, "n_arg_genomes": n_arg_g, "shannon": round(H, 8),
                "M2_raw": round(m2_raw, 8), "M2_norm": round(m2_norm, 8),
                "M2_low_evidence": int(low_ev),
                "M2_norm_global_ev": round(m2_ge, 8),
                "M2_norm_pow2": round(m2_pow, 8),
                "M_T": round(1 + 0.5 * m1_norm + 0.5 * m2_pow, 8),
                "M_T_global": round(gg["Mprimary"], 8) if gg else "",
                "source_period": g,
            }
            rows.append(r); g_rows.append(r)
        by_group[g] = g_rows

    # 2026 copy 2025
    n2026 = sum(1 for gid, (y, key) in year_map.items() if y == 2026)
    for r in by_group.get("2025", []):
        rr = dict(r)
        rr["period"] = "2026"
        rr["source_period"] = "2025"
        rr["n_genomes"] = n2026
        rr["n_species"] = 0
        rows.append(rr)
        by_group.setdefault("2026", []).append(rr)

    out_dir = os.path.join(B, "M_scores_yearly_v4")
    os.makedirs(out_dir, exist_ok=True)
    cols = ["period", "mge_type", "mge_class", "n_genomes", "n_species",
            "M1_raw", "M1_norm", "K_classes", "n_arg_genomes", "shannon",
            "M2_raw", "M2_norm", "M2_low_evidence", "M2_norm_global_ev", "M2_norm_pow2",
            "M_T", "M_T_global", "source_period"]
    with open(os.path.join(out_dir, "mge_type_M_scores_yearly_v4.tsv"), "w", newline="") as fo:
        w = csv.DictWriter(fo, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows: w.writerow(r)

    Mlookup = {}
    for r in rows:
        Mlookup[(r["period"], r["mge_type"])] = r

    # ARGM summaries for primary formula
    hits = defaultdict(lambda: {"primary": []})
    with gzip.open(ctx_path, "rt") as f:
        next(f)
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 9: continue
            gid = p[0]
            if gid not in arg_group: continue
            g = arg_group[gid]; mt = p[7]
            if mt:
                vals = []
                for t in set(mt.split(";")):
                    r = Mlookup.get((g, t))
                    if r:
                        vals.append(float(r["M_T"]))
                m = max(vals) if vals else 1.0
            else:
                m = 1.0
            hits[g]["primary"].append(m)
    argm_rows = []
    for g in GROUPS + ["2026"]:
        d = hits.get(g)
        if not d or not d["primary"]: continue
        n = len(d["primary"])
        def st(vals):
            vs = sorted(vals)
            return {"frac_gt1": round(sum(1 for x in vals if x > 1) / n, 6),
                    "mean": round(sum(vals) / n, 6),
                    "median": round(vs[(n - 1) // 2], 6),
                    "p90": round(vs[int((n - 1) * 0.9)], 6),
                    "max": round(vs[-1], 6)}
        argm_rows.append({"period": g, "n_hits": n, "ARGM": st(d["primary"])})
    with open(os.path.join(out_dir, "argm_yearly_v4_summary.json"), "w") as fo:
        json.dump(argm_rows, fo, indent=2)

    summary = {
        "groups": GROUPS + ["2026"],
        "method": "3 early merged bins incl pre-2000: <2012, 2012-2014, 2015-2016; 2017-2025 annual; 2026 copies 2025. M_T=1+0.5*M1_norm+0.5*(M2_norm^2).",
        "period_counts": {},
        "correlations_vs_global": {},
    }
    for g in GROUPS + ["2026"]:
        rs = by_group.get(g, [])
        if g == "pre2000-2011":
            ngen = sum(1 for gid in est_group if est_group[gid] == g)
        elif g == "2026":
            ngen = n2026
        else:
            ngen = sum(1 for gid in est_group if est_group[gid] == g)
        summary["period_counts"][g] = ngen
        if not rs: continue
        common = [r for r in rs if r["M_T_global"] != ""]
        summary["correlations_vs_global"][g] = {
            "n_types": len(rs), "n_common": len(common),
            "spearman": spearman([float(r["M_T_global"]) for r in common], [float(r["M_T"]) for r in common]),
            "mad": round(sum(abs(float(r["M_T"]) - float(r["M_T_global"])) for r in common) / len(common), 6) if common else None,
            "M2_positive": sum(1 for r in rs if float(r["M2_norm"]) > 0),
        }
    with open(os.path.join(out_dir, "yearly_M_v4_summary.json"), "w") as fo:
        json.dump(summary, fo, indent=2)
    print("DONE", round(time.time() - t0, 1), flush=True)

if __name__ == "__main__":
    main()
