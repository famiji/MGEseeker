#!/usr/bin/env python3
import argparse, csv, gzip, json, math, os, re, sys, time
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor

B = "/data2/temgroup/10.zhanganyun/six_species_final"
SPECIES = ["ecoli", "kpneumoniae", "saureus", "abaumannii", "paeruginosa", "efaecium"]
MIN_CLUSTER = 10
EPS = 1e-12

# ---- global maps loaded in main and inherited by workers ----
G2K = {}
PHENO = {}       # resfinder code -> class
HC10 = {}        # genome_id -> cluster id (within species)
CLUSTER_SIZES = {}  # (species, cluster) -> n genomes
SPECIES_TOTAL = Counter()

def load_meta():
    global G2K, PHENO, HC10, CLUSTER_SIZES, SPECIES_TOTAL
    with open(B + "/lists/all_80504.tsv", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            G2K[r["genome_id"]] = r["species_key"]
    with open(B + "/resfinder_phenotypes.txt", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            PHENO[r["Gene_accession no."].strip()] = r["Class"].strip()
    for key in SPECIES:
        idm = {}
        with open(f"{B}/results/hiercc/{key}_id_map.tsv", newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                idm[r["profile_id"]] = r["genome_id"]
        with gzip.open(f"{B}/results/hiercc/{key}_hc.HierCC.gz", "rt") as f:
            hdr = f.readline().rstrip("\n").split("\t")
            li = hdr.index("HC10")
            for line in f:
                p = line.rstrip("\n").split("\t")
                gid = idm[p[0]]
                cl = p[li]
                HC10[gid] = cl
                CLUSTER_SIZES[(key, cl)] = CLUSTER_SIZES.get((key, cl), 0) + 1
                SPECIES_TOTAL[key] += 1
    print("meta loaded", len(G2K), len(PHENO), len(HC10), flush=True)

def parse_isfinder(path):
    out = []
    try:
        with open(path) as f:
            for line in f:
                if line.startswith("#") or not line.strip():
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < 6:
                    continue
                try:
                    s, e = int(p[2]), int(p[3])
                except:
                    continue
                gene = p[5].strip()
                fam = p[14].strip() if len(p) > 14 and p[14].strip() else ""
                typ = gene if gene and gene != "-" else (fam or "NA")
                out.append((p[1], min(s, e), max(s, e), f"IS:{typ}"))
    except FileNotFoundError:
        pass
    return out

def parse_ice(path):
    out = []
    try:
        with open(path) as f:
            f.readline()
            for line in f:
                if not line.strip():
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < 7:
                    continue
                loc = p[2]
                m = re.match(r"^(.+):\((\d+)\.\.(\d+)\)$", loc) or re.match(r"^(.+):(\d+)\.\.(\d+)$", loc)
                if not m:
                    continue
                contig, s, e = m.group(1), int(m.group(2)), int(m.group(3))
                mge = p[1]
                mc = re.search(r"_(ICE|IME|AICE|rICE)_\d+$", mge)
                mclass = mc.group(1) if mc else "ICE"
                relax = p[5].strip() or "-"
                systems = p[6].strip() or "-"
                out.append((contig, min(s, e), max(s, e), f"ICE:{mclass}|{relax}|{systems}"))
    except FileNotFoundError:
        pass
    return out

def parse_plasmid(base):
    rows = []
    contigs = defaultdict(set)
    path = os.path.join(base, "plasmid_typing.tsv")
    try:
        with open(path, newline="") as f:
            header = f.readline().rstrip("\n").lstrip("#").split("\t")
            idx = {h: i for i, h in enumerate(header)}
            for line in f:
                if not line.strip():
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < len(header):
                    p += [""] * (len(header) - len(p))
                ptype = p[idx["plsdb_type"]].strip() if "plsdb_type" in idx else ""
                if not ptype:
                    continue
                typ = f"plasmid:{ptype}"
                cn = p[idx["CONTIG_NAMES"]].strip() if "CONTIG_NAMES" in idx else ""
                for c in re.split(r"[,;]", cn):
                    c = c.strip()
                    if c:
                        contigs[c].add(typ)
                rows.append(typ)
    except FileNotFoundError:
        pass
    return rows, contigs

def parse_integron(base):
    out = []
    for fp in glob_glob(os.path.join(base, "inf_out", "*", "*.integrons")):
        try:
            with open(fp) as f:
                hdr = None; groups = {}
                for line in f:
                    if line.startswith("#") or not line.strip():
                        continue
                    p = line.rstrip("\n").split("\t")
                    if hdr is None:
                        hdr = p; idx = {h: i for i, h in enumerate(hdr)}
                        continue
                    if len(p) < len(hdr):
                        p += [""] * (len(hdr) - len(p))
                    gid = p[idx["ID_integron"]]; contig = p[idx["ID_replicon"]]
                    try:
                        s, e = int(p[idx["pos_beg"]]), int(p[idx["pos_end"]])
                    except:
                        continue
                    d = groups.setdefault((contig, gid), {"contig": contig, "s": [], "e": [], "cls": set()})
                    d["s"].append(s); d["e"].append(e)
                    if "integron_class" in idx:
                        c = p[idx["integron_class"]].strip() or "unknown"
                    else:
                        c = "unknown"
                    d["cls"].add(c)
                for (contig, gid), d in groups.items():
                    # choose first sorted class or joined; usually one
                    cls = "/".join(sorted(d["cls"])) if d["cls"] else "unknown"
                    out.append((d["contig"], min(d["s"]), max(d["e"]), f"integron:{cls}"))
        except Exception:
            pass
    return out

def glob_glob(pattern):
    import glob
    return glob.glob(pattern)

def parse_comp(path):
    out = []
    try:
        with open(path, newline="") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                try:
                    ls, le, rs, re_ = int(row["left_start"]), int(row["left_end"]), int(row["right_start"]), int(row["right_end"])
                except:
                    continue
                lg = row.get("left_gene", "") or "NA"; rg = row.get("right_gene", "") or "NA"
                out.append((row.get("contig", ""), min(ls, rs), max(le, re_), f"comp_Tn:{lg}|{rg}"))
    except FileNotFoundError:
        pass
    return out

def parse_tn3(path):
    out = []
    try:
        with open(path) as f:
            contig = None; feats = []
            def flush():
                nonlocal feats
                if contig and feats:
                    s = min(x[0] for x in feats); e = max(x[1] for x in feats)
                    sig = "|".join(sorted(set(f"{x[2]}:{x[3]}" for x in feats)))
                    out.append((contig, s, e, f"Tn3:{sig}"))
                feats = []
            for line in f:
                if line.startswith("QUERY:"):
                    flush()
                    rest = line[len("QUERY:"):].strip()
                    contig = rest.split()[0] if rest else None
                elif line.startswith("*Candidate"):
                    flush()
                else:
                    m = re.match(r"^(transposase|resolvase|toxin|antitoxin)\s+(\d+)\.\.(\d+)\s+([+-])\s+(\d+)\s+(\S+)", line)
                    if m:
                        a, b = int(m.group(2)), int(m.group(3))
                        feats.append((a, b, m.group(1), m.group(6)))
            flush()
    except FileNotFoundError:
        pass
    return out

def parse_abricate(path):
    out = []
    try:
        with open(path) as f:
            f.readline()
            for line in f:
                if not line.strip():
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < 15:
                    continue
                try:
                    s, e = int(p[2]), int(p[3])
                except:
                    continue
                code = f"{p[5]}_{p[12]}"
                cls = PHENO.get(code, "Unknown_Class")
                out.append((p[1], min(s, e), max(s, e), code, cls))
    except FileNotFoundError:
        pass
    return out

def process_genome(args):
    key, gid = args
    base = os.path.join(B, "results", "mge", key, gid)
    presence = set()
    intervals = []
    def add_iv(contig, s, e, typ):
        intervals.append((contig, s, e, typ))
        presence.add(typ)
    isv = parse_isfinder(os.path.join(base, "isfinder.tsv"))
    is_by_contig = defaultdict(list)
    for c, s, e, t in isv:
        add_iv(c, s, e, t)
        is_by_contig[c].append((s, e, t))
    icev = parse_ice(os.path.join(base, "ice_out", "ICE_details.tsv"))
    for c, s, e, t in icev:
        add_iv(c, s, e, t)
    pl_types, pl_contigs = parse_plasmid(base)
    for t in pl_types:
        presence.add(t)
    intv = parse_integron(base)
    for c, s, e, t in intv:
        add_iv(c, s, e, t)
    compv = parse_comp(os.path.join(base, "comp_tn.tsv"))
    for c, s, e, t in compv:
        add_iv(c, s, e, t)
    tn3v = parse_tn3(os.path.join(base, "tn3_out", "genome.txt"))
    for c, s, e, t in tn3v:
        add_iv(c, s, e, t)
    by_contig = defaultdict(list)
    for c, s, e, t in intervals:
        by_contig[c].append((s, e, t))
    arg_path = os.path.join(B, "results", "abricate_resfinder", key, gid + ".tsv")
    arg_hits = parse_abricate(arg_path)
    args_out = []
    for contig, s, e, code, cls in arg_hits:
        types = set(pl_contigs.get(contig, ()))
        for ms, me, mt in by_contig.get(contig, ()):
            if ms <= s and e <= me:
                types.add(mt)
        # Incomplete/truncated composite transposon fallback: ARG adjacent (<=500 bp)
        # to an IS on the same contig (e.g. blaKPC + single ISKpn27).
        if not types:
            for is_s, is_e, is_t in is_by_contig.get(contig, ()):
                gap = max(0, is_s - e, s - is_e)
                if gap <= 500:
                    types.add(is_t)
        args_out.append((gid, key, code, cls, contig, s, e, ";".join(sorted(types))))
    return gid, list(presence), args_out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default=B + "/M_scores")
    ap.add_argument("--workers", type=int, default=64)
    ap.add_argument("--limit", type=int, default=0)
    args = ap.parse_args()
    t0 = time.time()
    load_meta()
    os.makedirs(args.out_dir, exist_ok=True)
    tasks = []
    with open(B + "/lists/all_80504.tsv", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            tasks.append((r["species_key"], r["genome_id"]))
    if args.limit:
        tasks = tasks[:args.limit]
    print("tasks", len(tasks), flush=True)
    raw_path = os.path.join(args.out_dir, "arg_mge_raw.tsv")
    # maps
    type_species_genomes = defaultdict(Counter)   # type -> species -> n_genomes
    type_species_cluster = defaultdict(Counter)   # type -> (species,hc10) -> n_genomes
    type_class_genomes = defaultdict(lambda: defaultdict(set))  # type -> class -> set(genome_id)
    type_arg_genomes = defaultdict(set)  # type -> set(genome_id)
    type_genomes = Counter()
    type_species_set = defaultdict(set)
    with open(raw_path, "w") as raw_f:
        raw_f.write("genome\tspecies\targ_code\targ_class\tcontig\tstart\tend\tmge_types\n")
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            for i, (gid, pres, argrows) in enumerate(ex.map(process_genome, tasks, chunksize=16), 1):
                hc = HC10.get(gid, "NA")
                for t in pres:
                    type_genomes[t] += 1
                    type_species_genomes[t][G2K.get(gid, "NA")] += 1
                    type_species_cluster[t][(G2K.get(gid, "NA"), hc)] += 1
                    type_species_set[t].add(G2K.get(gid, "NA"))
                for row in argrows:
                    raw_f.write("\t".join(map(str, row)) + "\n")
                    if row[7]:
                        for t in row[7].split(";"):
                            type_arg_genomes[t].add(row[0])
                            type_class_genomes[t][row[3]].add(row[0])
                if i % 1000 == 0:
                    print("parsed", i, "elapsed", round(time.time()-t0,1), flush=True)
    print("parse done", round(time.time()-t0,1), flush=True)

    # M1: species-wide primary; HC10 lineage sensitivity with n>=50 + shrinkage m=20
    SHRINK_M = 20
    LIN_MIN_CLUSTER = 50
    m1_rows = {}
    for t in type_genomes:
        p_species_wide = {}
        p_species_lineage = {}
        n_sp = 0
        for key in SPECIES:
            n_g = type_species_genomes[t].get(key, 0)
            if n_g <= 0:
                p_species_wide[key] = 0.0
                p_species_lineage[key] = 0.0
                continue
            n_sp += 1
            p_sw = n_g / SPECIES_TOTAL[key]
            p_species_wide[key] = p_sw
            best = p_sw
            found_qual = False
            for (k, cl), cnt in type_species_cluster[t].items():
                if k != key:
                    continue
                denom = CLUSTER_SIZES.get((k, cl), 0)
                if denom >= LIN_MIN_CLUSTER:
                    found_qual = True
                    val = (cnt + SHRINK_M * p_sw) / (denom + SHRINK_M)
                    if val > best:
                        best = val
            p_species_lineage[key] = best if found_qual else p_sw
        m1_raw = sum(p_species_wide.values())
        m1_lin_raw = sum(p_species_lineage.values())
        m1_rows[t] = {
            "mge_type": t,
            "mge_class": t.split(":", 1)[0],
            "n_genomes": type_genomes[t],
            "n_species": n_sp,
            "M1_raw": m1_raw,
            "M1_norm": m1_raw / 6.0,
            "M1_lineage_raw": m1_lin_raw,
            "M1_lineage_norm": m1_lin_raw / 6.0,
            "p_species": p_species_wide,
            "p_lineage": p_species_lineage,
        }

    # M2: genome x type x ARG class presence, 99th percentile normalization, low-evidence guard
    m2_rows = {}
    for t in type_genomes:
        cm = type_class_genomes.get(t, {})
        K = len(cm)
        counts = {c: len(gids) for c, gids in cm.items()}
        n_events = sum(counts.values())
        if n_events > 0:
            H = -sum((v/n_events) * math.log(v/n_events) for v in counts.values() if v > 0)
        else:
            H = 0.0
        n_arg_genomes = len(type_arg_genomes.get(t, ()))
        m2_rows[t] = {
            "K_classes": K,
            "n_arg_genomes": n_arg_genomes,
            "n_class_genome_events": n_events,
            "shannon": H,
            "M2_raw": max(0.0, K * H),
            "class_genome_counts": counts,
        }
    ref_vals = [m2_rows[t]["M2_raw"] for t in type_genomes
                if m2_rows[t]["M2_raw"] > 0 and type_genomes[t] >= 20 and m2_rows[t]["n_arg_genomes"] >= 5]
    ref_vals.sort()
    if ref_vals:
        M2_REF = ref_vals[min(len(ref_vals)-1, int(0.99 * (len(ref_vals)-1)))]
    else:
        M2_REF = max([v["M2_raw"] for v in m2_rows.values()] + [1e-9])
    if M2_REF <= 1e-9:
        M2_REF = 1.0
    print("M2_REF (99pct valid)", M2_REF, "valid_types", len(ref_vals), flush=True)

    # combine
    rows = []
    for t in sorted(type_genomes):
        m1 = m1_rows[t]; m2 = m2_rows[t]
        low_ev = (m1["n_genomes"] < 20) or (m2["n_arg_genomes"] < 5)
        m2n = 0.0 if low_ev else min(1.0, m2["M2_raw"] / M2_REF)
        m = 1.0 + 0.5 * m1["M1_norm"] + 0.5 * (m2n ** 2)
        row = {
            "mge_type": t,
            "mge_class": m1["mge_class"],
            "n_genomes": m1["n_genomes"],
            "n_species": m1["n_species"],
            "M1_raw": round(m1["M1_raw"], 8),
            "M1_norm": round(m1["M1_norm"], 8),
            "M1_lineage_raw": round(m1["M1_lineage_raw"], 8),
            "M1_lineage_norm": round(m1["M1_lineage_norm"], 8),
            "K_classes": m2["K_classes"],
            "n_arg_genomes": m2["n_arg_genomes"],
            "n_class_genome_events": m2["n_class_genome_events"],
            "shannon": round(m2["shannon"], 8),
            "M2_raw": round(m2["M2_raw"], 8),
            "M2_norm": round(m2n, 8),
            "M2_low_evidence": int(low_ev),
            "M": round(m, 8),
        }
        for key in SPECIES:
            row[f"p_{key}"] = round(m1["p_species"].get(key, 0.0), 8)
        rows.append(row)
    cols = ["mge_type", "mge_class", "n_genomes", "n_species", "M1_raw", "M1_norm",
            "M1_lineage_raw", "M1_lineage_norm", "K_classes", "n_arg_genomes",
            "n_class_genome_events", "shannon", "M2_raw", "M2_norm",
            "M2_low_evidence", "M"] + [f"p_{k}" for k in SPECIES]
    score_path = os.path.join(args.out_dir, "mge_type_M_scores.tsv")
    with open(score_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow({c: r.get(c, "") for c in cols})

    # M lookup
    M_by_type = {r["mge_type"]: r["M"] for r in rows}
    # second pass: assign M per ARG hit and aggregate per genome-arg code
    ctx_path = os.path.join(args.out_dir, "arg_mge_context.tsv.gz")
    agg_path = os.path.join(args.out_dir, "genome_arg_M.tsv.gz")
    agg = {}
    with open(raw_path) as fi, gzip.open(ctx_path, "wt") as fo:
        fo.write("genome\tspecies\targ_code\targ_class\tcontig\tstart\tend\tmge_types\tM\n")
        next(fi)
        for line in fi:
            p = line.rstrip("\n").split("\t")
            if len(p) < 8:
                continue
            gid, key, code, cls, contig, start, end, mt = p[:8]
            m = 1.0
            if mt:
                vals = []
                for t in mt.split(";"):
                    v = M_by_type.get(t)
                    if v is not None:
                        vals.append(v)
                if vals:
                    m = max(vals)
            fo.write("\t".join([gid, key, code, cls, contig, start, end, mt, f"{m:.8f}"]) + "\n")
            k2 = (gid, key, code)
            old = agg.get(k2)
            if old is None:
                agg[k2] = [cls, mt, m]
            else:
                if mt and (not old[1] or len(mt) > len(old[1])):
                    old[1] = mt
                if m > old[2]:
                    old[2] = m
    with gzip.open(agg_path, "wt") as fo:
        fo.write("genome\tspecies\targ_code\targ_class\tmge_types\tM\n")
        for (gid, key, code), (cls, mt, m) in agg.items():
            fo.write(f"{gid}\t{key}\t{code}\t{cls}\t{mt}\t{m:.8f}\n")
    summary = {
        "n_tasks": len(tasks),
        "n_mge_types": len(rows),
        "M2_ref_99pct_valid": M2_REF,
        "M2_low_evidence_rule": "n_genomes>=20 and n_arg_genomes>=5; otherwise M2_norm=0",
        "M1_lineage_min_cluster": LIN_MIN_CLUSTER,
        "M1_shrink_m": SHRINK_M,
        "M_formula": "M_T = 1 + 0.5*M1_norm + 0.5*(M2_norm^2); M1_norm=sum_s (n_Ts/N_s)/6; M2_raw=K_T*H_T on (genome,class) presence; M2_norm=min(1,M2_raw/M2_ref)",
        "n_arg_context_rows": None,
    }
    with open(os.path.join(args.out_dir, "M_scores_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    # remove raw temp? keep for now? remove to save
    os.remove(raw_path)
    print("DONE elapsed", round(time.time()-t0,1), "types", len(rows), flush=True)

if __name__ == "__main__":
    main()
