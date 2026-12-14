#!/usr/bin/env python3
"""
tanscape - find and describe higher-order / nested / inverted repeat structures, starting from a
           FasTAN run.

  tanscape.py --aln genome.1aln --seq genome.1gdb -o out [-T 8] [--te-mask ltr.bed,tir.bed] [--plot]
  tanscape.py --post-only -o out [...]          # redo regions from an earlier run's core files

Two stages
  core  (tanscape-core, C)   arrays -> families + orientation; k-mer chaining -> duplicated segments.
                             Writes <o>.core.arrays.tsv, <o>.core.dups.tsv, <o>.core.contigs.tsv
  post  (this script)        strict gating of segments, region calling, description, tables, plots.
                             Fast; rerun with --post-only to try other thresholds.

Strict gating: a duplicated segment shorter than --long-seg only counts as evidence when it is
  P  periodic      : its family's copies sit at regular spacing with a regular orientation pattern
  A  array-anchored: both copies sit between two arrays and share a satellite family (a spacer inside a structure)
  C  collinear     : it lines up with other segments along one diagonal and together they match at
                     least --long-seg bp (one long duplication, broken up)
Everything else that is short is treated as a dispersed repeat and ignored.

Outputs
  <o>.regions.tsv   one row per structure; the first columns are the summary:
                    contig start end length structure unit_copies unit_length unit_identity periodicity class
  <o>.regions.bed   BED6 (name = class, score = 1000 x periodicity)
  <o>.arrays.bed    BED9 of array pieces: family, unit, identity, orientation
  <o>.dups.bedpe    the duplicated segments that passed the gate (with the reason: L/P/A/C)
  <o>.plots/        with --plot
"""
import argparse, bisect, gzip, os, shutil, subprocess, sys, time
from collections import defaultdict, Counter
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

def log(*a):
    print("[tanscape %s]" % time.strftime("%H:%M:%S"), *a, file=sys.stderr, flush=True)

# ============================================================================ stage 1: core

def paf_stream(path):
    if path.endswith(".1aln"):
        if not shutil.which("ALNtoPAF"):
            sys.exit("ALNtoPAF (FASTGA) is needed on PATH to read a .1aln; or give its PAF instead")
        return subprocess.Popen(["ALNtoPAF", "-T4", path], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL).stdout
    return gzip.open(path, "rb") if path.endswith(".gz") else open(path, "rb")

def write_array_table(aln, path, a):
    n = 0
    with open(path, "w") as out:
        for line in paf_stream(aln):
            t = line.split(b"\t")
            if len(t) < 11 or t[0] != t[5] or t[4] != b"+":
                continue
            a0, a1, b0, b1 = int(t[2]), int(t[3]), int(t[7]), int(t[8])
            per = abs(a0 - b0); s, e = min(a0, b0), max(a1, b1)
            if per == 0 or e - s < a.min_array or (e - s) / per < a.min_copies:
                continue
            out.write("%s\t%d\t%d\t%d\t%.4f\n" % (t[0].decode(), s, e, per, int(t[9]) / max(1, int(t[10]))))
            n += 1
    return n

def run_core(a):
    exe = a.core or shutil.which("tanscape-core") or os.path.join(HERE, "tanscape-core")
    if not os.path.exists(exe):
        sys.exit("tanscape-core not found: compile it next to this script\n"
                 "  cc -O3 -o tanscape-core tanscape-core.c -lm -lpthread   (or: make)")
    tab = a.out + ".core.arrays_in.tsv"
    n = write_array_table(a.aln, tab, a)
    log("FasTAN arrays used: %d" % n)
    if a.seq.endswith(".1gdb"):
        if not shutil.which("GDBtoFA"):
            sys.exit("GDBtoFA (FASTGA) is needed on PATH to read a .1gdb; or give the FASTA instead")
        src = subprocess.Popen(["GDBtoFA", a.seq], stdout=subprocess.PIPE)
    elif a.seq.endswith(".gz"):
        src = subprocess.Popen(["gzip", "-dc", a.seq], stdout=subprocess.PIPE)
    else:
        src = subprocess.Popen(["cat", a.seq], stdout=subprocess.PIPE)
    cmd = [exe, "-a", tab, "-o", a.out, "-k", str(a.k), "-s", str(a.sample), "-D", str(int(a.max_dist)),
           "-B", str(int(a.block)), "-m", str(a.min_offset), "-n", str(a.max_next), "-c", str(a.mask_copies),
           "-S", str(a.min_span), "-H", str(a.min_hits), "-G", str(a.max_gap), "-W", str(a.diag_width), "-T", str(a.threads)]
    rc = subprocess.call(cmd, stdin=src.stdout, stderr=None if a.verbose else subprocess.DEVNULL)
    src.stdout.close(); src.wait()
    if rc != 0:
        sys.exit("tanscape-core failed (exit %d)" % rc)

# ============================================================================ helpers

def merge_iv(iv, gap=0):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1] + gap:
            if e > out[-1][1]: out[-1][1] = e
        else:
            out.append([s, e])
    return out

def covered(iv):
    return sum(e - s for s, e in merge_iv(iv))

class UF:
    def __init__(self, n): self.p = list(range(n))
    def find(self, x):
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]; x = self.p[x]
        return x
    def union(self, a, b): self.p[self.find(a)] = self.find(b)

class PUF:
    """union-find that also tracks the relative orientation (parity) of each node to its root"""
    def __init__(self, n): self.p = list(range(n)); self.r = [0] * n
    def find(self, x):
        path = []
        while self.p[x] != x:
            path.append(x); x = self.p[x]
        acc = 0
        for y in reversed(path):
            acc ^= self.r[y]; self.p[y] = x; self.r[y] = acc
        return x
    def rel(self, x):
        self.find(x); return self.r[x]
    def union(self, a, b, flip):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[ra] = rb; self.r[ra] = self.r[a] ^ self.r[b] ^ flip

def kb(x):
    return "%.1fkb" % (x / 1e3) if x < 1e6 else "%.2fMb" % (x / 1e6)

class Mask:
    """interval lookup: fraction of [s, e) covered"""
    def __init__(self, iv):
        m = merge_iv(iv)
        self.s = np.array([x[0] for x in m], np.int64); self.e = np.array([x[1] for x in m], np.int64)
        self.c = np.concatenate(([0], np.cumsum(self.e - self.s)))
    def cov(self, s, e):
        if len(self.s) == 0 or e <= s: return 0.0
        i = int(np.searchsorted(self.e, s, "right")); j = int(np.searchsorted(self.s, e, "left"))
        if j <= i: return 0.0
        tot = self.c[j] - self.c[i]
        tot -= max(0, s - self.s[i]); tot -= max(0, self.e[j - 1] - e)
        return float(tot) / (e - s)

# ============================================================================ spacer families / periodicity

def dup_families(dd):
    """group dup footprints into families (overlapping footprints + the two copies of a segment),
       keeping relative orientation.  returns footprints [(s, e, node)] sorted by start, and the union-find"""
    fp = sorted([(d[0], d[1], 2 * n) for n, d in enumerate(dd)] + [(d[2], d[3], 2 * n + 1) for n, d in enumerate(dd)])
    uf = PUF(2 * len(dd))
    for n, d in enumerate(dd): uf.union(2 * n, 2 * n + 1, 1 if d[4] == "-" else 0)
    act = []
    for s_, e_, n in fp:
        act = [x for x in act if x[1] > s_]
        for x in act:
            if min(x[1], e_) - s_ >= 0.5 * min(e_ - s_, x[1] - x[0]): uf.union(n, x[2], 0)
        act.append((s_, e_, n))
        if len(act) > 64: act = sorted(act, key=lambda x: -x[1])[:64]     # bound the work in very deep pile-ups
    return fp, uf

def family_copies(fp, uf):
    """collapse the footprints of each family into copies: root -> [(start, end, orientation 0/1)]"""
    byf = defaultdict(list)
    for s_, e_, n in fp: byf[uf.find(n)].append((s_, e_, uf.rel(n)))
    out = {}
    for f, xs in byf.items():
        cp = []
        for s_, e_, o in xs:
            if cp and s_ < cp[-1][1] - 0.5 * min(e_ - s_, cp[-1][1] - cp[-1][0]):
                cp[-1][1] = max(cp[-1][1], e_); cp[-1][2 + o] += 1
            else:
                cp.append([s_, e_, 0, 0]); cp[-1][2 + o] += 1
        out[f] = [(c[0], c[1], int(c[3] > c[2])) for c in cp]
    return out

def periodic_runs(cp, a):
    """copies of one family at regular spacing with a regular orientation pattern.  At lag m copy i and
       copy i+m must agree in orientation and length and successive spacings must stay within
       --period-tol of each other; a run needs --min-run copies.  returns the set of copy indices"""
    n = len(cp); inrun = set()
    x = [c[0] for c in cp]; ln = [c[1] - c[0] for c in cp]; o = [c[2] for c in cp]
    for m in (1, 2, 3):
        for r in range(m):
            idx = list(range(r, n, m))
            if not idx: continue
            run = [idx[0]]
            for i, j in zip(idx, idx[1:]):
                sp = x[j] - x[i]
                ok = o[i] == o[j] and sp <= a.link_gap and max(ln[i], ln[j]) <= 1.5 * min(ln[i], ln[j])
                if ok and len(run) >= 2:
                    prev = x[run[-1]] - x[run[-2]]
                    ok = prev / a.period_tol <= sp <= prev * a.period_tol
                if ok and run[-1] == i:
                    run.append(j)
                else:
                    if len(run) >= a.min_run: inrun.update(run)
                    run = [i, j] if ok else [j]
            if len(run) >= a.min_run: inrun.update(run)
    return inrun

def spacer_stats(cp):
    """(score 0-1, lag, median spacing, robust cv, orientation pattern, orientation regularity)"""
    n = len(cp)
    if n < 4: return None
    x = np.array([c[0] for c in cp], float); o = np.array([c[2] for c in cp])
    p = o.mean(); chance = p * p + (1 - p) * (1 - p)
    best = None
    for m in (1, 2, 3):
        if n - m < 3: break
        agree = float((o[m:] == o[:-m]).mean())
        of = 1.0 if chance > 0.98 else max(0.0, (agree - chance) / (1 - chance))
        if best is not None and of <= best[5] + 0.1: continue
        sp = x[m:] - x[:-m]; med = float(np.median(sp))
        cv = float(1.4826 * np.median(np.abs(sp - med)) / med) if med > 0 else 1.0
        best = (of * max(0.0, 1 - cv), m, med, cv, "".join("+-"[v ^ o[0]] for v in o[:m]), of)
    return best

# ============================================================================ strict gate

def gate(dups, arrays, te, a):
    """decide which duplicated segments count as evidence.  returns list of (segment, reason)"""
    n = len(dups)
    if n == 0: return []
    why = [""] * n
    for i, d in enumerate(dups):
        if d[1] - d[0] >= a.long_seg: why[i] = "L"
    # P: periodic families
    fp, uf = dup_families(dups)
    good = {}
    for f, cp in family_copies(fp, uf).items():
        if len(cp) >= a.min_run:
            run = periodic_runs(cp, a)
            if run: good[f] = sorted((cp[i][0], cp[i][1]) for i in run)
    for i, d in enumerate(dups):
        if why[i]: continue
        iv = good.get(uf.find(2 * i))
        if not iv: continue
        st = [x[0] for x in iv]
        def hit(s_, e_):
            j = bisect.bisect_right(st, e_) - 1
            return j >= 0 and min(e_, iv[j][1]) - max(s_, iv[j][0]) > 0.5 * (e_ - s_)
        if hit(d[0], d[1]) and hit(d[2], d[3]): why[i] = "P"
    # A: both copies abut arrays of the same satellite family
    if arrays:
        ends = sorted((x[1], x[4]) for x in arrays); starts = sorted((x[0], x[4]) for x in arrays)
        ek = [x[0] for x in ends]; sk = [x[0] for x in starts]
        def flank(s_, e_):
            """satellite families ending just left of the copy, and starting just right of it"""
            lf = {ends[j][1] for j in range(bisect.bisect_left(ek, s_ - a.anchor), bisect.bisect_right(ek, s_ + a.anchor))}
            rt = {starts[j][1] for j in range(bisect.bisect_left(sk, e_ - a.anchor), bisect.bisect_right(sk, e_ + a.anchor))}
            lf.discard(-1); rt.discard(-1); return lf, rt
        for i, d in enumerate(dups):
            if why[i]: continue
            l1, r1 = flank(d[0], d[1])
            if not l1 or not r1: continue                 # an array on one side only is how a transposon
            l2, r2 = flank(d[2], d[3])                    # with an internal tandem repeat looks
            if l2 and r2 and (l1 | r1) & (l2 | r2): why[i] = "A"
    # C: collinear with other segments along one long diagonal; not abundant, not transposon-annotated
    cand = []
    for i, d in enumerate(dups):
        if why[i] or d[7] > a.max_occ: continue
        if te and (te.cov(d[0], d[1]) >= 0.5 or te.cov(d[2], d[3]) >= 0.5): continue
        dg = d[0] + d[3] if d[4] == "-" else d[2] - d[0]
        cand.append((d[4], dg, d[0], d[1], i))
    cand.sort()
    j = 0
    while j < len(cand):
        k = j + 1
        while k < len(cand) and cand[k][0] == cand[j][0] and cand[k][1] - cand[k - 1][1] <= a.coll_tol: k += 1
        grp = sorted(cand[j:k], key=lambda c: c[2])
        chain = [grp[0]]
        def flush(ch):
            if len(ch) < 2: return
            span = max(c[3] for c in ch) - ch[0][2]
            tot = covered([(c[2], c[3]) for c in ch])
            if tot >= a.long_seg and tot >= a.coll_fill * span:
                for c in ch: why[c[4]] = "C"
        for c in grp[1:]:
            if c[2] - max(x[3] for x in chain) <= a.coll_gap: chain.append(c)
            else: flush(chain); chain = [c]
        flush(chain)
        j = k
    return [(d, w) for d, w in zip(dups, why) if w]

# ============================================================================ regions

def call_regions(arrays, dups, a):
    """1. elements closer than --merge-gap form clusters
       2. two clusters are joined (with what lies between) only if the copies they share amount to at
          least --link-frac of the smaller one, the gap is <= --link-gap and <= --link-reach x its content
       3. limits are trimmed to arrays and to dup copies whose partner is inside"""
    iv = [(x[0], x[1]) for x in arrays]
    for d in dups: iv += [(d[0], d[1]), (d[2], d[3])]
    if not iv: return []
    base = merge_iv(iv)
    bs = np.array([x[0] for x in base]); bcum = np.concatenate(([0], np.cumsum([e - s for s, e in base])))
    def cov(s, e):
        return int(bcum[np.searchsorted(bs, e, "left")] - bcum[np.searchsorted(bs, s, "left")])
    links = [(d[0], d[2], d[1] - d[0]) for d in dups]
    byfam = defaultdict(list)
    for x in arrays:
        if x[4] >= 0: byfam[x[4]].append((x[0], x[1] - x[0]))
    for ss in byfam.values():
        ss.sort(); links += [(p[0], q[0], min(p[1], q[1])) for p, q in zip(ss, ss[1:])]
    cl = merge_iv(iv, a.merge_gap)
    while True:
        starts = np.array([c[0] for c in cl])
        w = defaultdict(int)
        for x, y, bp in links:
            i = int(np.searchsorted(starts, x, "right") - 1); j = int(np.searchsorted(starts, y, "right") - 1)
            if i != j: w[(min(i, j), max(i, j))] += bp
        uf = UF(len(cl)); merged = False
        for (i, j), bp in w.items():
            gap = cl[j][0] - cl[i][1]
            small = min(cov(*cl[i]), cov(*cl[j]))
            if bp >= a.link_frac * small and gap <= min(a.link_gap, max(a.merge_gap, a.link_reach * small)):
                for t in range(i, j): uf.union(t, t + 1)
                merged = True
        if not merged: break
        comp = defaultdict(list)
        for i, c in enumerate(cl): comp[uf.find(i)].append(c)
        cl = sorted([min(c[0] for c in cs), max(c[1] for c in cs)] for cs in comp.values())
    out = []
    dp = np.array([d[0] for d in dups], np.int64) if dups else np.zeros(0, np.int64)
    ast = np.array([x[0] for x in arrays], np.int64) if arrays else np.zeros(0, np.int64)
    for s, e in cl:
        lo, hi = s, e; keep = []
        for x in arrays[int(np.searchsorted(ast, s)):int(np.searchsorted(ast, e))]:
            if x[1] <= e: keep.append((x[0], x[1]))
        for d in dups[int(np.searchsorted(dp, s)):int(np.searchsorted(dp, e))]:
            if max(d[1], d[3]) <= e: keep += [(d[0], d[1]), (d[2], d[3])]
        if keep: out.append((min(x for x, _ in keep), max(y for _, y in keep)))
    return out

def log_hist(offsets, weights, L, ratio=1.04, dmin=500):
    if len(offsets) == 0: return None
    off = np.asarray(offsets, float); w = np.asarray(weights, float)
    ok = (off >= dmin) & (off < 0.8 * L); off, w = off[ok], w[ok]
    if len(off) == 0: return None
    nb = int(np.log(L / dmin) / np.log(ratio)) + 1
    b = (np.log(off / dmin) / np.log(ratio)).astype(int)
    H = np.bincount(b, weights=w, minlength=nb); Hd = np.bincount(b, weights=w * off, minlength=nb)
    centers = dmin * ratio ** (np.arange(nb) + 0.5)
    sm = np.convolve(H, [0.5, 1, 0.5], "same"); smd = np.convolve(Hd, [0.5, 1, 0.5], "same")
    return centers, sm / np.maximum(L - centers, 0.2 * L), np.where(sm > 0, smd / np.maximum(sm, 1e-9), centers)

def find_period(spec, min_score, L):
    """smallest supported shift whose multiples (2P, and 3P if it fits) are supported too"""
    if spec is None: return None, 0.0, []
    centers, score, mean_off = spec
    pk = [i for i in range(1, len(score) - 1) if score[i] >= score[i - 1] and score[i] > score[i + 1] and score[i] >= min_score]
    peaks = sorted(((float(mean_off[i]), float(score[i])) for i in pk), key=lambda x: -x[1])[:8]
    def near(d, tol=0.15):
        m = (centers >= d * (1 - tol)) & (centers <= d * (1 + tol))
        return float(score[m].max()) if m.any() else 0.0
    for i in pk:
        P, sc = float(mean_off[i]), float(score[i])
        if 2 * P > 0.8 * L: break
        if near(2 * P) < 0.6 * sc: continue
        if 3 * P <= 0.8 * L and near(3 * P) < 0.5 * sc: continue
        if any(abs(P / q - round(P / q)) < 0.12 and P / q > 1.5 and s2 >= 0.6 * sc
               for q, s2 in ((float(mean_off[j]), float(score[j])) for j in pk if j < i)): continue
        return P, sc, sorted(peaks)
    return None, 0.0, sorted(peaks)

def tok_eq(x, y):
    return x == y or (x[0] == "F" and x[:-1] == y[:-1] and "?" in (x[-1], y[-1]))

def motif_of(tokens):
    n = len(tokens)
    for m in range(1, min(n // 2, 60) + 1):
        same = sum(tok_eq(tokens[i], tokens[i + m]) for i in range(n - m)) / (n - m)
        if same >= 0.8 and n / m >= 2.5:
            return tokens[:m], same, m
    return None

def compress(names, limit=14):
    """F2- F2- d1+ F2+ ... -> F2-x2 d1+ F2+ ..."""
    out = []
    for t in names:
        if out and out[-1][0] == t: out[-1][1] += 1
        else: out.append([t, 1])
    s = " ".join(t if c == 1 else "%sx%d" % (t, c) for t, c in out[:limit])
    return s + (" ..." if len(out) > limit else "")

def describe(ctg, rs, re_, arrays, ast, dups, dp, famname, a):
    """arrays: (s, e, per, idn, fam, ori, refid) sorted; dups: (p0,p1,q0,q1,strand,hits,ident,occ,why) sorted by p0"""
    L = re_ - rs
    A = [x for x in arrays[int(np.searchsorted(ast, rs)):int(np.searchsorted(ast, re_))] if x[1] <= re_]
    dd = [d for d in dups[int(np.searchsorted(dp, rs)):int(np.searchsorted(dp, re_))] if max(d[1], d[3]) <= re_]
    arr_iv = [(x[0], x[1]) for x in A]
    dup_iv = [(d[0], d[1]) for d in dd] + [(d[2], d[3]) for d in dd]
    arr_bp = covered(arr_iv); dup_bp = covered(dup_iv); all_bp = covered(arr_iv + dup_iv)
    r = dict(contig=ctg, start=rs, end=re_, length=L, repeat_frac=round(all_bp / L, 3))
    comp = []                                          # (name, weight bp, identity) per component type
    # ---- satellite families
    fams = defaultdict(list)
    for x in A: fams[x[4]].append(x)
    fam_desc, tags = [], []
    mosaic = interspersed = False
    for f, xs in sorted(fams.items(), key=lambda kv: -sum(x[1] - x[0] for x in kv[1])):
        bp = {o: sum(x[1] - x[0] for x in xs if x[5] == o) for o in "+-?"}
        tot = sum(bp.values()); wts = [x[1] - x[0] for x in xs]
        per = int(np.median([x[2] for x in xs])); idn = float(np.average([x[3] for x in xs], weights=wts))
        flips = sum(x[5] != y[5] for x, y in zip(xs, xs[1:]))
        between = float(np.average([x[6] for x in xs], weights=wts)) if len(xs) >= 2 and f >= 0 else None
        fam_desc.append("%s:unit=%dbp,arrays=%d,bp=%s,id_within=%.1f%%,id_between=%s,+/-=%d/%d%%,flips=%d" % (
            famname.get(f, "F?"), per, len(xs), kb(tot), 100 * idn, "%.1f%%" % (100 * between) if between else "NA",
            round(100 * bp["+"] / tot), round(100 * bp["-"] / tot), flips))
        if between: comp.append((famname.get(f, "F?"), tot, between))
        major = tot >= max(20000, 0.02 * L)
        if major and len(xs) >= 2 and min(bp["+"], bp["-"]) >= 0.1 * tot: mosaic = True
        if major and len(xs) >= 3 and sum(y[0] - x[1] >= 1000 for x, y in zip(xs, xs[1:])) >= 2: interspersed = True
    r["n_arrays"] = len(A); r["array_bp"] = arr_bp; r["n_families"] = len(fams)
    r["families"] = "; ".join(fam_desc[:6]) or "."
    # ---- duplicated segments
    fw = [d for d in dd if d[4] == "+"]; rv = [d for d in dd if d[4] == "-"]
    fbp = sum(d[1] - d[0] for d in fw); rbp = sum(d[1] - d[0] for d in rv)
    r["n_dup_fwd"] = len(fw); r["n_dup_inv"] = len(rv); r["dup_bp"] = dup_bp
    r["dup_depth"] = round(sum(e - s for s, e in dup_iv) / dup_bp, 2) if dup_bp else 0
    r["inv_frac"] = round(rbp / (fbp + rbp), 3) if fbp + rbp else 0
    med_id = None
    if dd:
        w = np.array([d[1] - d[0] for d in dd], float); idv = np.array([d[6] for d in dd])
        o = np.argsort(idv); cw = np.cumsum(w[o]) / w.sum()
        q = lambda x: float(idv[o][min(len(o) - 1, np.searchsorted(cw, x))])
        r["dup_identity"] = "%.1f(%.1f-%.1f)" % (100 * q(.5), 100 * q(.1), 100 * q(.9)); med_id = q(.5)
        r["dup_seg_len"] = "%s(max %s)" % (kb(float(np.median(w))), kb(float(w.max())))
        r["gate"] = "".join("%s%d" % (k, v) for k, v in sorted(Counter(d[8] for d in dd).items()))
    else:
        r["dup_identity"] = r["dup_seg_len"] = r["gate"] = "."
    # ---- exact period from forward diagonals
    off = [d[2] - d[0] for d in fw]; wt = [d[1] - d[0] for d in fw]
    spec_d = log_hist(off, wt, L)
    off2, wt2 = [], []
    for f, xs in fams.items():
        for o in "+-":
            ys = [(x[0], x[1] - x[0]) for x in xs if x[5] == o]
            for i in range(len(ys)):
                for j in range(i + 1, min(len(ys), i + 40)):
                    off2.append(ys[j][0] - ys[i][0]); wt2.append(min(ys[i][1], ys[j][1]))
    spec_all = log_hist(off + off2, wt + wt2, L)
    _, _, peaks = find_period(spec_all, a.min_period_score, L)
    Pd, Pds, _ = find_period(spec_d, a.min_period_score, L)
    r["offset_peaks"] = ",".join("%s:%.2f" % (kb(p), s) for p, s in peaks) or "."
    # ---- spacer families: names, orientation, periodicity, identity
    fp, uf = dup_families(dd)
    fbp_ = Counter(); fid = defaultdict(list)
    for s_, e_, n in fp: fbp_[uf.find(n)] += e_ - s_
    for n, d in enumerate(dd): fid[uf.find(2 * n)].append((d[6], d[1] - d[0]))
    dname = {f: "d%d" % (i + 1) for i, (f, _) in enumerate(fbp_.most_common())}
    copies = family_copies(fp, uf)
    for f, v in fid.items():
        comp.append((dname[f], covered([(c[0], c[1]) for c in copies[f]]), float(np.average([x[0] for x in v], weights=[x[1] for x in v]))))
    sp_best, sp_rows, sp_inv, sp_unit, sp_n = 0.0, [], False, None, 0
    for f, cp in copies.items():
        st = spacer_stats(cp)
        if st is None: continue
        sc, m, med, cv, pat, _ = st
        sc = sc if len(cp) >= 5 else 0.0
        sp_rows.append((sc, len(cp), "%s:copies=%d,len=%s,pattern=%s,spacing=%s,cv=%.2f,score=%.2f" % (
            dname[f], len(cp), kb(float(np.median([c[1] - c[0] for c in cp]))), pat, kb(med), cv, sc)))
        # the reference spacer: the periodic family (score >= 0.5) with the most copies; failing that, the best score
        better = (sc >= 0.5 and (sp_best < 0.5 or len(cp) > sp_n)) or (sc < 0.5 and sp_best < 0.5 and sc > sp_best)
        if better:
            sp_best = sc; sp_n = len(cp); sp_inv = "-" in pat
            sp_unit = (len(cp) / m, med, "[%s]" % " ".join(dname[f] + o for o in pat), dname[f])
    sp_rows.sort(key=lambda x: (-x[0], -x[1]))
    r["spacer_periodicity"] = round(sp_best, 2); r["spacers"] = "; ".join(x[2] for x in sp_rows[:4]) or "."
    # ---- architecture
    fps = [x[0] for x in fp]; maxfp = max([x[1] - x[0] for x in fp], default=0)
    dfirst = {}
    def gap_tok(s, e):
        if e - s < 500: return None
        c = {}
        for s_, e_, n in fp[bisect.bisect_left(fps, s - maxfp):bisect.bisect_left(fps, e)]:
            ov = min(e, e_) - max(s, s_)
            if ov > 0 and ov > c.get(uf.find(n), (0, 0))[0]: c[uf.find(n)] = (ov, n)
        if c:
            f, (ov, n) = max(c.items(), key=lambda kv: kv[1][0])
            if ov >= 0.5 * (e - s):
                return (dname[f] + "+-"[uf.rel(n) ^ dfirst.setdefault(f, uf.rel(n))], e - s)
        return ("u", e - s)
    toks = []; cur = rs
    for x in A:
        g = gap_tok(cur, x[0])
        if g and toks: toks.append(g)
        toks.append((famname.get(x[4], "F?") + x[5], x[1] - x[0])); cur = max(cur, x[1])
    names = [t[0] for t in toks]
    mot = motif_of(names) if len(names) >= 4 else None
    lay_P = None; ulen = []
    if mot:
        m = mot[2]
        ulen = [sum(t[1] for t in toks[i:i + m]) for i in range(0, len(toks) - m + 1, m)]
        lay_P = float(np.mean(ulen))
        r["unit_motif"] = "[%s]x%.1f;unit=%s(%s-%s);match=%.2f" % (" ".join(mot[0]), len(toks) / m, kb(lay_P), kb(min(ulen)), kb(max(ulen)), mot[1])
    else:
        r["unit_motif"] = "."
    # consensus unit read between successive copies of the periodic spacer: robust to units that
    # differ in size or lack a piece, where an exact token period is not
    cons = None
    toks_end = np.cumsum([t[1] for t in toks]) if toks else []
    if sp_unit and sp_best >= 0.5 and not mot:
        anchor = sp_unit[3] + "+"
        idx = [i for i, n in enumerate(names) if n == anchor]
        if len(idx) >= 4:
            units = Counter(); ulen2 = []
            for i, j in zip(idx, idx[1:]):
                u = []
                for n in names[i:j]:
                    if not u or u[-1] != n: u.append(n)
                units[tuple(u)] += 1; ulen2.append(sum(t[1] for t in toks[i:j]))
            top, cnt = units.most_common(1)[0]
            med_u = float(np.median(ulen2))
            # copies from the span and the median unit: a missed spacer then costs nothing
            span_u = toks_end[idx[-1]] - toks_end[idx[0]]
            cons = (list(top), cnt / (len(idx) - 1), max(len(idx) - 1, int(round(span_u / med_u))), med_u,
                    float(np.percentile(ulen2, 10)), float(np.percentile(ulen2, 90)), units.most_common(3))
    arch = " ".join("%s(%s)" % (n, kb(l)) for n, l in toks[:a.max_tokens])
    r["architecture"] = (arch + (" ..." if len(toks) > a.max_tokens else "")) or "."
    # ---- higher-order unit
    if Pd and Pds >= 0.3 and L / Pd >= 2.5:
        r["ho_period"], r["ho_score"], r["ho_source"] = int(Pd), round(min(1.0, Pds), 3), "diagonals"
        r["unit_copies"] = round(L / Pd, 1); r["unit_length"] = kb(Pd)
    elif lay_P:
        r["ho_period"], r["ho_score"], r["ho_source"] = int(lay_P), round(mot[1], 3), "layout"
        r["unit_copies"] = round(len(toks) / mot[2], 1); r["unit_length"] = "%s(%s-%s)" % (kb(lay_P), kb(min(ulen)), kb(max(ulen)))
    elif cons:
        r["ho_period"], r["ho_score"], r["ho_source"] = int(cons[3]), round(sp_best, 3), "spacers"
        r["unit_copies"] = cons[2]; r["unit_length"] = "%s(%s-%s)" % (kb(cons[3]), kb(cons[4]), kb(cons[5]))
        r["unit_motif"] = "; ".join("[%s]x%d" % (" ".join(u), c) for u, c in cons[6])
    elif sp_unit and sp_best >= 0.5:
        r["ho_period"], r["ho_score"], r["ho_source"] = int(sp_unit[1]), round(sp_best, 3), "spacers"
        r["unit_copies"] = round(sp_unit[0], 1); r["unit_length"] = kb(sp_unit[1])
    else:
        r["ho_period"], r["ho_score"], r["ho_source"] = 0, 0, "."
        r["unit_copies"] = 0; r["unit_length"] = "."
    # ---- structure string and between-unit identity
    if mot:
        r["structure"] = "[%s]" % " ".join(mot[0])
    elif names and r["ho_source"] != "spacers":
        r["structure"] = compress(names)
    elif cons:
        r["structure"] = "[%s] (%d%% of units)" % (" ".join(cons[0]), round(100 * cons[1]))
    elif r["ho_source"] == "spacers":
        r["structure"] = sp_unit[2] + ((" in " + compress(names, 6)) if names else "")
    elif r["ho_period"]:
        r["structure"] = "[%s]" % " ".join(sorted(set(dname.values()), key=lambda x: int(x[1:]))[:4])
    else:
        r["structure"] = "dups:fwd=%d,inv=%d" % (len(fw), len(rv))
    if comp:
        comp.sort(key=lambda c: -c[1])
        r["unit_identity"] = round(100 * float(np.average([c[2] for c in comp], weights=[c[1] for c in comp])), 1)
        r["component_identity"] = ";".join("%s:%.1f" % (c[0], 100 * c[2]) for c in comp[:8])
    else:
        r["unit_identity"] = "NA"; r["component_identity"] = "."
    # ---- class / tags
    if sp_best >= 0.5: tags.append("periodic_inverted_spacers" if sp_inv else "periodic_spacers")
    if mosaic: tags.append("inverted_array_mosaic")
    if interspersed: tags.append("interspersed_arrays")
    if mot and len(mot[0]) >= 2: tags.append("periodic_array_layout")
    longp = bool(Pd) and Pds >= 0.3 and len(fw) >= 2 and L / Pd >= 2.5
    abut = sum(d[1] - d[0] for d in fw if d[1] - d[0] >= 0.6 * (d[2] - d[0]))
    if longp: tags.append("long_period_tandem")
    elif abut >= 0.3 * L: tags.append("tandem_duplication")
    complex_dup = len(dd) >= 6 and dup_bp >= 0.2 * L
    if complex_dup and not (longp and r["inv_frac"] < 0.1 and len(peaks) <= 8 and Pds >= 0.5): tags.append("segdup_complex")
    if dd and r["inv_frac"] >= 0.15: tags.append("with_inversions")
    if med_id is not None and dup_bp >= 0.1 * L:
        tags.append("diverged" if med_id < 0.90 else "recent" if med_id >= 0.97 else "intermediate")
    prio = ["inverted_array_mosaic", "periodic_array_layout", "interspersed_arrays", "long_period_tandem",
            "segdup_complex", "tandem_duplication", "array_cluster", "sparse_dups", "dup_pair", "simple_tandem"]
    if not any(t in prio for t in tags):
        tags.insert(0, "simple_tandem" if len(A) == 1 and not dd else
                    "array_cluster" if A and not dd else "dup_pair" if len(dd) <= 2 else "sparse_dups")
    main = next(t for t in prio if t in tags)
    if main == "segdup_complex" and "diverged" in tags: main = "diverged_dup_cluster"
    if main == "segdup_complex" and "with_inversions" in tags: main = "segdup_complex_inverted"
    if cons and "periodic_array_layout" not in tags: tags.insert(0, "periodic_array_layout")
    if "periodic_array_layout" in tags:
        main = "periodic_inverted_array_units" if (mosaic or (cons and sp_inv)) else "periodic_array_layout"
    r["class"] = main; r["tags"] = ",".join(tags)
    n_el = len(A) + len(dd)
    r["complexity"] = round(min(1.0, (np.log2(1 + n_el) / 8) * (0.5 + 0.5 * min(1, len(tags) / 3))), 3)
    r["periodicity"] = round(min(1.0, max(sp_best, r["ho_score"] if r["ho_period"] else 0)), 2)
    r["_dd"] = dd; r["_A"] = A; r["_spec"] = spec_all
    return r

# ============================================================================ plot

def plot_region(r, path):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    rs, re_ = r["start"], r["end"]; pad = 0.05 * (re_ - rs)
    fig, ax = plt.subplots(1, 2, figsize=(13, 6.5), gridspec_kw=dict(width_ratios=[1.25, 1]))
    x = ax[0]; x.set_facecolor("black"); FW, RV = "#1fbf1f", "#d030d0"
    A = r["_A"]
    if len(A) <= 400:
        for i in A:
            for j in A:
                if i[4] != j[4] or i[4] < 0: continue
                x.add_patch(Rectangle((i[0], j[0]), i[1] - i[0], j[1] - j[0], color=FW if i[5] == j[5] else RV, alpha=0.8, lw=0))
    for d in r["_dd"][:20000]:
        c = FW if d[4] == "+" else RV; ys = (d[2], d[3]) if d[4] == "+" else (d[3], d[2])
        x.plot((d[0], d[1]), ys, color=c, lw=1.2); x.plot(ys, (d[0], d[1]), color=c, lw=1.2)
    x.plot((rs, re_), (rs, re_), color=FW, lw=0.8)
    x.set_xlim(rs - pad, re_ + pad); x.set_ylim(re_ + pad, rs - pad); x.set_aspect("equal")
    x.set_title("%s:%d-%d  %s" % (r["contig"], rs, re_, r["class"]), fontsize=10)
    x.ticklabel_format(style="sci", scilimits=(6, 6))
    y = ax[1]
    if r["_spec"] is not None:
        c, s, _ = r["_spec"]; y.semilogx(c, s, color="#333333", lw=1)
        if r["ho_period"]:
            y.axvline(r["ho_period"], color="#c0392b", lw=1, ls="--")
            y.text(r["ho_period"], y.get_ylim()[1], " %s" % kb(r["ho_period"]), color="#c0392b", va="top")
    y.set_xlabel("shift (bp)"); y.set_ylabel("fraction of region self-matching at shift (forward)")
    y.set_title("offset spectrum   %s" % r["structure"][:60], fontsize=9)
    fig.tight_layout(); fig.savefig(path, dpi=110); plt.close(fig)

# ============================================================================ stage 2: post

COLS = ["contig", "start", "end", "length", "structure", "unit_copies", "unit_length", "unit_identity", "periodicity", "class",
        "tags", "component_identity", "block", "complexity", "repeat_frac", "n_arrays", "array_bp", "n_families", "families",
        "n_dup_fwd", "n_dup_inv", "dup_bp", "dup_depth", "inv_frac", "dup_identity", "dup_seg_len", "gate",
        "ho_period", "ho_source", "ho_score", "spacer_periodicity", "spacers", "offset_peaks", "unit_motif", "architecture"]

def grouped(path, ncol):
    """yield (contig, rows) from a tsv grouped by its first column"""
    cur, rows = None, []
    with open(path) as f:
        for line in f:
            t = line.rstrip("\n").split("\t")
            if len(t) < ncol: continue
            if t[0] != cur:
                if cur is not None: yield cur, rows
                cur, rows = t[0], []
            rows.append(t)
    if cur is not None: yield cur, rows

def load_masks(spec):
    te = defaultdict(list)
    for path in [p for p in (spec or "").split(",") if p]:
        if path.endswith(".1ano"):
            if not shutil.which("ANOtoBED"): sys.exit("ANOtoBED (FASTGA) is needed on PATH to read a .1ano mask")
            f = subprocess.Popen(["ANOtoBED", path], stdout=subprocess.PIPE, text=True).stdout
        else:
            f = open(path)
        for line in f:
            t = line.split("\t")
            if len(t) >= 3 and t[1].isdigit(): te[t[0].split()[0]].append((int(t[1]), int(t[2])))
    return {c: Mask(v) for c, v in te.items()}

def merge_pieces(rows):
    """FasTAN often reports one array as several abutting alignments: join neighbours of the same
       family and orientation"""
    out = []
    for t in sorted(rows, key=lambda t: int(t[1])):
        x = [int(t[1]), int(t[2]), int(t[5]), float(t[6]), int(t[3]), t[4], float(t[7])]
        if out:
            p = out[-1]
            if p[4] == x[4] and p[4] >= 0 and p[5] == x[5] and x[0] - p[1] <= max(1000, 2 * max(p[2], x[2])) \
                    and max(p[2], x[2]) <= 1.3 * min(p[2], x[2]):
                w1, w2 = p[1] - p[0], x[1] - x[0]
                p[3] = (p[3] * w1 + x[3] * w2) / (w1 + w2); p[6] = (p[6] * w1 + x[6] * w2) / (w1 + w2)
                if w2 > w1: p[2] = x[2]
                p[1] = max(p[1], x[1]); continue
        out.append(x)
    return [tuple(x) for x in out]

def post(a):
    te = load_masks(a.te_mask)
    if a.te_mask: log("transposon mask on %d contigs" % len(te))
    arr_by = dict(grouped(a.out + ".core.arrays.tsv", 8))
    fa = open(a.out + ".arrays.bed", "w"); fd = open(a.out + ".dups.bedpe", "w")
    if a.plot: os.makedirs(a.out + ".plots", exist_ok=True)
    rows = []; fam_off = 0; nblock = 0; ntot = nkeep = 0
    contigs = [l.split("\t")[0] for l in open(a.out + ".core.contigs.tsv")]
    dup_iter = grouped(a.out + ".core.dups.tsv", 9); pend = next(dup_iter, None)
    for ctg in contigs:
        raw = []
        if pend and pend[0] == ctg:
            raw = [(int(t[1]), int(t[2]), int(t[3]), int(t[4]), t[5], int(t[6]), float(t[7]) / 100, int(t[8])) for t in pend[1]
                   if float(t[7]) >= a.min_identity]
            pend = next(dup_iter, None)
        arrays = merge_pieces(arr_by.get(ctg, []))
        if not raw and not arrays: continue
        kept = gate(raw, arrays, te.get(ctg), a)
        ntot += len(raw); nkeep += len(kept)
        dups = sorted(d + (w,) for d, w in kept)
        tot = Counter()
        for x in arrays: tot[x[4]] += x[1] - x[0]
        fper = defaultdict(list)
        for x in arrays: fper[x[4]].append(x[2])
        # family label = running number + unit length in bp, e.g. F12[520]
        famname = {f: "F%d[%d]" % (n + 1 + fam_off, int(np.median(fper[f]))) for n, (f, _) in enumerate(tot.most_common())}
        fam_off += len(famname)
        for s, e, p, i, f, o, rid in arrays:
            col = "31,191,31" if o == "+" else "208,48,208" if o == "-" else "128,128,128"
            fa.write("%s\t%d\t%d\t%s|unit=%d|id=%.1f|copies=%.1f\t%d\t%s\t%d\t%d\t%s\n" % (
                ctg, s, e, famname[f], p, 100 * i, (e - s) / p, min(1000, int(1000 * i)), o if o in "+-" else ".", s, e, col))
        for n, d in enumerate(dups):
            fd.write("%s\t%d\t%d\t%s\t%d\t%d\tdup%d|%s\t%d\t+\t%s\t%.1f\t%d\n" % (
                ctg, d[0], d[1], ctg, d[2], d[3], n, d[8], d[5], d[4], 100 * d[6], (d[2] - d[0]) if d[4] == "+" else (d[3] - d[0])))
        ast = np.array([x[0] for x in arrays], np.int64) if arrays else np.zeros(0, np.int64)
        dp = np.array([d[0] for d in dups], np.int64) if dups else np.zeros(0, np.int64)
        creg = []
        for rs, re_ in call_regions(arrays, dups, a):
            r = describe(ctg, rs, re_, arrays, ast, dups, dp, famname, a)
            if r["array_bp"] + r["dup_bp"] < a.min_region or r["repeat_frac"] < a.min_frac: continue
            if not a.keep_simple and r["class"] in ("simple_tandem", "dup_pair"): continue
            if r["periodicity"] < a.min_periodicity: continue
            if not a.keep_simple and r["class"] == "array_cluster" and r["n_families"] == 1 and r["n_arrays"] < 3: continue
            creg.append(r)
        # neighbourhoods: structures closer than --link-gap share a block id
        i = 0
        while i < len(creg):
            j = i + 1
            while j < len(creg) and creg[j]["start"] - creg[j - 1]["end"] <= a.link_gap: j += 1
            if j - i > 1:
                nblock += 1
                for r in creg[i:j]: r["block"] = "B%d:%s:%d-%d(%d)" % (nblock, ctg, creg[i]["start"], creg[j - 1]["end"], j - i)
            else:
                creg[i]["block"] = "."
            i = j
        for r in creg:
            if a.plot and (r["length"] >= a.plot_min): plot_region(r, "%s.plots/%s_%d_%d.png" % (a.out, ctg, r["start"], r["end"]))
            for k in ("_dd", "_A", "_spec"): r.pop(k)
        rows += creg
    fa.close(); fd.close()
    with open(a.out + ".regions.tsv", "w") as f, open(a.out + ".regions.bed", "w") as b:
        f.write("\t".join(COLS) + "\n")
        for r in rows:
            f.write("\t".join(str(r[c]) for c in COLS) + "\n")
            b.write("%s\t%d\t%d\t%s\t%d\t.\n" % (r["contig"], r["start"], r["end"], r["class"], int(1000 * r["periodicity"])))
    log("segments: %d from core, %d passed the gate" % (ntot, nkeep))
    log("%d regions -> %s.regions.tsv" % (len(rows), a.out))

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--aln", help="FasTAN .1aln, or its PAF from ALNtoPAF")
    ap.add_argument("--seq", help="FASTA(.gz) or .1gdb that FasTAN was run on")
    ap.add_argument("-o", "--out", required=True, help="output prefix")
    ap.add_argument("-T", "--threads", type=int, default=8)
    ap.add_argument("--post-only", action="store_true", help="reuse <o>.core.* from an earlier run")
    ap.add_argument("--te-mask", help="comma-separated BED / .1ano files of transposons (e.g. from FastLTR -m, FasTIR -m); "
                    "short non-periodic segments inside them are ignored")
    ap.add_argument("--core", help="path to tanscape-core (default: next to this script or on PATH)")
    ap.add_argument("-v", "--verbose", action="store_true", help="show per-contig progress of the core")
    g = ap.add_argument_group("core: k-mer matching (changing these needs a full rerun)")
    g.add_argument("-k", type=int, default=13, help="k-mer size, odd (13)")
    g.add_argument("--sample", type=int, default=3, help="keep 1 in N k-mers (3)")
    g.add_argument("--max-dist", type=float, default=5e6, help="largest distance between copies (5e6)")
    g.add_argument("--block", type=float, default=16e6, help="block size; memory per thread grows with block + max-dist (16e6)")
    g.add_argument("--min-offset", type=int, default=200)
    g.add_argument("--max-next", type=int, default=12, help="each k-mer is paired with its next N occurrences (12)")
    g.add_argument("--mask-copies", type=float, default=4, help="arrays with >= this many units are masked from k-mer matching (4)")
    g.add_argument("--min-span", type=int, default=2000, help="shortest duplicated segment (2000)")
    g.add_argument("--min-hits", type=int, default=12)
    g.add_argument("--max-gap", type=int, default=1500)
    g.add_argument("--diag-width", type=int, default=300)
    g.add_argument("--min-copies", type=float, default=3, help="FasTAN hits with fewer units are left to the duplication layer (3)")
    g.add_argument("--min-array", type=int, default=500, help="ignore FasTAN arrays shorter than this (500)")
    g = ap.add_argument_group("post: strict gate for short segments")
    g.add_argument("--long-seg", type=int, default=15000, help="segments at least this long always count (15000)")
    g.add_argument("--min-run", type=int, default=6, help="P: copies needed in a periodic run (6)")
    g.add_argument("--period-tol", type=float, default=2.0, help="P: largest ratio between successive spacings (2.0)")
    g.add_argument("--anchor", type=int, default=1000, help="A: how close to an array a copy must end (1000)")
    g.add_argument("--coll-tol", type=int, default=2000, help="C: diagonal tolerance between collinear segments (2000)")
    g.add_argument("--coll-gap", type=int, default=50000, help="C: largest gap inside a collinear chain (50000)")
    g.add_argument("--coll-fill", type=float, default=0.15, help="C: share of the chain that must be matched (0.15)")
    g.add_argument("--max-occ", type=int, default=50, help="C: skip segments whose k-mers occur more often than this in the block (50)")
    g.add_argument("--min-identity", type=float, default=0, help="drop segments below this estimated %% identity (0)")
    g = ap.add_argument_group("post: regions")
    g.add_argument("--merge-gap", type=int, default=10000)
    g.add_argument("--link-gap", type=int, default=100000)
    g.add_argument("--link-reach", type=float, default=5)
    g.add_argument("--link-frac", type=float, default=0.2, help="shared copies needed to join two clusters, as a share of the smaller (0.2)")
    g.add_argument("--min-region", type=int, default=30000, help="smallest repeat content of a reported structure (30000)")
    g.add_argument("--min-frac", type=float, default=0.15)
    g.add_argument("--min-period-score", type=float, default=0.12)
    g.add_argument("--min-periodicity", type=float, default=0, help="only report structures with at least this periodicity (0 = all)")
    g.add_argument("--keep-simple", action="store_true", help="also report lone arrays and single dup pairs")
    g.add_argument("--max-tokens", type=int, default=40)
    ap.add_argument("--plot", action="store_true"); ap.add_argument("--plot-min", type=int, default=0, help="only plot regions at least this long")
    a = ap.parse_args()
    if not a.post_only:
        if not a.aln or not a.seq: sys.exit("--aln and --seq are required (or use --post-only)")
        t = time.time(); run_core(a); log("core done in %.0fs" % (time.time() - t))
    t = time.time(); post(a); log("post done in %.0fs" % (time.time() - t))

if __name__ == "__main__":
    main()
