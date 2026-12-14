/*  tanscape-core : heavy part of tanscape.
 *
 *  Reads a FASTA stream on stdin and a table of FasTAN arrays, and writes
 *    <out>.core.arrays.tsv   arrays cut at orientation switches, with family, orientation and
 *                            identity to the family representative
 *    <out>.core.dups.tsv     long-range duplicated segments (forward / inverted) found by chaining
 *                            sampled k-mer matches outside high-copy arrays
 *
 *  Memory is bounded by the block size, not by the contig: a contig is held 2-bit packed
 *  (3 bits/bp with the N and mask bitsets) and k-mer matching is done in blocks of -B bp that
 *  look -D bp ahead, one block per thread.
 *
 *  Plain C99 + POSIX threads: builds the same way on Linux and macOS.
 *  cc -O3 -o tanscape-core tanscape-core.c -lm -lpthread
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <unistd.h>
#include <pthread.h>
#include <sys/time.h>
static double now(void) { struct timeval t; gettimeofday(&t, NULL); return t.tv_sec + 1e-6 * t.tv_usec; }

typedef int64_t  i64;
typedef uint64_t u64;
typedef uint32_t u32;
typedef uint8_t  u8;

/* ---------------------------------------------------------------- parameters */
static int   K = 13, SAMP = 3, MAXNEXT = 12, MINHITS = 12, NTHREAD = 4, OCCCAP = 64, ABNEXT = 2;
static i64   MAXDIST = 5000000, BLOCK = 16000000, MINOFF = 200, MINSPAN = 2000, MAXGAP = 1500, DIAGW = 300;
static double MASKCOPIES = 4;
static const u64 M64 = 0x9E3779B97F4A7C15ull;

static void die(const char *m) { fprintf(stderr, "tanscape-core: %s\n", m); exit(1); }
static void *xmalloc(size_t n) { void *p = malloc(n ? n : 1); if (!p) die("out of memory"); return p; }
static void *xrealloc(void *q, size_t n) { void *p = realloc(q, n ? n : 1); if (!p) die("out of memory"); return p; }

/* ---------------------------------------------------------------- contig storage */
static u8  *SEQ = NULL, *NBIT = NULL, *MBIT = NULL;   /* 2-bit bases, N bitset, mask bitset */
static i64  SLEN = 0, SCAP = 0;
#define BASE(i)  ((SEQ[(i) >> 2] >> (((i) & 3) << 1)) & 3)
#define ISN(i)   ((NBIT[(i) >> 3] >> ((i) & 7)) & 1)
#define ISM(i)   ((MBIT[(i) >> 3] >> ((i) & 7)) & 1)

static void seq_reserve(i64 n)
{ if (n <= SCAP) return;
  i64 c = SCAP ? SCAP : (1 << 20);
  while (c < n) c *= 2;
  SEQ = xrealloc(SEQ, c / 4 + 8); NBIT = xrealloc(NBIT, c / 8 + 8);
  memset(SEQ + SCAP / 4, 0, c / 4 + 8 - SCAP / 4); memset(NBIT + SCAP / 8, 0, c / 8 + 8 - SCAP / 8);
  SCAP = c;
}
static inline void seq_push(int ch)
{ static signed char lut[256]; static int init = 0;
  if (!init) { memset(lut, -1, 256); lut['A']=lut['a']=0; lut['C']=lut['c']=1; lut['G']=lut['g']=2; lut['T']=lut['t']=3; init = 1; }
  if (SLEN >= SCAP) seq_reserve(SLEN + 1);
  int c = lut[ch];
  if (c < 0) NBIT[SLEN >> 3] |= 1 << (SLEN & 7);
  else       SEQ[SLEN >> 2] |= c << ((SLEN & 3) << 1);
  SLEN++;
}

/* ---------------------------------------------------------------- k-mers */
/* all valid k-mers starting in [a,b): canonical code, strand (1 = forward is canonical), start */
typedef struct { u64 *code; u8 *st; i64 *pos; i64 n, cap; } KList;
static void klist_scan(KList *L, i64 a, i64 b)
{ L->n = 0;
  if (b > SLEN) b = SLEN;
  i64 need = b - a; if (need < 0) need = 0;
  if (need > L->cap) { L->cap = need; L->code = xrealloc(L->code, need * 8); L->st = xrealloc(L->st, need); L->pos = xrealloc(L->pos, need * 8); }
  u64 f = 0, r = 0, mask = (K == 32) ? ~0ull : ((1ull << (2 * K)) - 1);
  int run = 0;
  for (i64 i = a; i < b; i++)
    { if (ISN(i)) { run = 0; f = r = 0; continue; }
      u64 c = BASE(i);
      f = ((f << 2) | c) & mask;
      r = (r >> 2) | ((3 - c) << (2 * (K - 1)));
      if (++run >= K)
        { i64 n = L->n++;
          if (f < r) { L->code[n] = f; L->st[n] = 1; } else { L->code[n] = r; L->st[n] = 0; }
          L->pos[n] = i - K + 1;
        }
    }
}
static int cmp_u64(const void *a, const void *b) { u64 x = *(const u64 *)a, y = *(const u64 *)b; return x < y ? -1 : x > y; }

/* ---------------------------------------------------------------- arrays */
typedef struct { i64 s, e; int per; double idn; int fam, rep; } Arr;
typedef struct { i64 s, e; int per; double idn; int fam; char ori; double refid; } Piece;

#define SK 128
typedef struct { u64 km[SK]; int n; int arr;          /* sketch of the representative */
                 u64 *okey; u8 *ostr; int on;         /* orientation reference: pure-strand k-mers */
                 u64 *ikey; int in; } Rep;            /* identity reference: all k-mers of the sample */

typedef struct { u64 key; int rep, next; } HEnt;
static HEnt *HE = NULL; static int HN = 0, HC = 0; static int *HB = NULL; static int HBITS = 0;
static void hinit(int n) { HBITS = 10; while ((1 << HBITS) < 4 * n * SK / 8 + 1024) HBITS++; HB = xmalloc(sizeof(int) << HBITS); memset(HB, -1, sizeof(int) << HBITS); HN = 0; }
static inline u32 hidx(u64 k) { return (u32)((k * M64) >> (64 - HBITS)); }
static void hadd(u64 k, int rep) { if (HN == HC) { HC = HC ? 2 * HC : 4096; HE = xrealloc(HE, HC * sizeof(HEnt)); } u32 b = hidx(k); HE[HN] = (HEnt){k, rep, HB[b]}; HB[b] = HN++; }

typedef struct { u64 code; u32 cnt, fw; } KC;
static int cmp_kc_hash(const void *a, const void *b) { u64 x = ((const KC *)a)->code * M64 >> 8, y = ((const KC *)b)->code * M64 >> 8; return x < y ? -1 : x > y; }

/* consensus k-mers of an array: present in a good share of the units, bottom-SK by hash */
static int sketch(KList *L, Arr *A, u64 *out, u64 **allkeys, int *nall)
{ i64 span = A->e - A->s, w = 6 * (i64)A->per; if (w < 6000) w = 6000; if (w > 60000) w = 60000; if (span > w) span = w;
  klist_scan(L, A->s, A->s + span);
  if (L->n == 0) { if (nall) *nall = 0; return 0; }
  u64 *tmp = xmalloc(L->n * 8); memcpy(tmp, L->code, L->n * 8); qsort(tmp, L->n, 8, cmp_u64);
  KC *kc = xmalloc(L->n * sizeof(KC)); int m = 0;
  for (i64 i = 0; i < L->n; ) { i64 j = i; while (j < L->n && tmp[j] == tmp[i]) j++; kc[m++] = (KC){tmp[i], (u32)(j - i), 0}; i = j; }
  if (allkeys) { *allkeys = xmalloc(m * 8); for (int i = 0; i < m; i++) (*allkeys)[i] = kc[i].code; *nall = m; }
  int need = (int)(0.3 * span / A->per); if (need < 2) need = 2;
  int sel = 0;
  for (int pass = 0; pass < 3 && sel < 8; pass++)
    { int thr = pass == 0 ? need : pass == 1 ? 2 : 1; sel = 0;
      for (int i = 0; i < m; i++) if ((int)kc[i].cnt >= thr) sel++;
      if (sel >= 8 || pass == 2) { int t = 0; for (int i = 0; i < m; i++) if ((int)kc[i].cnt >= thr) kc[t++] = kc[i]; sel = t; break; }
    }
  qsort(kc, sel, sizeof(KC), cmp_kc_hash);
  int n = sel < SK ? sel : SK;
  for (int i = 0; i < n; i++) out[i] = kc[i].code;
  free(tmp); free(kc);
  return n;
}

static int cmp_arr_len(const void *a, const void *b) { const Arr *x = *(Arr *const *)a, *y = *(Arr *const *)b; i64 lx = x->e - x->s, ly = y->e - y->s; return lx > ly ? -1 : lx < ly; }
typedef struct { u64 code; u32 n, fw; } OS;
static int cmp_os(const void *a, const void *b) { u64 x = ((const OS *)a)->code, y = ((const OS *)b)->code; return x < y ? -1 : x > y; }

static void build_orient_ref(KList *L, Arr *A, Rep *R)
{ i64 w = 4 * (i64)A->per; if (w < 1000) w = 1000; if (w > A->e - A->s) w = A->e - A->s;
  klist_scan(L, A->s, A->s + w);
  OS *o = xmalloc((L->n + 1) * sizeof(OS));
  for (i64 i = 0; i < L->n; i++) o[i] = (OS){L->code[i], 1, L->st[i]};
  qsort(o, L->n, sizeof(OS), cmp_os);
  R->okey = xmalloc((L->n + 1) * 8); R->ostr = xmalloc(L->n + 1); R->on = 0;
  for (i64 i = 0; i < L->n; )
    { i64 j = i; u32 fw = 0; while (j < L->n && o[j].code == o[i].code) fw += o[j++].fw;
      if (fw == 0 || fw == (u32)(j - i)) { R->okey[R->on] = o[i].code; R->ostr[R->on++] = fw > 0; }
      i = j;
    }
  free(o);
}
static inline int bfind(const u64 *a, int n, u64 k) { int lo = 0, hi = n; while (lo < hi) { int m = (lo + hi) >> 1; if (a[m] < k) lo = m + 1; else hi = m; } return (lo < n && a[lo] == k) ? lo : -1; }

/* walk an array, call orientation in bins against the family reference, cut at switches */
static void split_orient(KList *L, Arr *A, Rep *R, Piece **out, int *nout, int *cap)
{ i64 s = A->s, e = A->e, step = 3 * (i64)A->per; if (step < 500) step = 500; if ((e - s) / 2000 > step) step = (e - s) / 2000;
  i64 nb = (e - s) / step; if (nb < 1) nb = 1;
  int *tot = calloc(nb, sizeof(int)), *net = calloc(nb, sizeof(int)); signed char *call = xmalloc(nb);
  i64 hn = 0, hc = 1024; i64 *hp = xmalloc(hc * 8); signed char *hv = xmalloc(hc);
  i64 nk = 0, nin = 0;
  for (i64 x = s; x < e; x += 1 << 22)
    { i64 y = x + (1 << 22) + K - 1; if (y > e) y = e;
      klist_scan(L, x, y);
      for (i64 i = 0; i < L->n; i++)
        { if (L->pos[i] >= x + (1 << 22)) break;
          nk++;
          if (R->in && bfind(R->ikey, R->in, L->code[i]) >= 0) nin++;
          int j = bfind(R->okey, R->on, L->code[i]); if (j < 0) continue;
          if (hn == hc) { hc *= 2; hp = xrealloc(hp, hc * 8); hv = xrealloc(hv, hc); }
          int v = (L->st[i] == R->ostr[j]) ? 1 : -1;
          hp[hn] = L->pos[i]; hv[hn++] = v;
          i64 b = (L->pos[i] - s) / step; if (b >= nb) b = nb - 1;
          tot[b]++; net[b] += v;
        }
    }
  double refid = nk ? pow((double)nin / nk, 1.0 / K) : 0;
  for (i64 b = 0; b < nb; b++) call[b] = tot[b] < 5 ? 0 : net[b] >= 0.3 * tot[b] ? 1 : net[b] <= -0.3 * tot[b] ? -1 : 0;
  for (i64 b = 1; b < nb; b++) if (!call[b] && call[b - 1]) call[b] = call[b - 1];
  for (i64 b = nb - 2; b >= 0; b--) if (!call[b] && call[b + 1]) call[b] = call[b + 1];
  i64 *cs = xmalloc((hn + 1) * 8); cs[0] = 0; for (i64 i = 0; i < hn; i++) cs[i + 1] = cs[i] + hv[i];
  i64 cut0 = s; signed char o0 = call[0];
#define EMIT(a_, b_, o_) do { if ((b_) - (a_) >= 200) { if (*nout == *cap) { *cap = *cap ? 2 * *cap : 1024; *out = xrealloc(*out, *cap * sizeof(Piece)); } \
        (*out)[(*nout)++] = (Piece){a_, b_, A->per, A->idn, A->fam, (o_) > 0 ? '+' : (o_) < 0 ? '-' : '?', refid}; } } while (0)
  for (i64 b = 1; b < nb; b++)
    if (call[b] != call[b - 1])
      { i64 lo = 0, hi = hn, t; i64 a1 = s + (b - 1) * step, a2 = s + (b + 1) * step; if (a2 > e) a2 = e;
        { i64 l = 0, h = hn; while (l < h) { i64 m = (l + h) / 2; if (hp[m] < a1) l = m + 1; else h = m; } lo = l; }
        { i64 l = 0, h = hn; while (l < h) { i64 m = (l + h) / 2; if (hp[m] < a2) l = m + 1; else h = m; } hi = l; }
        i64 cut = s + b * step;
        if (hi > lo)
          { t = lo; for (i64 i = lo; i <= hi; i++) if (call[b - 1] > 0 ? cs[i] > cs[t] : cs[i] < cs[t]) t = i;
            cut = hp[t < hn ? t : hn - 1];
          }
        if (cut < cut0) cut = cut0;
        EMIT(cut0, cut, o0); cut0 = cut; o0 = call[b];
      }
  EMIT(cut0, e, o0);
  free(tot); free(net); free(call); free(hp); free(hv); free(cs);
}

static int cmp_piece(const void *a, const void *b) { i64 x = ((const Piece *)a)->s, y = ((const Piece *)b)->s; return x < y ? -1 : x > y; }

static void do_arrays(const char *ctg, Arr *A, int na, FILE *fo)
{ if (na == 0) return;
  KList L = {0};
  Arr **ord = xmalloc(na * sizeof(Arr *)); for (int i = 0; i < na; i++) ord[i] = A + i;
  qsort(ord, na, sizeof(Arr *), cmp_arr_len);
  Rep *reps = NULL; int nr = 0, rc = 0; hinit(na < 4096 ? na : 4096);
  u64 sk[SK]; int *vr = xmalloc(4096 * sizeof(int)), *vc = xmalloc(4096 * sizeof(int));
  for (int t = 0; t < na; t++)
    { Arr *a = ord[t]; u64 *all = NULL; int nall = 0;
      int n = sketch(&L, a, sk, &all, &nall);
      a->fam = -1;
      if (n == 0) { free(all); continue; }
      int nv = 0;
      for (int i = 0; i < n; i++)
        for (int h = HB[hidx(sk[i])]; h >= 0; h = HE[h].next)
          if (HE[h].key == sk[i])
            { int j; for (j = 0; j < nv; j++) if (vr[j] == HE[h].rep) { vc[j]++; break; }
              if (j == nv && nv < 4096) { vr[nv] = HE[h].rep; vc[nv++] = 1; }
            }
      int best = -1, bv = 0; for (int j = 0; j < nv; j++) if (vc[j] > bv) { bv = vc[j]; best = vr[j]; }
      if (best >= 0) { int mn = n < reps[best].n ? n : reps[best].n; if ((double)bv / mn < 0.25) best = -1; }
      if (best < 0)
        { if (nr == rc) { rc = rc ? 2 * rc : 256; reps = xrealloc(reps, rc * sizeof(Rep)); }
          Rep *R = reps + nr; memset(R, 0, sizeof(Rep)); memcpy(R->km, sk, n * 8); R->n = n; R->arr = (int)(a - A);
          R->ikey = all; R->in = nall; all = NULL;
          for (int i = 0; i < n; i++) hadd(sk[i], nr);
          build_orient_ref(&L, a, R);
          best = nr++;
        }
      free(all);
      a->fam = best;
    }
  Piece *P = NULL; int np = 0, pc = 0;
  for (int i = 0; i < na; i++)
    { if (A[i].fam < 0) { if (np == pc) { pc = pc ? 2 * pc : 1024; P = xrealloc(P, pc * sizeof(Piece)); } P[np++] = (Piece){A[i].s, A[i].e, A[i].per, A[i].idn, -1, '?', 0}; continue; }
      split_orient(&L, A + i, reps + A[i].fam, &P, &np, &pc);
    }
  qsort(P, np, sizeof(Piece), cmp_piece);
  for (int i = 0; i < np; i++)
    fprintf(fo, "%s\t%lld\t%lld\t%d\t%c\t%d\t%.4f\t%.4f\n", ctg, (long long)P[i].s, (long long)P[i].e, P[i].fam, P[i].ori, P[i].per, P[i].idn, P[i].refid);
  for (int i = 0; i < nr; i++) { free(reps[i].okey); free(reps[i].ostr); free(reps[i].ikey); }
  free(reps); free(P); free(ord); free(vr); free(vc); free(HB); HB = NULL; free(L.code); free(L.st); free(L.pos);
}

/* ---------------------------------------------------------------- duplicated segments */
typedef struct { u64 code; u32 pos; u32 st; } Ent;
typedef struct { u64 key; u32 q; u32 occ; } Pair;        /* key = rev<<63 | bin<<32 | p */
typedef struct { i64 p0, p1, q0, q1, diag; int rev, hits, nk, occ; } Seg;

static void radix_ent(Ent *a, Ent *t, i64 n, int bits)
{ for (int sh = 0; sh < bits; sh += 11)
    { i64 cnt[2049] = {0};
      for (i64 i = 0; i < n; i++) cnt[((a[i].code >> sh) & 2047) + 1]++;
      for (int i = 0; i < 2048; i++) cnt[i + 1] += cnt[i];
      for (i64 i = 0; i < n; i++) t[cnt[(a[i].code >> sh) & 2047]++] = a[i];
      Ent *x = a; a = t; t = x;
    }
  if (((bits + 10) / 11) & 1) memcpy(t, a, n * sizeof(Ent));   /* result must end in the caller's array */
}
static void radix_pair(Pair *a, Pair *t, i64 n)
{ int passes = 0;
  for (int sh = 0; sh < 64; sh += 11, passes++)
    { i64 cnt[2049] = {0};
      for (i64 i = 0; i < n; i++) cnt[((a[i].key >> sh) & 2047) + 1]++;
      for (int i = 0; i < 2048; i++) cnt[i + 1] += cnt[i];
      for (i64 i = 0; i < n; i++) t[cnt[(a[i].key >> sh) & 2047]++] = a[i];
      Pair *x = a; a = t; t = x;
    }
  if (passes & 1) memcpy(t, a, n * sizeof(Pair));
}
static int cmp_u32(const void *a, const void *b) { u32 x = *(const u32 *)a, y = *(const u32 *)b; return x < y ? -1 : x > y; }
static inline i64 lower_u32(const u32 *a, i64 n, i64 v) { i64 lo = 0, hi = n; while (lo < hi) { i64 m = (lo + hi) >> 1; if ((i64)a[m] < v) lo = m + 1; else hi = m; } return lo; }

typedef struct { Seg *s; i64 n, cap; } SegV;
static void segv_push(SegV *v, Seg x) { if (v->n == v->cap) { v->cap = v->cap ? 2 * v->cap : 4096; v->s = xrealloc(v->s, v->cap * sizeof(Seg)); } v->s[v->n++] = x; }

static void do_block(i64 b0, SegV *out)
{ i64 lo = b0, hi = b0 + BLOCK + MAXDIST; if (hi > SLEN) hi = SLEN;
  i64 prim = BLOCK;                                    /* pairs are owned by the block holding p */
  i64 cap = (hi - lo) / SAMP + (hi - lo) / 16 + 1024, n = 0;
  Ent *E = xmalloc(cap * sizeof(Ent)); u32 *spos = xmalloc(cap * 4);
  u64 f = 0, r = 0, mask = (K == 32) ? ~0ull : ((1ull << (2 * K)) - 1); int run = 0;
  for (i64 i = lo; i < hi; i++)
    { if (ISN(i)) { run = 0; f = r = 0; continue; }
      u64 c = BASE(i);
      f = ((f << 2) | c) & mask; r = (r >> 2) | ((3 - c) << (2 * (K - 1)));
      if (++run < K) continue;
      i64 p = i - K + 1;
      u64 can = f < r ? f : r;
      if (((can * M64) >> 40) % (u64)SAMP) continue;
      if (ISM(p)) continue;
      if (n == cap) { cap = cap * 3 / 2; E = xrealloc(E, cap * sizeof(Ent)); spos = xrealloc(spos, cap * 4); }
      E[n] = (Ent){can, (u32)(p - lo), f < r}; spos[n++] = (u32)(p - lo);
    }
  if (n < 2) { free(E); free(spos); return; }
  { Ent *T = xmalloc(n * sizeof(Ent)); radix_ent(E, T, n, 2 * K); free(T); }
  i64 pc = n / 2 + 1024, np = 0; Pair *P = xmalloc(pc * sizeof(Pair));
  for (i64 g0 = 0; g0 < n; )
    { i64 g1 = g0 + 1; while (g1 < n && E[g1].code == E[g0].code) g1++;
      i64 occ = g1 - g0; int m = occ <= OCCCAP ? MAXNEXT : ABNEXT;
      for (i64 i = g0; i < g1 && E[i].pos < prim; i++)
        for (int j = 1; j <= m && i + j < g1; j++)
          { i64 d = (i64)E[i + j].pos - E[i].pos;
            if (d > MAXDIST) break;
            if (d < MINOFF) continue;
            if (np == pc) { pc = pc * 3 / 2; P = xrealloc(P, pc * sizeof(Pair)); }
            P[np++] = (Pair){((u64)(E[i].st != E[i + j].st) << 63) | E[i].pos, E[i + j].pos, (u32)(occ > 65535 ? 65535 : occ)};
          }
      g0 = g1;
    }
  free(E);
  if (np == 0) { free(P); free(spos); return; }
  Pair *T = xmalloc(np * sizeof(Pair)); u32 *ob = NULL; i64 obc = 0;
  int first = (b0 == 0), last = (b0 + BLOCK >= SLEN);
  for (int shift = 0; shift < 2; shift++)
    { for (i64 i = 0; i < np; i++)
        { u64 rev = P[i].key >> 63; i64 p = (u32)P[i].key, q = P[i].q;
          i64 dg = rev ? p + q : q - p;
          u64 bin = (u64)((dg + shift * (DIAGW / 2)) / DIAGW);
          P[i].key = (rev << 63) | (bin << 32) | (u64)p;
        }
      radix_pair(P, T, np);
      for (i64 s = 0; s < np; )
        { i64 e = s + 1; u32 qmin = P[s].q, qmax = P[s].q;
          while (e < np && (P[e].key >> 32) == (P[s].key >> 32) && (i64)(u32)P[e].key - (i64)(u32)P[e - 1].key <= MAXGAP)
            { if (P[e].q < qmin) qmin = P[e].q; if (P[e].q > qmax) qmax = P[e].q; e++; }
          i64 hits = e - s, p0 = (u32)P[s].key, p1 = (u32)P[e - 1].key + K, span = p1 - p0;
          int edge = (!first && p0 < MAXGAP) || (!last && p1 > prim - MAXGAP);
          if ((hits >= MINHITS && span >= MINSPAN) || (edge && hits >= 3))
            { if (hits > obc) { obc = hits * 2; ob = xrealloc(ob, obc * 4); }
              for (i64 i = s; i < e; i++) ob[i - s] = P[i].occ;
              qsort(ob, hits, 4, cmp_u32);
              i64 q0 = qmin, q1 = (i64)qmax + K;
              i64 n1 = lower_u32(spos, n, p1 - K + 1) - lower_u32(spos, n, p0);
              i64 n2 = lower_u32(spos, n, q1 - K + 1) - lower_u32(spos, n, q0);
              i64 nk = n1 < n2 ? n1 : n2; if (nk < hits) nk = hits;
              int rev = (int)(P[s].key >> 63);
              i64 dg = rev ? (p0 + lo) + ((i64)P[s].q + lo) : (i64)P[s].q - p0;
              segv_push(out, (Seg){p0 + lo, p1 + lo, q0 + lo, q1 + lo, dg, rev, (int)hits, (int)nk, (int)ob[hits / 2]});
            }
          s = e;
        }
    }
  free(P); free(T); free(spos); free(ob);
}

static int SHIFT;
static int cmp_seg(const void *a, const void *b)
{ const Seg *x = a, *y = b;
  if (x->rev != y->rev) return x->rev - y->rev;
  i64 bx = (x->diag + SHIFT * (DIAGW / 2)) / DIAGW, by = (y->diag + SHIFT * (DIAGW / 2)) / DIAGW;
  if (bx != by) return bx < by ? -1 : 1;
  return x->p0 < y->p0 ? -1 : x->p0 > y->p0;
}
static int cmp_seg_pos(const void *a, const void *b) { const Seg *x = a, *y = b; if (x->p0 != y->p0) return x->p0 < y->p0 ? -1 : 1; return x->q0 < y->q0 ? -1 : x->q0 > y->q0; }

/* remove the second view of a segment (two binnings) and stitch pieces cut at block borders */
static i64 merge_segs(Seg *s, i64 n)
{ for (SHIFT = 0; SHIFT < 2; SHIFT++)
    { qsort(s, n, sizeof(Seg), cmp_seg);
      i64 m = 0;
      for (i64 i = 0; i < n; i++)
        { if (m)
            { Seg *c = s + m - 1, *t = s + i;
              i64 bc = (c->diag + SHIFT * (DIAGW / 2)) / DIAGW, bt = (t->diag + SHIFT * (DIAGW / 2)) / DIAGW;
              if (c->rev == t->rev && bc == bt && t->p0 <= c->p1 + MAXGAP)
                { i64 ov = (c->p1 < t->p1 ? c->p1 : t->p1) - t->p0;
                  i64 lc = c->p1 - c->p0, lt = t->p1 - t->p0, mn = lc < lt ? lc : lt;
                  if (ov > mn / 2) { if (t->hits > c->hits) { c->hits = t->hits; c->nk = t->nk; c->occ = t->occ; } }
                  else { c->hits += t->hits; c->nk += t->nk; if (t->occ > c->occ) c->occ = t->occ; }
                  if (t->p1 > c->p1) c->p1 = t->p1;
                  if (t->q0 < c->q0) c->q0 = t->q0;
                  if (t->q1 > c->q1) c->q1 = t->q1;
                  continue;
                }
            }
          s[m++] = s[i];
        }
      n = m;
    }
  return n;
}

typedef struct { i64 next, nb; SegV *all; pthread_mutex_t mu; } Work;
static void *block_worker(void *arg)
{ Work *w = arg;
  for (;;)
    { pthread_mutex_lock(&w->mu); i64 b = w->next++; pthread_mutex_unlock(&w->mu);
      if (b >= w->nb) break;
      SegV loc = {0};
      do_block(b * BLOCK, &loc);
      pthread_mutex_lock(&w->mu);
      for (i64 i = 0; i < loc.n; i++) segv_push(w->all, loc.s[i]);
      pthread_mutex_unlock(&w->mu);
      free(loc.s);
    }
  return NULL;
}

static void do_dups(const char *ctg, FILE *fo)
{ i64 nb = (SLEN + BLOCK - 1) / BLOCK;
  SegV all = {0};
  Work w = {0, nb, &all, PTHREAD_MUTEX_INITIALIZER};
  int nt = NTHREAD < 1 ? 1 : NTHREAD; if (nt > nb) nt = (int)nb;
  if (nt <= 1) block_worker(&w);
  else
    { pthread_t *th = xmalloc(nt * sizeof(pthread_t));
      for (int t = 0; t < nt; t++) if (pthread_create(th + t, NULL, block_worker, &w)) die("cannot start thread");
      for (int t = 0; t < nt; t++) pthread_join(th[t], NULL);
      free(th);
    }
  i64 n = merge_segs(all.s, all.n);
  qsort(all.s, n, sizeof(Seg), cmp_seg_pos);
  for (i64 i = 0; i < n; i++)
    { Seg *s = all.s + i;
      if (s->hits < MINHITS || s->p1 - s->p0 < MINSPAN) continue;
      double fr = (double)s->hits / (s->nk > s->hits ? s->nk : s->hits);
      fprintf(fo, "%s\t%lld\t%lld\t%lld\t%lld\t%c\t%d\t%.2f\t%d\n", ctg, (long long)s->p0, (long long)s->p1, (long long)s->q0, (long long)s->q1,
              s->rev ? '-' : '+', s->hits, 100 * pow(fr, 1.0 / K), s->occ);
    }
  free(all.s);
}

/* ---------------------------------------------------------------- arrays table (hash by contig name) */
typedef struct { char *name; Arr *a; int n, cap; } CtgArr;
static CtgArr *CA = NULL; static int NCA = 0, CCA = 0;
static int cmp_ca(const void *a, const void *b) { return strcmp(((const CtgArr *)a)->name, ((const CtgArr *)b)->name); }
static void load_arrays(const char *path)
{ FILE *f = fopen(path, "r"); if (!f) die("cannot open arrays table");
  char name[4096], last[4096] = ""; long long s, e; int per; double idn; int cur = -1;
  while (fscanf(f, "%4095s %lld %lld %d %lf", name, &s, &e, &per, &idn) == 5)
    { if (strcmp(name, last))
        { cur = -1; for (int i = 0; i < NCA; i++) if (!strcmp(CA[i].name, name)) { cur = i; break; }
          if (cur < 0) { if (NCA == CCA) { CCA = CCA ? 2 * CCA : 1024; CA = xrealloc(CA, CCA * sizeof(CtgArr)); } cur = NCA++; CA[cur] = (CtgArr){strdup(name), NULL, 0, 0}; }
          strcpy(last, name);
        }
      CtgArr *c = CA + cur;
      if (c->n == c->cap) { c->cap = c->cap ? 2 * c->cap : 64; c->a = xrealloc(c->a, c->cap * sizeof(Arr)); }
      c->a[c->n++] = (Arr){s, e, per < 1 ? 1 : per, idn, -1, 0};
    }
  fclose(f);
  qsort(CA, NCA, sizeof(CtgArr), cmp_ca);
}
static CtgArr *find_arrays(const char *name) { CtgArr k = {(char *)name, NULL, 0, 0}; return NCA ? bsearch(&k, CA, NCA, sizeof(CtgArr), cmp_ca) : NULL; }

/* ---------------------------------------------------------------- main */
static void process(const char *ctg, FILE *fa, FILE *fd)
{ if (SLEN == 0) return;
  double t0 = now();
  CtgArr *c = find_arrays(ctg);
  MBIT = calloc(SLEN / 8 + 8, 1); if (!MBIT) die("out of memory");
  int na = 0;
  if (c)
    { for (int i = 0; i < c->n; i++) { if (c->a[i].e > SLEN) c->a[i].e = SLEN; if (c->a[i].s < 0) c->a[i].s = 0; }
      for (int i = 0; i < c->n; i++)
        if (c->a[i].e > c->a[i].s && (double)(c->a[i].e - c->a[i].s) / c->a[i].per >= MASKCOPIES)
          for (i64 p = c->a[i].s; p < c->a[i].e; p++) MBIT[p >> 3] |= 1 << (p & 7);
      do_arrays(ctg, c->a, c->n, fa); na = c->n;
    }
  do_dups(ctg, fd);
  free(MBIT); MBIT = NULL;
  fflush(fa); fflush(fd);
  fprintf(stderr, "[tanscape-core] %s: %lld bp, %d arrays, %.1fs\n", ctg, (long long)SLEN, na, now() - t0);
}

int main(int argc, char **argv)
{ const char *arr = NULL, *out = NULL; int c;
  while ((c = getopt(argc, argv, "a:o:k:s:D:B:m:n:c:S:H:G:W:T:")) >= 0)
    switch (c)
      { case 'a': arr = optarg; break;       case 'o': out = optarg; break;
        case 'k': K = atoi(optarg); break;   case 's': SAMP = atoi(optarg); break;
        case 'D': MAXDIST = atoll(optarg); break; case 'B': BLOCK = atoll(optarg); break;
        case 'm': MINOFF = atoll(optarg); break;  case 'n': MAXNEXT = atoi(optarg); break;
        case 'c': MASKCOPIES = atof(optarg); break; case 'S': MINSPAN = atoll(optarg); break;
        case 'H': MINHITS = atoi(optarg); break;  case 'G': MAXGAP = atoll(optarg); break;
        case 'W': DIAGW = atoll(optarg); break;   case 'T': NTHREAD = atoi(optarg); break;
        default: die("usage: tanscape-core -a arrays.tsv -o prefix [options] < genome.fa");
      }
  if (!arr || !out) die("usage: tanscape-core -a arrays.tsv -o prefix [-k 13 -s 3 -D 5000000 -B 16000000 -T 4 ...] < genome.fa");
  if (K < 9 || K > 31 || !(K & 1)) die("-k must be odd, 9..31");
  if (BLOCK + MAXDIST >= 0xfff00000ll) die("-B + -D must stay below 4 Gb");
  load_arrays(arr);
  char path[8192]; snprintf(path, sizeof path, "%s.core.arrays.tsv", out); FILE *fa = fopen(path, "w");
  snprintf(path, sizeof path, "%s.core.dups.tsv", out); FILE *fd = fopen(path, "w");
  snprintf(path, sizeof path, "%s.core.contigs.tsv", out); FILE *fc = fopen(path, "w");
  if (!fa || !fd || !fc) die("cannot write output");
  static char buf[1 << 22]; char name[4096] = ""; int inhdr = 0, hn = 0, have = 0; size_t got;
  while ((got = fread(buf, 1, sizeof buf, stdin)) > 0)
    for (size_t i = 0; i < got; i++)
      { int ch = (unsigned char)buf[i];
        if (inhdr)
          { if (ch == '\n') { inhdr = 0; name[hn] = 0; char *sp = strpbrk(name, " \t\r"); if (sp) *sp = 0; }
            else if (hn < 4095) name[hn++] = ch;
          }
        else if (ch == '>')
          { if (have) { fprintf(fc, "%s\t%lld\n", name, (long long)SLEN); process(name, fa, fd); }
            have = 1; inhdr = 1; hn = 0;
            memset(SEQ ? SEQ : (u8 *)"", 0, SEQ ? SCAP / 4 + 8 : 0); if (NBIT) memset(NBIT, 0, SCAP / 8 + 8);
            SLEN = 0;
          }
        else if (ch > ' ') seq_push(ch);
      }
  if (have) { fprintf(fc, "%s\t%lld\n", name, (long long)SLEN); process(name, fa, fd); }
  fclose(fa); fclose(fd); fclose(fc);
  return 0;
}
