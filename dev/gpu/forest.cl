// Compile-time: P (features), MTRY, S (max draws of a small node), L (work-group), LOGL
#pragma OPENCL EXTENSION cl_khr_int64_base_atomics : enable
#define CNT_BITS 22
#define CNT_MASK ((1L << CNT_BITS) - 1)
#define NONE 0xFFFFFFFFu
#define SMALL 0x80000000u

inline ulong mix64(ulong z) {
  z += 0x9E3779B97F4A7C15UL;
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9UL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBUL;
  return z ^ (z >> 31);
}
inline uint mix32(uint x) {
  x ^= x >> 16; x *= 0x7feb352dU; x ^= x >> 15; x *= 0x846ca68bU; x ^= x >> 16;
  return x;
}
// k-th draw without replacement from 0..P-1: Fisher-Yates with keyed swaps, traced back
// from position k, so no state is kept between draws
inline uint fy(uint key, uint i) { return i + mul_hi(mix32(key + i * 0x9E3779B9U), (uint)P - i); }
inline uint pick(uint key, uint k) {
  uint x = fy(key, k);
  for (uint i = k; i-- > 0;) if (fy(key, i) == x) x = i;
  return x;
}

kernel void clear_u32(global uint* a, uint v) { a[get_global_id(0)] = v; }
kernel void clear_u64(global ulong* a) { a[get_global_id(0)] = 0; }

// one bootstrap draw
kernel void draw(global uint* w, uint n, ulong seed, uint tree0) {
  const ulong g = get_global_id(0);
  const uint t = (uint)(g / n);
  const ulong u = mix64(mix64(seed ^ mix64((ulong)(t + tree0) + 1)) + (g % n));
  atomic_inc(&w[(ulong)t * n + mul_hi(u, (ulong)n)]);
}
kernel void init_slot(global const uint* w, global uint* slot, uint n) {
  const uint e = get_global_id(0);
  slot[e] = w[e] ? e / n : NONE;
}

// list of the entries (tree, row) still in large nodes; the order does not matter
kernel void compact_all(global const uint* slot, global uint* list, volatile global uint* len) {
  const uint e = get_global_id(0);
  if (slot[e] < SMALL) list[atomic_inc(len)] = e;
}
kernel void compact(global const uint* slot, global const uint* from, global uint* list,
                    volatile global uint* len) {
  const uint e = from[get_global_id(0)];
  if (slot[e] < SMALL) list[atomic_inc(len)] = e;
}

// Bin of the code at distance d from the lower end of a node's range of `width` codes, nb bins.
// Bins are single codes at both ends of the range and widen towards the middle, up to 2^c
// codes: a signal in the tails needs fine splits there. The host has the same function.
inline uint half_bin(uint d, uint c, uint lm) {
  if (d < (2u << lm)) return d;
  const uint sh = min(31 - clz(d) - lm, c);
  return (sh << lm) + (d >> sh);
}
inline uint bin_of(uint d, uint width, uint nb, uint c) {
  if (width <= nb) return d;
  const uint lm = nb >= 512 ? 4 : 3;
  return d < width / 2 ? half_bin(d, c, lm) : nb - 1 - half_bin(width - 1 - d, c, lm);
}

// histograms of the slots s0 <= s < s1
kernel void hist(global const uint* list, global const uint* slot, global const uint* w, global const ushort* codes,
                 global const int* q, global const ushort4* var,
                 volatile global long* h, uint n, uint s0, uint s1, uint nb) {
  const uint e = list[get_global_id(0)];
  const uint s = slot[e];
  if (s < s0 || s >= s1) return;  // NONE and SMALL are above s1
  const uint r = e % n;
  const long v = (((long)w[e] * q[r]) << CNT_BITS) + w[e];
  for (uint k = 0; k < MTRY; ++k) {
    const ushort4 b = var[s * MTRY + k];  // variable, first and last code, c
    const uint bin = bin_of(codes[(size_t)r * P + b.x] - b.y, (uint)b.z - b.y + 1, nb, b.w);
    atom_add(&h[((size_t)(s - s0) * MTRY + k) * nb + bin], v);
  }
}

typedef struct { float gain; uint k; uint a, b; long sl; uint nl; uint pad; } Best;

kernel void find(global const long* h, global const long* sum, global const uint* cnt,
                 global Best* best, uint s0, uint nb) {
  const uint i = get_global_id(0), s = i + s0;
  const long S0 = sum[s];
  const uint N = cnt[s];
  const long mu = S0 / (long)N;
  Best o; o.gain = 0; o.k = MTRY; o.a = o.b = 0; o.sl = 0; o.nl = 0; o.pad = 0;
  for (uint k = 0; k < MTRY; ++k) {
    global const long* hh = h + ((size_t)i * MTRY + k) * nb;
    long sl = 0; uint nl = 0; bool open = false;
    for (uint b = 0; b < nb; ++b) {
      const long v = hh[b];
      const uint c = (uint)(v & CNT_MASK);
      if (!c) continue;
      if (open) { o.b = b; open = false; }
      sl += v >> CNT_BITS; nl += c;
      if (nl == N) break;
      const float d = (float)(sl - mu * nl);
      const float g = d * d / ((float)nl * (float)(N - nl));
      if (g > o.gain) { o.gain = g; o.k = k; o.a = b; o.sl = sl; o.nl = nl; open = true; }
    }
  }
  best[s] = o;
}

typedef struct { uint feat, code, left, right; } Route;  // feat == NONE: leaf
// Sends each row to its child, and records the largest code going left and the smallest going
// right: the split value is the midpoint of these, as in the exact search.
kernel void route(global const uint* list, global uint* slot, global const ushort* codes, global const Route* rt,
                  volatile global uint* occ, uint n) {
  const uint e = list[get_global_id(0)];
  const uint s = slot[e];
  if (s >= SMALL) return;
  const Route x = rt[s];
  if (x.feat == NONE) { slot[e] = NONE; return; }
  const uint c = codes[(size_t)(e % n) * P + x.feat];
  if (c <= x.code) { slot[e] = x.left; if (occ[2 * s] < c) atomic_max(&occ[2 * s], c); }
  else { slot[e] = x.right; if (occ[2 * s + 1] > c) atomic_min(&occ[2 * s + 1], c); }
}
kernel void scatter(global const uint* slot, global const uint* w, global const uint* off,
                    volatile global uint* cnt, global uint* orow, global uint* ow, uint n) {
  const uint e = get_global_id(0);
  const uint s = slot[e];
  if (s == NONE || s < SMALL) return;
  const uint j = s & ~SMALL;
  const uint d = off[j] + atomic_inc(&cnt[j]);
  orow[d] = e % n;
  ow[d] = w[e];
}

#define E (S / L)
#define BAR barrier(CLK_LOCAL_MEM_FENCE)
#define EACH for (uint i = lid; i < m; i += L)

// inclusive scans over positions 0..S-1 of (a, b), each item owning a block of E positions
#define SCAN2(A, B)                                                                      \
  {                                                                                      \
    long sa = 0; uint sb = 0;                                                            \
    for (uint i = lid * E; i < (lid + 1) * E; ++i) { sa += A[i]; sb += B[i]; A[i] = sa; B[i] = sb; } \
    ta[lid] = sa; tb[lid] = sb; BAR;                                                     \
    for (uint d = 1; d < L; d <<= 1) {                                                   \
      const long ya = lid >= d ? ta[lid - d] : 0; const uint yb = lid >= d ? tb[lid - d] : 0; BAR; \
      ta[lid] += ya; tb[lid] += yb; BAR;                                                 \
    }                                                                                    \
    const long ca = lid ? ta[lid - 1] : 0; const uint cb = lid ? tb[lid - 1] : 0;        \
    for (uint i = lid * E; i < (lid + 1) * E; ++i) { A[i] += ca; B[i] += cb; } BAR;      \
  }

// Grows the whole subtree of one small node, splitting exactly on the codes.
// out: 2 words per node, first = feature | left << 16 (left == 0: leaf), second = code a |
// code b << 16, or the leaf mean as a float.
kernel __attribute__((reqd_work_group_size(L, 1, 1)))
void small(global const uint* off, global const uint* cnt, global const uint* keys,
           global const uint* orow, global const uint* ow, global const ushort* codes,
           global const int* q, global uint2* out, global uint* nout, uint min_node) {
  const uint lid = get_local_id(0), g = get_group_id(0);
  uint m = cnt[g]; const uint o = off[g];
  local uint key[S], row[S], row2[S], best[S], cand[S], skey[S], skey2[S], gb[S];
  local int qw[S], qw2[S], lo[S], hi[S];
  local ushort w[S], w2[S], feat[S], bf[S], ba[S], bb[S], node[S], node2[S], slen[S], nlu[S];
  local uint sN[S], sN2[S], nlw[S], B[S], tb[L];
  local long sS[S], sS2[S], sl[S], A[S], ta[L];
  local uchar st[S], st2[S], act[S], keep[S];
  local uint flag;
  uint nn = 1;
  uint sz = 1; while (sz < m) sz <<= 1;

  EACH { row[i] = orow[o + i]; w[i] = ow[o + i]; qw[i] = q[row[i]] * (int)w[i]; st[i] = 0; }
  for (uint i = lid * E; i < (lid + 1) * E; ++i) { A[i] = 0; B[i] = 0; }
  BAR;
  EACH { A[i] = qw[i]; B[i] = w[i]; }
  BAR;
  SCAN2(A, B)
  if (lid == 0) { sS[0] = A[S - 1]; sN[0] = B[S - 1]; slen[0] = m; node[0] = 0; skey[0] = keys[g]; }
  BAR;

  for (;;) {
    // which segments to search: above min_node and not pure
    EACH if (st[i] == i) { lo[i] = INT_MAX; hi[i] = INT_MIN; best[i] = 0; }
    BAR;
    EACH { const uint s = st[i]; const int y = q[row[i]]; atomic_min(&lo[s], y); atomic_max(&hi[s], y); }
    BAR;
    if (lid == 0) flag = 0;
    BAR;
    EACH if (st[i] == i) {
      act[i] = slen[i] > 1 && sN[i] > min_node && lo[i] < hi[i];
      if (act[i]) atomic_or(&flag, 1u);
    }
    BAR;
    const bool any = flag; BAR;
    if (any) for (uint k = 0; k < MTRY; ++k) {
      EACH if (st[i] == i) { feat[i] = pick(skey[i], k); cand[i] = S; }
      BAR;
      EACH {
        const uint s = st[i];
        const uint c = act[s] ? codes[(size_t)row[i] * P + feat[s]] : 0;
        key[i] = (s << 24) | (c << 8) | i;
      }
      for (uint i = lid; i < sz; i += L) if (i >= m) key[i] = 0xFFFFFFFFu;
      BAR;
      for (uint a = 2; a <= sz; a <<= 1)
        for (uint b = a >> 1; b; b >>= 1) {
          const bool first = b == a >> 1;
          for (uint t = lid; t < sz / 2; t += L) {
            const uint x = ((t & ~(b - 1)) << 1) | (t & (b - 1));
            const uint y = first ? x ^ (a - 1) : x + b;
            const uint kx = key[x], ky = key[y];
            if (kx > ky) { key[x] = ky; key[y] = kx; }
          }
          BAR;
        }
      for (uint i = lid * E; i < (lid + 1) * E; ++i) {
        if (i < m) { const uint j = key[i] & 255; A[i] = qw[j]; B[i] = w[j]; } else { A[i] = 0; B[i] = 0; }
      }
      BAR;
      SCAN2(A, B)
      EACH {
        gb[i] = 0;
        const uint s = key[i] >> 24;
        if (act[s] && i + 1 < m && (key[i + 1] >> 24) == s && ((key[i] ^ key[i + 1]) >> 8)) {
          const uint N = sN[s], nl = B[i] - (s ? B[s - 1] : 0);
          const long l = A[i] - (s ? A[s - 1] : 0);
          // left sum centred by the node mean
          const float d = (float)l - (float)sS[s] * ((float)nl / (float)N);
          gb[i] = as_uint(d * d / ((float)nl * (float)(N - nl))) + 1;
        }
      }
      BAR;
      EACH if (st[i] == i) hi[i] = as_int(best[i]);  // best before this variable
      BAR;
      EACH if (gb[i]) atomic_max(&best[key[i] >> 24], gb[i]);
      BAR;
      EACH if (gb[i]) { const uint s = key[i] >> 24; if (gb[i] == best[s] && gb[i] > as_uint(hi[s])) atomic_min(&cand[s], i); }
      BAR;
      EACH if (gb[i]) {
        const uint s = key[i] >> 24;
        if (cand[s] == i) {
          bf[s] = feat[s]; ba[s] = (key[i] >> 8) & 0xFFFF; bb[s] = (key[i + 1] >> 8) & 0xFFFF;
          nlu[s] = i - s + 1; nlw[s] = B[i] - (s ? B[s - 1] : 0); sl[s] = A[i] - (s ? A[s - 1] : 0);
        }
      }
      BAR;
    }
    // A: splitting segments and the rows of their children that go on (at the starts),
    // B: rows going left. Finished children become leaves here, and their rows are dropped.
    for (uint i = lid * E; i < (lid + 1) * E; ++i) { A[i] = 0; B[i] = 0; }
    BAR;
    if (any) {
      EACH if (st[i] == i && best[i]) {
        const uint kl = nlu[i] > 1 && nlw[i] > min_node;
        const uint kr = slen[i] - nlu[i] > 1 && sN[i] - nlw[i] > min_node;
        keep[i] = kl | (kr << 1);
        A[i] = 1 + ((long)((kl ? nlu[i] : 0) + (kr ? slen[i] - nlu[i] : 0)) << 16);
      }
      EACH { const uint s = st[i]; if (best[s]) B[i] = codes[(size_t)row[i] * P + bf[s]] <= ba[s]; }
    }
    BAR;
    SCAN2(A, B)
    const uint nsplit = (uint)(A[S - 1] & 0xFFFF), m2 = (uint)(A[S - 1] >> 16);
    EACH if (st[i] == i && !(any && best[i]))
      out[2 * o + node[i]] = (uint2)(0, as_uint((float)sS[i] / (float)sN[i]));
    if (!nsplit) break;
    EACH {
      const uint s = st[i];
      if (!best[s]) continue;
      const uint kl = keep[s] & 1, kr = keep[s] >> 1;
      const uint K = s ? (uint)(A[s - 1] >> 16) : 0, R = K + (kl ? nlu[s] : 0);
      const uint li = B[i] - (s ? B[s - 1] : 0);
      const bool left = B[i] != (i ? B[i - 1] : 0);
      if (s == i) {
        const uint lc = nn + 2 * ((uint)(A[i] & 0xFFFF) - 1);
        out[2 * o + node[i]] = (uint2)(bf[i] | (lc << 16), ba[i] | ((uint)bb[i] << 16));
        if (kl) { node2[K] = lc; sS2[K] = sl[i]; sN2[K] = nlw[i]; skey2[K] = mix32(skey[i] ^ 0x5bd1e995U); }
        else out[2 * o + lc] = (uint2)(0, as_uint((float)sl[i] / (float)nlw[i]));
        if (kr) { node2[R] = lc + 1; sS2[R] = sS[i] - sl[i]; sN2[R] = sN[i] - nlw[i]; skey2[R] = mix32(skey[i] ^ 0x1b873593U); }
        else out[2 * o + lc + 1] = (uint2)(0, as_uint((float)(sS[i] - sl[i]) / (float)(sN[i] - nlw[i])));
      }
      if (left ? !kl : !kr) continue;
      const uint ns = left ? K : R, d = left ? K + li - 1 : R + (i - s) - li;
      row2[d] = row[i]; qw2[d] = qw[i]; w2[d] = w[i]; st2[d] = ns;
    }
    BAR;
    nn += 2 * nsplit;
    m = m2;
    if (!m) break;
    while (sz / 2 >= m) sz >>= 1;
    EACH {
      row[i] = row2[i]; qw[i] = qw2[i]; w[i] = w2[i]; st[i] = st2[i];
      if (st2[i] == i) { sS[i] = sS2[i]; sN[i] = sN2[i]; skey[i] = skey2[i]; node[i] = node2[i]; cand[i] = 0; }
    }
    BAR;
    EACH atomic_inc(&cand[st[i]]);
    BAR;
    EACH if (st[i] == i) slen[i] = cand[i];
    BAR;
  }
  if (lid == 0) nout[g] = nn;
}
