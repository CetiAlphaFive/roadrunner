// Compile-time: P (features), MTRY, BINS, S (max draws of a small node), L (work-group), LOGL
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
// k-th element of a keyed pseudo-random permutation of 0..P-1 (cycle-walking Feistel)
inline uint permute(uint key, uint k) {
  uint x = k;
  do {
    for (uint r = 0; r < 4; ++r) {
      const uint l = x >> HB, h = x & ((1u << HB) - 1);
      x = (h << HB) | (l ^ (mix32(h ^ key ^ (r * 0x9E3779B9U)) & ((1u << HB) - 1)));
    }
  } while (x >= P);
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

// histograms of the slots s0 <= s < s1
kernel void hist(global const uint* slot, global const uint* w, global const ushort* codes,
                 global const int* q, global const ushort* feat, global const ushort2* rng,
                 volatile global long* h, uint n, uint s0, uint s1) {
  const uint e = get_global_id(0);
  const uint s = slot[e];
  if (s < s0 || s >= s1) return;  // NONE and SMALL are above s1
  const uint r = e % n;
  const long v = (((long)w[e] * q[r]) << CNT_BITS) + w[e];
  for (uint k = 0; k < MTRY; ++k) {
    const uint c = codes[(size_t)r * P + feat[s * MTRY + k]];
    const ushort2 b = rng[s * MTRY + k];
    const uint width = (uint)b.y - b.x + 1;
    const uint bin = width <= BINS ? c - b.x : ((c - b.x) * BINS) / width;
    atom_add(&h[((size_t)(s - s0) * MTRY + k) * BINS + bin], v);
  }
}

typedef struct { float gain; uint k; uint a, b; long sl; uint nl; uint pad; } Best;

kernel void find(global const long* h, global const long* sum, global const uint* cnt,
                 global Best* best, uint s0) {
  const uint i = get_global_id(0), s = i + s0;
  const long S0 = sum[s];
  const uint N = cnt[s];
  const long mu = S0 / (long)N;
  Best o; o.gain = 0; o.k = MTRY; o.a = o.b = 0; o.sl = 0; o.nl = 0; o.pad = 0;
  for (uint k = 0; k < MTRY; ++k) {
    global const long* hh = h + ((size_t)i * MTRY + k) * BINS;
    long sl = 0; uint nl = 0; bool open = false;
    for (uint b = 0; b < BINS; ++b) {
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
kernel void route(global uint* slot, global const ushort* codes, global const Route* rt, uint n) {
  const uint e = get_global_id(0);
  const uint s = slot[e];
  if (s >= SMALL) return;
  const Route x = rt[s];
  slot[e] = x.feat == NONE ? NONE
          : (codes[(size_t)(e % n) * P + x.feat] <= x.code ? x.left : x.right);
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
  const uint m = cnt[g], o = off[g];
  local uint key[S], row[S], row2[S], best[S], cand[S], skey[S], skey2[S], gb[S];
  local int qw[S], qw2[S], lo[S], hi[S];
  local ushort w[S], w2[S], feat[S], bf[S], ba[S], bb[S], node[S], node2[S], slen[S], nlu[S];
  local uint sN[S], sN2[S], nlw[S], B[S], tb[L];
  local long sS[S], sS2[S], sl[S], A[S], ta[L];
  local uchar st[S], st2[S], act[S];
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
      act[i] = node[i] != 0xFFFF && slen[i] > 1 && sN[i] > min_node && lo[i] < hi[i];
      if (act[i]) atomic_or(&flag, 1u);
    }
    BAR;
    const bool any = flag; BAR;
    if (any) for (uint k = 0; k < MTRY; ++k) {
      EACH if (st[i] == i) { feat[i] = permute(skey[i], k); cand[i] = S; }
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
          atomic_max(&cand[s + 0], S);  // keeps cand live for the compiler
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
    // A: splitting segments (at their starts), B: rows going left
    for (uint i = lid * E; i < (lid + 1) * E; ++i) { A[i] = 0; B[i] = 0; }
    BAR;
    EACH {
      const uint s = st[i];
      if (any && best[s]) {
        if (s == i) A[i] = 1;
        B[i] = codes[(size_t)row[i] * P + bf[s]] <= ba[s];
      }
    }
    BAR;
    SCAN2(A, B)
    const uint nsplit = (uint)A[S - 1];
    EACH if (st[i] == i && node[i] != 0xFFFF) {
      if (any && best[i]) {
        const uint left = nn + 2 * ((uint)A[i] - 1);
        out[2 * o + node[i]] = (uint2)(bf[i] | (left << 16), ba[i] | ((uint)bb[i] << 16));
      } else {
        out[2 * o + node[i]] = (uint2)(0, as_uint((float)sS[i] / (float)sN[i]));
      }
    }
    BAR;
    if (!nsplit) break;
    EACH {
      const uint s = st[i];
      uint d = i, ns = s;
      if (best[s]) {
        const uint lb = s ? B[s - 1] : 0, li = B[i] - lb;
        const bool left = B[i] != (i ? B[i - 1] : 0);
        d = left ? s + li - 1 : s + nlu[s] + (i - s) - li;
        ns = left ? s : s + nlu[s];
      }
      row2[d] = row[i]; qw2[d] = qw[i]; w2[d] = w[i]; st2[d] = ns;
    }
    EACH if (st[i] == i) {
      if (best[i]) {
        const uint left = nn + 2 * ((uint)A[i] - 1), r = i + nlu[i];
        // r is not a segment start yet, so nobody else writes or reads its *2 entries
        node2[i] = left; node2[r] = left + 1;
        sS2[i] = sl[i]; sS2[r] = sS[i] - sl[i];
        sN2[i] = nlw[i]; sN2[r] = sN[i] - nlw[i];
        skey2[i] = mix32(skey[i] ^ 0x5bd1e995U); skey2[r] = mix32(skey[i] ^ 0x1b873593U);
      } else {
        node2[i] = 0xFFFF; sS2[i] = sS[i]; sN2[i] = sN[i]; skey2[i] = 0;
      }
    }
    BAR;
    EACH {
      row[i] = row2[i]; qw[i] = qw2[i]; w[i] = w2[i];
      const uint s = st2[i];
      if (s == i) { sS[i] = sS2[i]; sN[i] = sN2[i]; skey[i] = skey2[i]; node[i] = node2[i]; cand[i] = 0; }
    }
    BAR;
    EACH atomic_inc(&cand[st2[i]]);
    BAR;
    EACH { st[i] = st2[i]; if (st2[i] == i) slen[i] = cand[i]; }
    BAR;
    nn += 2 * nsplit;
  }
  if (lid == 0) nout[g] = nn;
}
