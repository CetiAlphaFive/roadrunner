// Prototype: random forest (regression, binary classification as 0/1) in OpenCL.
#include "fpcontract.h"
#define CL_TARGET_OPENCL_VERSION 120
#include <CL/cl.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>
#include <omp.h>
#include "codes.h"
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
namespace {
struct Err : std::runtime_error { using std::runtime_error::runtime_error; };
void ck(cl_int e, const char* w) { if (e) throw Err(std::string("OpenCL error ") + std::to_string(e) + " at " + w); }
double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }
struct Node { uint32_t left, var; double value; };
struct Best { cl_float gain; cl_uint k, a, b; cl_long sl; cl_uint nl, pad; };
struct Route { cl_uint feat, code, left, right; };
uint64_t mix64(uint64_t z) { z += 0x9E3779B97F4A7C15ULL; z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }
uint32_t mix32(uint32_t x) { x ^= x >> 16; x *= 0x7feb352dU; x ^= x >> 15; x *= 0x846ca68bU; x ^= x >> 16; return x; }
uint32_t fy(uint32_t key, uint32_t i, uint32_t P) { return i + (uint32_t)(((uint64_t)mix32(key + i * 0x9E3779B9U) * (P - i)) >> 32); }
uint32_t pick(uint32_t key, uint32_t k, uint32_t P) {
  uint32_t x = fy(key, k, P);
  for (uint32_t i = k; i-- > 0;) if (fy(key, i, P) == x) x = i;
  return x;
}
// the bins of a node's code range: as in forest.cl
uint32_t half_bin(uint32_t d, uint32_t c, uint32_t lm) {
  if (d < (2u << lm)) return d;
  const uint32_t sh = std::min<uint32_t>(31 - __builtin_clz(d) - lm, c);
  return (sh << lm) + (d >> sh);
}
uint32_t bin_of(uint32_t d, uint32_t width, uint32_t nb, uint32_t c) {
  if (width <= nb) return d;
  const uint32_t lm = nb >= 512 ? 4 : 3;
  return d < width / 2 ? half_bin(d, c, lm) : nb - 1 - half_bin(width - 1 - d, c, lm);
}
// the smallest c for which both halves fit in nb bins
uint32_t bin_shift(uint32_t width, uint32_t nb) {
  if (width <= nb) return 0;
  uint32_t c = 0; const uint32_t lm = nb >= 512 ? 4 : 3;
  while (half_bin(width - 1 - width / 2, c, lm) >= nb / 2) ++c;
  return c;
}
struct Dev {
  cl_context c = nullptr; cl_command_queue q = nullptr; cl_device_id d = nullptr; std::string name;
  std::map<std::string, cl_program> progs;
};
Dev& dev() {
  static Dev D;
  if (D.c) return D;
  cl_uint np = 0; clGetPlatformIDs(0, nullptr, &np);
  if (!np) throw Err("no OpenCL platform");
  std::vector<cl_platform_id> ps(np); clGetPlatformIDs(np, ps.data(), nullptr);
  for (cl_device_type ty : {(cl_device_type)CL_DEVICE_TYPE_GPU, (cl_device_type)CL_DEVICE_TYPE_ALL}) {
    for (auto p : ps) if (!D.d) { cl_uint k = 0; if (clGetDeviceIDs(p, ty, 1, &D.d, &k) || !k) D.d = nullptr; }
    if (D.d) break;
  }
  if (!D.d) throw Err("no OpenCL device");
  char nm[256]; clGetDeviceInfo(D.d, CL_DEVICE_NAME, 256, nm, nullptr); D.name = nm;
  cl_int e; D.c = clCreateContext(nullptr, 1, &D.d, nullptr, nullptr, &e); ck(e, "context");
  D.q = clCreateCommandQueue(D.c, D.d, 0, &e); ck(e, "queue");
  return D;
}
struct Buf {
  cl_mem m = nullptr; size_t cap = 0;
  void need(size_t b) { b = std::max<size_t>(b, 64); if (b <= cap) return; if (m) clReleaseMemObject(m); cl_int e; m = clCreateBuffer(dev().c, CL_MEM_READ_WRITE, b, nullptr, &e); ck(e, "buffer"); cap = b; }
  void put(const void* p, size_t b) { if (b) ck(clEnqueueWriteBuffer(dev().q, m, CL_TRUE, 0, b, p, 0, nullptr, nullptr), "write"); }
  void get(void* p, size_t b) { if (b) ck(clEnqueueReadBuffer(dev().q, m, CL_TRUE, 0, b, p, 0, nullptr, nullptr), "read"); }
  ~Buf() { if (m) clReleaseMemObject(m); }
};
struct Kern {
  cl_kernel k; std::string nm;
  Kern(cl_program p, const char* n) : nm(n) { cl_int e; k = clCreateKernel(p, n, &e); ck(e, n); }
  ~Kern() { clReleaseKernel(k); }
  void a1(cl_uint i, const Buf& b) { ck(clSetKernelArg(k, i, sizeof(cl_mem), &b.m), nm.c_str()); }
  template <class T> void a1(cl_uint i, const T& v) { ck(clSetKernelArg(k, i, sizeof(T), &v), nm.c_str()); }
  template <class... A> Kern& operator()(const A&... a) { cl_uint i = 0; (a1(i++, a), ...); return *this; }
  void run(size_t g, size_t l = 0) {
    if (!g) return;
  
    ck(clEnqueueNDRangeKernel(dev().q, k, 1, nullptr, &g, l ? &l : nullptr, 0, nullptr, nullptr), nm.c_str());
  }
};
cl_program program(const std::string& file, const std::string& opt) {
  Dev& D = dev();
  std::ifstream f(file); std::stringstream ss; ss << f.rdbuf(); const std::string src = ss.str();
  auto it = D.progs.find(opt + src); if (it != D.progs.end()) return it->second;
  const char* s = src.c_str(); cl_int e; cl_program p = clCreateProgramWithSource(D.c, 1, &s, nullptr, &e); ck(e, "source");
  if (clBuildProgram(p, 1, &D.d, opt.c_str(), nullptr, nullptr)) {
    size_t n = 0; clGetProgramBuildInfo(p, D.d, CL_PROGRAM_BUILD_LOG, 0, nullptr, &n); std::string l(n, 0);
    clGetProgramBuildInfo(p, D.d, CL_PROGRAM_BUILD_LOG, n, &l[0], nullptr); throw Err("build: " + l);
  }
  D.progs[opt + src] = p; return p;
}
struct Forest { std::vector<std::vector<Node>> t; };
struct Act { uint32_t tree, node, key, cnt; int64_t sum; std::vector<uint16_t> b; };  // b: lo, hi per feature
struct Sm { uint32_t tree, node, key, off; };

Forest* grow(const double* x, const double* y, size_t n, size_t p, uint32_t T, uint32_t mtry, uint32_t min_node,
             uint64_t seed, uint32_t MINB, uint32_t S, uint32_t L, uint64_t max_entries, uint64_t max_hist, bool prof, uint32_t dpb,
             const std::string& file) {
  if (MINB < 256 || MINB > 8192 || (MINB & (MINB - 1))) throw Err("bins must be a power of two, 256 to 8192");
  std::map<std::string, double> tm; double t0 = now();
  auto tick = [&](const char* w) { if (prof) clFinish(dev().q); double t = now(); tm[w] += t - t0; t0 = t; };
  frf::CodeMatrix cm;
  frf::build_codes(x, n, p, 65535, omp_get_max_threads(), [] { return false; }, cm);
  std::vector<uint16_t> rm(n * p);
#pragma omp parallel for
  for (size_t i0 = 0; i0 < n; i0 += 4096)
    for (size_t j = 0; j < p; ++j) for (size_t i = i0; i < std::min(n, i0 + 4096); ++i) rm[i * p + j] = (uint16_t)cm.code(j, i);
  // fixed point: q * draws must stay below 2^(63 - 22) over the sample and fit an int
  double ym = 0, ya = 0; for (size_t i = 0; i < n; ++i) ym += y[i]; ym /= n; for (size_t i = 0; i < n; ++i) ya = std::max(ya, std::fabs(y[i] - ym));
  const int qb = std::min(26, 40 - (int)std::ceil(std::log2((double)n + 1)));
  const double sc = ya > 0 ? std::ldexp(1.0, qb) / ya : 1;
  std::vector<int32_t> q(n); for (size_t i = 0; i < n; ++i) q[i] = (int32_t)std::lrint((y[i] - ym) * sc);
  tick("codes");
  std::ostringstream op; op << "-DP=" << p << " -DMTRY=" << mtry << " -DS=" << S << " -DL=" << L;
  cl_program pr = program(file, op.str());
  tick("compile");
  Kern kc32(pr, "clear_u32"), kc64(pr, "clear_u64"), kdraw(pr, "draw"), kinit(pr, "init_slot"), khist(pr, "hist"), kfind(pr, "find"), kall(pr, "compact_all"), kcomp(pr, "compact"),
      kroute(pr, "route"), kscat(pr, "scatter"), ksmall(pr, "small");
  Buf bc, bq, bw, bs, bva, bh, bsum, bcnt, bbest, brt, bocc, blist, blist2, blen, boff, bsc, bor, bow, bkey, bout, bno;
  bc.need(n * p * 2); bc.put(rm.data(), n * p * 2); bq.need(n * 4); bq.put(q.data(), n * 4);
  tick("upload");
  const uint32_t TB = (uint32_t)std::max<uint64_t>(1, std::min<uint64_t>(T, max_entries / n));
  Forest* F = new Forest; F->t.resize(T);
  std::vector<cl_uint2> out; std::vector<uint32_t> nout;
  for (uint32_t t00 = 0; t00 < T; t00 += TB) {
    const uint32_t nt = std::min(TB, T - t00);
    const size_t M = (size_t)nt * n; const cl_uint cn = n;
    bw.need(M * 4); bs.need(M * 4); bor.need(M * 4); bow.need(M * 4);
    kc32(bw, (cl_uint)0).run(M); kdraw(bw, cn, (cl_ulong)seed, (cl_uint)t00).run(M); kinit(bw, bs, cn).run(M);
    tick("bootstrap");
    std::vector<Act> act(nt), nxt; std::vector<Sm> sm; uint32_t smoff = 0;
    // root sums need the weights: read them from the first histogram instead (cnt = n, sum below)
    for (uint32_t t = 0; t < nt; ++t) {
      F->t[t00 + t].assign(1, Node{0, 0, 0}); Act& a = act[t]; a.tree = t; a.node = 0; a.cnt = n; a.sum = 0;
      a.key = (uint32_t)mix64(seed ^ mix64(t + t00 + 1) ^ 0xA0761D6478BD642FULL); a.b.resize(2 * p);
      for (size_t j = 0; j < p; ++j) { a.b[2 * j] = 0; a.b[2 * j + 1] = (uint16_t)(cm.n_codes[j] - 1); }
    }
    bool root = true; uint32_t level = 0;
    std::vector<uint16_t> va; std::vector<int64_t> su; std::vector<uint32_t> cn_; std::vector<Best> be; std::vector<Route> rt; std::vector<uint32_t> occ;
    if (n <= S) { for (auto& a : act) { sm.push_back({a.tree, 0, a.key, smoff}); smoff += n; }
      std::vector<uint32_t> sl(M), w(M); bw.get(w.data(), M * 4); for (size_t e = 0; e < M; ++e) sl[e] = w[e] ? (0x80000000u | (uint32_t)(e / n)) : 0xFFFFFFFFu; bs.put(sl.data(), M * 4); act.clear(); }
    cl_uint len = 0;  // entries in the list
    if (!act.empty()) {
      blist.need(M * 4); blist2.need(M * 4); blen.need(4); blen.put(&len, 4);
      kall(bs, blist, blen).run(M); blen.get(&len, 4);
    }
    while (!act.empty()) {
      const size_t A = act.size();
      // one bin per dpb draws of a node of average size, within MINB..8192
      uint32_t BINS = MINB; while (BINS < 8192 && BINS * dpb < (n >> std::min(level, 31u))) BINS *= 2;
      ++level;
      va.resize(A * mtry * 4); su.resize(A); cn_.resize(A); be.resize(A); rt.resize(A);
#pragma omp parallel for schedule(static) if (A > 2000)
      for (size_t s = 0; s < A; ++s) {
        su[s] = act[s].sum; cn_[s] = act[s].cnt;
        for (uint32_t k = 0; k < mtry; ++k) {
          const uint32_t f = pick(act[s].key, k, p); uint16_t* v = &va[(s * mtry + k) * 4];
          v[0] = f; v[1] = act[s].b[2 * f]; v[2] = act[s].b[2 * f + 1]; v[3] = bin_shift((uint32_t)v[2] - v[1] + 1, BINS);
        }
      }
      bva.need(va.size() * 2); bva.put(va.data(), va.size() * 2);
      bsum.need(A * 8); bcnt.need(A * 4); bcnt.put(cn_.data(), A * 4); bbest.need(A * sizeof(Best)); brt.need(A * sizeof(Route));
      const size_t per = (size_t)mtry * BINS, chunk = std::max<size_t>(1, std::min<size_t>(A, max_hist / (per * 8)));
      bh.need(std::min(A, chunk) * per * 8);
      tick("host");
      for (size_t s0 = 0; s0 < A; s0 += chunk) {
        const size_t s1 = std::min(A, s0 + chunk);
        kc64(bh).run((s1 - s0) * per);
        khist(blist, bs, bw, bc, bq, bva, bh, cn, (cl_uint)s0, (cl_uint)s1, (cl_uint)BINS).run(len);
        tick("hist");
        if (root) {  // node sums of the roots, from their first variable's bins
          std::vector<int64_t> h((s1 - s0) * per); bh.get(h.data(), h.size() * 8);
          for (size_t s = s0; s < s1; ++s) { int64_t z = 0; for (uint32_t b = 0; b < BINS; ++b) z += h[(s - s0) * per + b] >> 22; act[s].sum = su[s] = z; }
        }
        bsum.put(su.data(), A * 8);
        kfind(bh, bsum, bcnt, bbest, (cl_uint)s0, (cl_uint)BINS).run(s1 - s0);
        tick("find");
      }
      root = false;
      bbest.get(be.data(), A * sizeof(Best));
      nxt.clear();
      for (size_t s = 0; s < A; ++s) {
        Act& a = act[s]; const Best& b = be[s]; auto& tr = F->t[t00 + a.tree];
        if (b.k >= mtry) { tr[a.node].value = ym + (double)a.sum / a.cnt / sc; rt[s] = Route{0xFFFFFFFFu, 0, 0, 0}; continue; }
        const uint16_t* vv = &va[(s * mtry + b.k) * 4];
        const uint32_t f = vv[0], lo = vv[1], wd = (uint32_t)vv[2] - vv[1] + 1;
        uint32_t ca = 0, ce = wd - 1;  // the last code of bin a, by bisection
        while (ca < ce) { const uint32_t z = (ca + ce + 1) / 2; if (bin_of(z, wd, BINS, vv[3]) <= b.a) ca = z; else ce = z - 1; }
        ca += lo;
        const uint32_t left = tr.size(); tr[a.node] = Node{left, f, 0};  // value: below, once the rows are sent
 tr.push_back(Node{0, 0, 0}); tr.push_back(Node{0, 0, 0});
        uint32_t ch[2];
        for (int z = 0; z < 2; ++z) {
          const uint32_t c = z ? a.cnt - b.nl : b.nl; const int64_t ss = z ? a.sum - b.sl : b.sl; const uint32_t key = mix32(a.key ^ (z ? 0x1b873593U : 0x5bd1e995U));
          if (c <= min_node) { tr[left + z].value = ym + (double)ss / c / sc; ch[z] = 0xFFFFFFFFu; }
          else if (c <= S) { ch[z] = 0x80000000u | (uint32_t)sm.size(); sm.push_back({a.tree, left + z, key, smoff}); smoff += c; }
          else { ch[z] = nxt.size(); nxt.push_back(Act{a.tree, left + z, key, c, ss, a.b}); nxt.back().b[2 * f + (z ? 0 : 1)] = z ? ca + 1 : ca; }
        }
        rt[s] = Route{f, ca, ch[0], ch[1]};
      }
      tick("host");
      brt.put(rt.data(), A * sizeof(Route));
      occ.resize(2 * A); for (size_t s = 0; s < A; ++s) { occ[2 * s] = 0; occ[2 * s + 1] = 0xFFFFFFFFu; }
      bocc.need(A * 8); bocc.put(occ.data(), A * 8);
      kroute(blist, bs, bc, brt, bocc, cn).run(len);
      bocc.get(occ.data(), A * 8);
      for (size_t s = 0; s < A; ++s) if (rt[s].feat != 0xFFFFFFFFu) {
        const uint32_t f = rt[s].feat, x0 = occ[2 * s], x1 = occ[2 * s + 1];
        const double u = cm.hi[f][x0], v = cm.lo[f][x1]; double mid = u + (v - u) / 2; if (mid >= v) mid = u;
        F->t[t00 + act[s].tree][act[s].node].value = mid;
        if (rt[s].left < 0x80000000u) nxt[rt[s].left].b[2 * f + 1] = x0;
        if (rt[s].right < 0x80000000u) nxt[rt[s].right].b[2 * f] = x1;
      }
      tick("route");
      act.swap(nxt);
      // drop the rows that have left the large nodes: a few long chains of splits must not
      // cost a pass over every row per level
      uint64_t left = 0; for (const Act& a : act) left += a.cnt;
      if (!act.empty() && left < len) {  // draws, so at least 1.5 times the rows left
        const cl_uint old = len; len = 0; blen.put(&len, 4);
        kcomp(bs, blist, blist2, blen).run(old); blen.get(&len, 4); std::swap(blist.m, blist2.m); std::swap(blist.cap, blist2.cap);
      }
      tm["levels"] += 1; tick("compact");
    }
    const size_t G = sm.size();
    std::vector<uint32_t> off(G), key(G); for (size_t g = 0; g < G; ++g) { off[g] = sm[g].off; key[g] = sm[g].key; }
    boff.need(G * 4); boff.put(off.data(), G * 4); bkey.need(G * 4); bkey.put(key.data(), G * 4); bsc.need(G * 4); bno.need(G * 4); bout.need((size_t)smoff * 16);
    kc32(bsc, (cl_uint)0).run(G);
    kscat(bs, bw, boff, bsc, bor, bow, cn).run(M);
    tick("scatter");
    ksmall(boff, bsc, bkey, bor, bow, bc, bq, bout, bno, (cl_uint)min_node).run(G * L, L);
    tick("small");
    if (out.size() < (size_t)smoff * 2) out.resize((size_t)smoff * 2);
    nout.resize(G);
    bno.get(nout.data(), G * 4); bout.get(out.data(), (size_t)smoff * 16);
    tick("download");
    std::vector<std::vector<uint32_t>> by(nt); for (size_t g = 0; g < G; ++g) by[sm[g].tree].push_back(g);
#pragma omp parallel for schedule(dynamic)
    for (uint32_t t = 0; t < nt; ++t) {
      auto& tr = F->t[t00 + t]; size_t tot = tr.size(); for (uint32_t g : by[t]) tot += nout[g] - 1; tr.reserve(tot);
      for (uint32_t g : by[t]) {
        const uint32_t base = tr.size() - 1;  // subtree node v >= 1 goes to base + v
        const cl_uint2* o = &out[(size_t)sm[g].off * 2];
        tr.resize(tr.size() + nout[g] - 1);
        for (uint32_t v = 0; v < nout[g]; ++v) {
          Node& d = tr[v ? base + v : sm[g].node]; const uint32_t l = o[v].s[0] >> 16;
          if (l) { const uint32_t f = o[v].s[0] & 0xFFFF, a = o[v].s[1] & 0xFFFF, b = o[v].s[1] >> 16; const double u = cm.hi[f][a], z = cm.lo[f][b]; double mid = u + (z - u) / 2; if (mid >= z) mid = u; d = Node{base + l, f, mid}; }
          else { float fl; std::memcpy(&fl, &o[v].s[1], 4); d = Node{0, 0, ym + fl / sc}; }
        }
      }
    }
    tick("assemble");
  }
  if (prof) { Rprintf("  [%s]", dev().name.c_str()); for (auto& k : tm) Rprintf(" %s %.3f", k.first.c_str(), k.second); Rprintf("\n"); }
  return F;
}
void fin(SEXP e) { delete (Forest*)R_ExternalPtrAddr(e); R_ClearExternalPtr(e); }
}  // namespace
extern "C" SEXP C_grow(SEXP x, SEXP y, SEXP par, SEXP file) {
  static char msg[4000]; Forest* f = nullptr; const double* a = REAL(par);
  try { f = grow(REAL(x), REAL(y), Rf_nrows(x), Rf_ncols(x), a[0], a[1], a[2], (uint64_t)a[3], a[4], a[5], a[6], (uint64_t)a[7], (uint64_t)a[8], a[9] != 0, a[10], CHAR(STRING_ELT(file, 0))); }
  catch (std::exception& e) { std::snprintf(msg, sizeof msg, "%s", e.what()); }
  if (!f) Rf_error("%s", msg);
  SEXP r = PROTECT(R_MakeExternalPtr(f, R_NilValue, R_NilValue)); R_RegisterCFinalizer(r, fin); UNPROTECT(1); return r;
}
// vote: average of leaf values, or of leaf majority votes (binary)
extern "C" SEXP C_pred(SEXP fp, SEXP x, SEXP vote) {
  Forest* f = (Forest*)R_ExternalPtrAddr(fp); const size_t n = Rf_nrows(x), p = Rf_ncols(x); const double* X = REAL(x); const bool v = Rf_asLogical(vote);
  SEXP r = PROTECT(Rf_allocVector(REALSXP, n)); double* o = REAL(r);
#pragma omp parallel for
  for (size_t i = 0; i < n; ++i) {
    double s = 0; double z[4096]; for (size_t j = 0; j < p; ++j) z[j] = X[j * n + i];
    for (auto& t : f->t) { uint32_t k = 0; while (t[k].left) k = z[t[k].var] <= t[k].value ? t[k].left : t[k].left + 1; s += v ? (std::fabs(t[k].value - .5) < 1e-6 ? .5 : t[k].value > .5) : t[k].value; }
    o[i] = s / f->t.size();
  }
  UNPROTECT(1); return r;
}
extern "C" SEXP C_size(SEXP fp) { Forest* f = (Forest*)R_ExternalPtrAddr(fp); double s = 0; for (auto& t : f->t) s += t.size(); return Rf_ScalarReal(s / f->t.size()); }
