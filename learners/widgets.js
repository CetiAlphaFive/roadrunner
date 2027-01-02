/* Interactive figures for the learner pages. Plain JavaScript, no libraries.
   A page holds <div class="rr-widget" data-widget="name"> with its data in a
   JSON <script>; WIDGETS[name](host, data) draws it. */
(function () {
  "use strict";

  // ---- small helpers -------------------------------------------------------
  const NS = "http://www.w3.org/2000/svg";
  function add(el, attrs, kids) {
    for (const k in attrs || {}) {
      if (k === "text") el.textContent = attrs[k];
      else if (k.slice(0, 2) === "on") el.addEventListener(k.slice(2), attrs[k]);
      else if (attrs[k] !== null && attrs[k] !== undefined) el.setAttribute(k, attrs[k]);
    }
    (kids || []).forEach(k => el.append(k));
    return el;
  }
  const h = (tag, attrs, ...kids) => add(document.createElement(tag), attrs, kids);
  const s = (tag, attrs, ...kids) => add(document.createElementNS(NS, tag), attrs, kids);
  const clamp = (v, a, b) => Math.max(a, Math.min(b, v));
  const range = n => Array.from({ length: n }, (_, i) => i);
  const sum = a => a.reduce((p, c) => p + c, 0);
  const mean = a => sum(a) / a.length;
  const extent = a => [Math.min(...a), Math.max(...a)];
  const pad = ([a, b], f) => [a - (b - a) * f, b + (b - a) * f];
  const fmt = (v, d) => (Object.is(v, -0) ? 0 : v).toFixed(d === undefined ? 2 : d).replace("-", "\u2212");
  const pct = v => Math.round(100 * v) + "%";
  // wording: plain, or the version for the "Technical" switch (pkgdown/extra.js)
  const isTech = () => document.documentElement.dataset.rrView === "technical";
  const tx = (plain, tech) => isTech() ? tech : plain;

  const sig3 = v => String(+v.toPrecision(2));

  // the same pseudo-random numbers on every visit
  function rng(seed) {
    let a = seed >>> 0;
    const u = () => {
      a = (a + 0x6d2b79f5) | 0;
      let t = Math.imul(a ^ (a >>> 15), 1 | a);
      t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
    u.normal = () => Math.sqrt(-2 * Math.log(1 - u())) * Math.cos(2 * Math.PI * u());
    u.int = n => Math.floor(u() * n);
    return u;
  }

  function ticks([a, b], n) {
    const raw = (b - a) / (n || 5), p = Math.pow(10, Math.floor(Math.log10(raw)));
    const step = [1, 2, 5, 10].find(m => m * p >= raw) * p, out = [];
    for (let v = Math.ceil(a / step) * step; v <= b + 1e-9; v += step) out.push(+v.toPrecision(10));
    return out;
  }

  // Cholesky solve of a symmetric positive definite system
  function chol(A) {
    const n = A.length, L = A.map(r => r.slice());
    for (let j = 0; j < n; j++) {
      for (let k = 0; k < j; k++) for (let i = j; i < n; i++) L[i][j] -= L[i][k] * L[j][k];
      const d = Math.sqrt(Math.max(L[j][j], 1e-12));
      for (let i = j; i < n; i++) L[i][j] /= d;
    }
    return L;
  }
  function cholSolve(L, b) {
    const n = L.length, x = b.slice();
    for (let i = 0; i < n; i++) { for (let k = 0; k < i; k++) x[i] -= L[i][k] * x[k]; x[i] /= L[i][i]; }
    for (let i = n - 1; i >= 0; i--) { for (let k = i + 1; k < n; k++) x[i] -= L[k][i] * x[k]; x[i] /= L[i][i]; }
    return x;
  }
  function leastSquares(X, y) {
    const p = X[0].length, A = range(p).map(() => Array(p).fill(0)), b = Array(p).fill(0);
    X.forEach((r, i) => { for (let j = 0; j < p; j++) { b[j] += r[j] * y[i]; for (let k = 0; k < p; k++) A[j][k] += r[j] * r[k]; } });
    for (let j = 0; j < p; j++) A[j][j] += 1e-8 * (1 + A[j][j]);
    return cholSolve(chol(A), b);
  }

  let frames = 0;
  // ---- plot frame ----------------------------------------------------------
  function frame(host, o) {
    const W = clamp(host.clientWidth || 680, o.minW || 300, 760), H = o.h || Math.round(clamp(W * 0.56, 250, 390));
    const m = Object.assign({ l: 46, r: 12, t: 12, b: 42 }, o.m);
    const svg = s("svg", { viewBox: `0 0 ${W} ${H}`, class: "rr-svg", role: "img", "aria-label": o.label || "" });
    const X = v => m.l + (v - o.x[0]) / (o.x[1] - o.x[0]) * (W - m.l - m.r);
    const Y = v => H - m.b - (v - o.y[0]) / (o.y[1] - o.y[0]) * (H - m.t - m.b);
    const ax = s("g", { class: "rr-axis" });
    (o.xt || ticks(o.x, W < 460 ? 4 : 6)).forEach(t => ax.append(
      s("line", { x1: X(t), x2: X(t), y1: m.t, y2: H - m.b }),
      s("text", { x: X(t), y: H - m.b + 17, "text-anchor": "middle", text: o.xf ? o.xf(t) : fmtTick(t) })));
    (o.yt || ticks(o.y, 5)).forEach(t => ax.append(
      s("line", { y1: Y(t), y2: Y(t), x1: m.l, x2: W - m.r }),
      s("text", { x: m.l - 7, y: Y(t) + 4, "text-anchor": "end", text: o.yf ? o.yf(t) : fmtTick(t) })));
    if (o.xl) ax.append(s("text", { class: "rr-lab", x: (m.l + W - m.r) / 2, y: H - 6, "text-anchor": "middle", text: o.xl }));
    svg.append(ax);
    if (o.yl) host.append(h("div", { class: "rr-ylab", text: o.yl }));
    const id = "rr-clip-" + (++frames); svg.append(s("clipPath", { id }, s("rect", { x: m.l, y: m.t, width: W - m.l - m.r, height: H - m.t - m.b })));
    const g = s("g"); svg.append(g); host.append(svg);
    return {
      svg, g, X, Y, W, H, m, clip: (...els) => els.forEach(e => e.setAttribute("clip-path", `url(#${id})`)),
      ix: px => o.x[0] + (px - m.l) / (W - m.l - m.r) * (o.x[1] - o.x[0]),
      iy: py => o.y[0] + (H - m.b - py) / (H - m.t - m.b) * (o.y[1] - o.y[0]),
      layer: cls => { const e = s("g", { class: cls || null }); g.append(e); return e; },
      path: (xs, ys) => xs.map((x, i) => (i ? "L" : "M") + X(x).toFixed(1) + " " + Y(ys[i]).toFixed(1)).join(""),
      at: e => { const r = svg.getBoundingClientRect(); return [(e.clientX - r.left) * W / r.width, (e.clientY - r.top) * H / r.height]; }
    };
  }
  const fmtTick = t => (Math.abs(t) >= 10000 ? t.toLocaleString("en-US") : String(t)).replace("-", "\u2212");
  const dots = (f, L, xs, ys, cls, r) => xs.forEach((x, i) => L.append(s("circle", { cx: f.X(x), cy: f.Y(ys[i]), r: r || 3.5, class: cls || "rr-dot" })));

  // drag with pointer; move() gets plot coordinates
  function draggable(f, el, move, step) {
    el.style.touchAction = "none"; el.classList.add("rr-grab"); el.setAttribute("tabindex", "0");
    el.addEventListener("pointerdown", e => { e.preventDefault(); el.setPointerCapture(e.pointerId); el.classList.add("is-on"); });
    el.addEventListener("pointermove", e => { if (el.hasPointerCapture(e.pointerId)) { const [a, b] = f.at(e); move(f.ix(a), f.iy(b)); } });
    ["pointerup", "pointercancel"].forEach(t => el.addEventListener(t, () => el.classList.remove("is-on")));
    if (step) el.addEventListener("keydown", e => {
      const d = { ArrowLeft: [-1, 0], ArrowRight: [1, 0], ArrowUp: [0, 1], ArrowDown: [0, -1] }[e.key];
      if (d) { e.preventDefault(); step(d[0], d[1]); }
    });
  }

  // ---- controls ------------------------------------------------------------
  const bar = host => { const b = h("div", { class: "rr-controls" }); host.append(b); return b; };
  function slider(box, label, o, on) {
    const out = h("output"), inp = h("input", { type: "range", min: o.min, max: o.max, step: o.step || 1, value: o.value });
    const show = () => { const t = o.show ? o.show(+inp.value) : inp.value; out.textContent = t; inp.setAttribute("aria-valuetext", t); };
    inp.addEventListener("input", () => { show(); on(+inp.value); });
    box.append(h("label", { class: "rr-slider" }, h("span", {}, label + " ", out), inp)); show();
    return { get value() { return +inp.value; }, set: v => { inp.value = v; show(); } };
  }
  function button(box, text, on) { const b = h("button", { type: "button", class: "rr-btn", text, onclick: on }); box.append(b); return b; }
  function choose(box, label, opts, value, on) {
    const g = h("div", { class: "rr-seg", role: "group", "aria-label": label }), bs = opts.map(([v, t]) => {
      const b = h("button", { type: "button", text: t, "aria-pressed": v === value, onclick: () => { pick(v); on(v); } });
      b._v = v; g.append(b); return b;
    });
    const pick = v => bs.forEach(b => b.setAttribute("aria-pressed", b._v === v));
    box.append(g); return { set: pick };
  }
  function player(box, sl, max, on, ms) {
    let id = null; const b = button(box, "Play", () => id ? stop() : start());
    const stop = () => { clearInterval(id); id = null; b.textContent = "Play"; };
    const start = () => { if (sl.value >= max) { sl.set(0); on(0); } b.textContent = "Pause"; id = setInterval(() => { const v = sl.value + 1; sl.set(v); on(v); if (v >= max) stop(); }, ms || 120); };
    stops.push(stop);
  }
  // a row of numbers under the figure; returns a setter
  function readout(host, names) {
    const box = h("div", { class: "rr-read", "aria-live": "polite" }), vals = names.map(n => {
      const b = h("b"); box.append(h("div", {}, b, h("span", { text: n }))); return b;
    });
    host.append(box); return (...v) => v.forEach((x, i) => { vals[i].textContent = x; });
  }
  const note = host => { const p = h("p", { class: "rr-note", "aria-live": "polite" }); host.append(p); return t => { p.textContent = t; }; };
  function legend(host, items) {
    host.append(h("div", { class: "rr-key" }, ...items.map(([cls, t]) => h("span", {}, h("i", { class: cls }), t))));
  }
  let tip;
  function showTip(e, html) {
    if (!tip) { tip = h("div", { class: "rr-tip" }); document.body.append(tip); }
    tip.replaceChildren(...html); tip.style.display = "block";
    const w = tip.offsetWidth, x = clamp(e.clientX + 14, 6, innerWidth - w - 6);
    tip.style.left = x + "px"; tip.style.top = (e.clientY + 18 + tip.offsetHeight > innerHeight ? e.clientY - tip.offsetHeight - 12 : e.clientY + 18) + "px";
  }
  const hideTip = () => { if (tip) tip.style.display = "none"; };

  // canvas colours follow the light or dark theme
  const css = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
  const onTheme = [];
  new MutationObserver(() => onTheme.forEach(f => f())).observe(document.documentElement, { attributes: true, attributeFilter: ["data-bs-theme"] });
  const rgb = hex => [1, 3, 5].map(i => parseInt(hex.slice(i, i + 2), 16));

  // ---- two-dimensional class maps, used by cart, frf, ferns, lda and overview
  const SP = ["rr-c1", "rr-c2", "rr-c3"];
  function classMap(host, o) {
    const f = frame(host, Object.assign({ m: { l: 46, r: 12, t: 12, b: 42 } }, o));
    const nx = o.nx || 90, ny = o.ny || 64, cv = h("canvas", { width: nx, height: ny });
    const w = f.W - f.m.l - f.m.r, ht = f.H - f.m.t - f.m.b;
    const im = s("image", { x: f.m.l, y: f.m.t, width: w, height: ht, preserveAspectRatio: "none", class: "rr-map" });
    f.g.append(im);
    let last = null;
    const gx = range(nx).map(i => o.x[0] + (i + 0.5) / nx * (o.x[1] - o.x[0])), gy = range(ny).map(i => o.y[1] - (i + 0.5) / ny * (o.y[1] - o.y[0]));
    // prob(i, j) gives class shares for a cell
    f.paint = prob => {
      last = prob; const ctx = cv.getContext("2d"), d = ctx.createImageData(nx, ny), cols = ["--rr-1", "--rr-2", "--rr-3"].map(c => rgb(css(c)));
      for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) {
        const p = prob(i, j), k = (j * nx + i) * 4; let top = 0;
        for (let c = 1; c < p.length; c++) if (p[c] > p[top]) top = c;
        for (let q = 0; q < 3; q++) d.data[k + q] = cols[top][q];
        d.data[k + 3] = p.length ? 255 * clamp((p[top] - 0.34) / 0.66, 0.1, 1) * 0.5 : 0;
      }
      ctx.putImageData(d, 0, 0); im.setAttribute("href", cv.toDataURL());
    };
    onTheme.push(() => last && f.paint(last));
    f.gx = gx; f.gy = gy; f.nx = nx; f.ny = ny;
    return f;
  }
  const speciesKey = (host, lv) => legend(host, lv.map((t, i) => [SP[i], t]));
  function classDots(f, L, P) {
    L.replaceChildren(...P.x.map((x, i) => s("circle", { cx: f.X(x), cy: f.Y(P.y[i]), r: 4, class: "rr-pt " + SP[P.c[i]] })));
  }

  // a small classification tree on two columns
  function growTree(P, idx, o) {
    const K = o.K, cnt = Array(K).fill(0); idx.forEach(i => cnt[P.c[i]]++);
    const n = idx.length, gini = c => { const t = sum(c); return t ? t - sum(c.map(v => v * v)) / t : 0; };
    const leaf = { p: cnt.map(v => v / n), n };
    if (n < (o.min || 2) || Math.max(...cnt) === n || (o.depth || 0) >= (o.maxDepth || 30)) return leaf;
    let best = null; const vars = o.one ? [o.u() < 0.5 ? 0 : 1] : [0, 1];
    for (const v of vars) {
      const a = v ? P.y : P.x, ord = idx.slice().sort((i, j) => a[i] - a[j]), L = Array(K).fill(0), R = cnt.slice();
      for (let q = 0; q < n - 1; q++) {
        L[P.c[ord[q]]]++; R[P.c[ord[q]]]--;
        if (a[ord[q]] === a[ord[q + 1]]) continue;
        const g = gini(L) + gini(R);
        if (!best || g < best.g - 1e-12) best = { g, v, cut: (a[ord[q]] + a[ord[q + 1]]) / 2 };
      }
    }
    if (!best) return leaf;
    const a = best.v ? P.y : P.x, sub = Object.assign({}, o, { depth: (o.depth || 0) + 1 });
    return { v: best.v, cut: best.cut, p: leaf.p, n, l: growTree(P, idx.filter(i => a[i] < best.cut), sub), r: growTree(P, idx.filter(i => a[i] >= best.cut), sub) };
  }
  const drop = (t, x, y) => { while (t.l) t = (t.v ? y : x) < t.cut ? t.l : t.r; return t; };

  // ---- the widgets ---------------------------------------------------------
  const WIDGETS = {};

  WIDGETS.ols = function (host, d) {
    const x = d.x.slice(); let y = d.y.slice();
    const f = frame(host, { x: pad(extent(x), 0.06), y: pad(extent(y), 0.1), xl: d.xl, yl: d.yl, label: "Scatter plot with a fitted line. Drag a point and the line follows." });
    const sq = f.layer("rr-squares"), start = s("path", { class: "rr-line rr-ghost" }), line = s("path", { class: "rr-line rr-s1" });
    f.g.append(start, line); f.clip(start, line, sq); const pts = f.layer();
    let squares = true;
    const fit = () => { const mx = mean(x), my = mean(y), b = sum(x.map((v, i) => (v - mx) * (y[i] - my))) / sum(x.map(v => (v - mx) ** 2)); return [my - b * mx, b]; };
    const xr = pad(extent(x), 0.06);
    const circles = x.map((_, i) => {
      const c = s("circle", { r: 7, class: "rr-dot rr-big", "aria-label": "Point " + (i + 1) });
      const mv = (a, b) => { x[i] = clamp(a, xr[0], xr[1]); y[i] = clamp(b, f.iy(f.H - f.m.b), f.iy(f.m.t)); draw(); };
      draggable(f, c, mv, (a, b) => mv(x[i] + a * 0.1, y[i] + b * 0.3)); pts.append(c); return c;
    });
    const read = readout(host, [tx("slope", "estimated slope"), tx("total area of the squares", "residual sum of squares")]);
    function draw() {
      const [a, b] = fit(); line.setAttribute("d", f.path(xr, xr.map(v => a + b * v)));
      circles.forEach((c, i) => { c.setAttribute("cx", f.X(x[i])); c.setAttribute("cy", f.Y(y[i])); });
      sq.replaceChildren(...(squares ? x.map((v, i) => {
        const p = f.Y(y[i]), q = f.Y(a + b * v), e = Math.abs(p - q);
        return s("rect", { x: q > p ? f.X(v) : f.X(v) - e, y: Math.min(p, q), width: e, height: e });
      }) : []));
      read(fmt(b), fmt(sum(y.map((v, i) => (v - a - b * x[i]) ** 2)), 0));
    }
    const c = bar(host);
    button(c, tx("Hide the squares", "Hide squared residuals"), e => { squares = !squares; e.target.textContent = squares ? tx("Hide the squares", "Hide squared residuals") : tx("Show the squares", "Show squared residuals"); draw(); });
    button(c, tx("Start over", "Reset"), () => { d.x.forEach((v, i) => { x[i] = v; }); y = d.y.slice(); draw(); });
    draw(); start.setAttribute("d", line.getAttribute("d"));
  };

  WIDGETS.logreg = function (host, d) {
    let x = d.x.slice(), y = d.y.slice(), cut = 0.5; const xr = pad(extent(x), 0.05), u = rng(3);
    const jit = range(600).map(() => (u() - 0.5) * 0.09);
    const f = frame(host, { x: xr, y: [-0.1, 1.1], yt: [0, 0.25, 0.5, 0.75, 1], yf: pct, xl: d.xl, yl: d.yl, label: "Penguins by body mass, with an S-shaped curve for the chance of being male." });
    const pts = f.layer(), line = s("path", { class: "rr-line rr-s1" }), thr = s("line", { class: "rr-cut", x1: f.m.l, x2: f.W - f.m.r }), vert = s("line", { class: "rr-cut" });
    f.g.append(thr, vert, line);
    const gx = range(81).map(i => xr[0] + i / 80 * (xr[1] - xr[0]));
    const read = readout(host, tx(["called male and are", "called male but are not", "missed males", "correct"], ["true positives", "false positives", "false negatives", "accuracy"]));
    function draw() {
      const mx = mean(x), sx = Math.sqrt(mean(x.map(v => (v - mx) ** 2))), z = x.map(v => (v - mx) / sx); let a = 0, b = 0;
      for (let it = 0; it < 30; it++) {
        let g0 = 0, g1 = -1e-3 * b, h0 = 1e-9, h1 = 0, h2 = 1e-3;
        z.forEach((v, i) => { const p = 1 / (1 + Math.exp(-a - b * v)), w = p * (1 - p); g0 += y[i] - p; g1 += (y[i] - p) * v; h0 += w; h1 += w * v; h2 += w * v * v; });
        const D = h0 * h2 - h1 * h1, da = (h2 * g0 - h1 * g1) / D, db = (h0 * g1 - h1 * g0) / D; a += clamp(da, -4, 4); b += clamp(db, -4, 4);
        if (Math.abs(da) + Math.abs(db) < 1e-8) break;
      }
      const P = v => 1 / (1 + Math.exp(-a - b * (v - mx) / sx));
      line.setAttribute("d", f.path(gx, gx.map(P)));
      thr.setAttribute("y1", f.Y(cut)); thr.setAttribute("y2", f.Y(cut));
      const xc = f.X(mx + sx * (Math.log(cut / (1 - cut)) - a) / b), ok = xc > f.m.l && xc < f.W - f.m.r;
      add(vert, { x1: ok ? xc : -9, x2: ok ? xc : -9, y1: f.m.t, y2: f.H - f.m.b });
      pts.replaceChildren(...x.map((v, i) => s("circle", { cx: f.X(v), cy: f.Y(y[i] + jit[i % 600]), r: 4, class: "rr-pt " + (y[i] ? "rr-c1" : "rr-c2") })));
      let tp = 0, fp = 0, fn = 0, tn = 0; x.forEach((v, i) => { const q = P(v) >= cut; if (q) { if (y[i]) tp++; else fp++; } else if (y[i]) fn++; else tn++; });
      read(tp, fp, fn, pct((tp + tn) / x.length));
    }
    f.svg.style.cursor = "crosshair";
    f.svg.addEventListener("click", e => { const [a, b] = f.at(e), v = f.ix(a); if (v < xr[0] || v > xr[1]) return; x.push(v); y.push(f.iy(b) > 0.5 ? 1 : 0); draw(); });
    const c = bar(host);
    slider(c, tx("Call it male above", "Classification threshold"), { min: 5, max: 95, value: 50, show: v => v + "%" }, v => { cut = v / 100; draw(); });
    button(c, tx("Start over", "Reset"), () => { x = d.x.slice(); y = d.y.slice(); draw(); });
    legend(host, [["rr-c1", tx("male", "male (y = 1)")], ["rr-c2", tx("female", "female (y = 0)")]]); draw();
  };

  WIDGETS.enet = function (host, d) {
    let m = "lasso", k = d.best.lasso;
    const f = frame(host, { x: [0, 101], y: [-1.08, 1.08], yt: [-1, 0, 1], yf: v => v ? (v > 0 ? "+" : "\u2212") : "0", xl: "infrared channel", yl: tx("Weight on each channel (relative to the largest)", "Coefficient per channel (relative to the largest)"), h: 290, m: { l: 30 }, label: "Bars show the weight on each of 100 infrared channels." });
    const L = f.layer(), bw = Math.max(1.5, (f.W - 42) / 101 - 1.5);
    const read = readout(host, tx(["channels in use", "typical error on new samples (points of fat)"], ["non-zero coefficients", "test root mean squared error (percentage points)"]));
    function draw() {
      const b = d.beta[m][k], mx = Math.max(1e-9, ...b.map(Math.abs));
      L.replaceChildren(s("line", { class: "rr-zero", x1: f.m.l, x2: f.W - f.m.r, y1: f.Y(0), y2: f.Y(0) }), ...b.map((v, i) => {
        const a = f.Y(Math.max(0, v / mx)), z = f.Y(Math.min(0, v / mx));
        return v ? s("rect", { x: f.X(i + 1) - bw / 2, y: a, width: bw, height: Math.max(1.5, z - a), class: v > 0 ? "rr-c1" : "rr-c2" }) : s("g");
      }));
      read(b.filter(v => v !== 0).length + " of 100", fmt(d.rmse[m][k]));
    }
    const c = bar(host);
    choose(c, "Penalty", [["ridge", tx("ridge()", "L2: ridge()")], ["enet", tx("enet()", "L1 + L2: enet()")], ["lasso", tx("lasso()", "L1: lasso()")]], m, v => { m = v; draw(); });
    const sl = slider(c, tx("Penalty strength", "Penalty \u03bb"), { min: 0, max: d.nl - 1, value: d.nl - 1 - k, show: v => v === 0 ? "weakest" : v === d.nl - 1 ? "strongest" : v + " of " + (d.nl - 1) }, v => { k = d.nl - 1 - v; draw(); });
    button(c, tx("Use the cross-validated choice", "Use \u03bb from cross-validation"), () => { k = d.best[m]; sl.set(d.nl - 1 - k); draw(); });
    legend(host, [["rr-c1", tx("more signal here means more fat", "positive coefficient")], ["rr-c2", tx("more signal here means less fat", "negative coefficient")]]); draw();
  };

  // knots: place the bends yourself
  WIDGETS.ares = function (host, d) {
    const xr = [0, 60]; let knots = [20, 35], shown = false;
    const f = frame(host, { x: xr, y: [-145, 90], xl: d.xl, yl: d.yl, label: "Motorcycle crash data with a bent line. Drag the knots to change where it bends." });
    dots(f, f.layer(), d.x, d.y);
    const theirs = s("path", { class: "rr-line rr-s2", d: f.path(d.gx, d.fit), visibility: "hidden" }), mine = s("path", { class: "rr-line rr-s1" });
    f.g.append(theirs, mine); f.clip(mine); const K = f.layer();
    const tss = (m => sum(d.y.map(v => (v - m) ** 2)))(mean(d.y)), read = readout(host, tx(["variation your line explains", "variation ares() explains", "your bends / its bends"], ["R\u00b2, your knots", "R\u00b2, ares()", "knots, yours / ares()"]));
    const gx = range(241).map(i => i / 4), basis = v => [1, v / 30, ...knots.map(k => Math.max(0, v - k) / 30)];
    function draw() {
      const b = leastSquares(d.x.map(basis), d.y), P = v => sum(basis(v).map((q, i) => q * b[i]));
      mine.setAttribute("d", f.path(gx, gx.map(P)));
      read(pct(1 - sum(d.x.map((v, i) => (d.y[i] - P(v)) ** 2)) / tss), shown ? pct(d.r2) : "?", knots.length + " / " + (shown ? d.knots.length : "?"));
    }
    function build() {
      K.replaceChildren(...knots.map((k, i) => {
        const ln = s("line", { class: "rr-cut", y1: f.m.t, y2: f.H - f.m.b }), c = s("circle", { r: 10, cy: f.H - f.m.b, class: "rr-knot", "aria-label": "Knot " + (i + 1) });
        const put = v => { knots[i] = clamp(v, 1, 59); ln.setAttribute("x1", f.X(knots[i])); ln.setAttribute("x2", f.X(knots[i])); c.setAttribute("cx", f.X(knots[i])); };
        put(k); draggable(f, c, v => { put(v); draw(); }, a => { put(knots[i] + a * 0.5); draw(); });
        return s("g", {}, ln, c);
      })); draw();
    }
    const c = bar(host);
    button(c, "Add a knot", () => { if (knots.length < 8) { const a = [0, ...knots.slice().sort((p, q) => p - q), 60]; let g = 0; for (let i = 1; i < a.length; i++) if (a[i] - a[i - 1] > a[g + 1] - a[g]) g = i - 1; knots.push((a[g] + a[g + 1]) / 2); build(); } });
    button(c, tx("Remove one", "Remove a knot"), () => { if (knots.length) { knots.pop(); build(); } });
    button(c, tx("Show what ares() found", "Show the ares() fit"), e => { shown = !shown; theirs.setAttribute("visibility", shown ? "visible" : "hidden"); e.target.textContent = shown ? "Hide ares()" : tx("Show what ares() found", "Show the ares() fit"); draw(); });
    legend(host, [["rr-c1", tx("your line", "least squares, your knots")], ["rr-c2", "ares()"]]); build();
  };

  WIDGETS.krls = function (host, d) {
    const n = d.x.length, mx = mean(d.x), sx = Math.sqrt(sum(d.x.map(v => (v - mx) ** 2)) / (n - 1)), my = mean(d.y), sy = Math.sqrt(sum(d.y.map(v => (v - my) ** 2)) / (n - 1));
    const z = d.x.map(v => (v - mx) / sx), t = d.y.map(v => (v - my) / sy), gx = range(161).map(i => i * 0.375), gz = gx.map(v => (v - mx) / sx);
    const start = [Math.log10(0.02), Math.log10(0.001)], best = [Math.log10(d.sigma), Math.log10(d.lambda)]; let [ls, ll] = start, bumps = true;
    const f = frame(host, { x: [0, 60], y: [-145, 90], xl: d.xl, yl: d.yl, label: "Motorcycle crash data with a smooth curve built from bumps." });
    const B = f.layer("rr-bumps"); dots(f, f.layer(), d.x, d.y); const line = s("path", { class: "rr-line rr-s1" }); f.g.append(line); f.clip(B, line);
    const read = readout(host, tx(["error when each point is left out (g)", "error with the choice of krls()"], ["leave-one-out root mean squared error (g)", "the same at the krls() defaults (g)"]));
    function solve(sig, lam) {
      const A = z.map((a, i) => z.map((b, j) => Math.exp(-((a - b) ** 2) / sig) + (i === j ? lam : 0))), L = chol(A), c = cholSolve(L, t);
      // diagonal of the inverse, for the leave-one-out error
      const inv = Array(n).fill(0);
      for (let k = 0; k < n; k++) { const v = Array(n).fill(0); for (let i = k; i < n; i++) { let q = i === k ? 1 : 0; for (let j = k; j < i; j++) q -= L[i][j] * v[j]; v[i] = q / L[i][i]; inv[k] += v[i] * v[i]; } }
      return { c, loo: sy * Math.sqrt(mean(c.map((v, i) => (v / inv[i]) ** 2))) };
    }
    const ref = solve(d.sigma, d.lambda).loo;
    function draw() {
      const sig = 10 ** ls, { c, loo } = solve(sig, 10 ** ll), k = (a, i) => c[i] * Math.exp(-((a - z[i]) ** 2) / sig);
      line.setAttribute("d", f.path(gx, gz.map(a => clamp(my + sy * sum(c.map((_, i) => k(a, i))), -400, 400))));
      B.replaceChildren(...(bumps ? range(Math.ceil(n / 3)).map(q => s("path", { d: f.path(gx, gz.map(a => clamp(my + sy * k(a, q * 3), -400, 400))) })) : []));
      read(fmt(loo, 1), fmt(ref, 1));
    }
    const c = bar(host);
    const s1 = slider(c, tx("Bump width", "Bandwidth \u03c3 ="), { min: -3, max: 1.5, step: 0.05, value: ls, show: v => isTech() ? sig3(10 ** v) : 10 ** v < 0.1 ? "narrow" : 10 ** v < 3 ? "medium" : "wide" }, v => { ls = v; draw(); });
    const s2 = slider(c, tx("Penalty", "Penalty \u03bb ="), { min: -5, max: 1.5, step: 0.05, value: ll, show: v => isTech() ? sig3(10 ** v) : v < -2.5 ? "light" : v < 0 ? "medium" : "heavy" }, v => { ll = v; draw(); });
    button(c, tx("Let krls() choose", "Use the krls() defaults"), () => { [ls, ll] = best; s1.set(ls); s2.set(ll); draw(); });
    button(c, tx("Hide the bumps", "Hide the kernel terms"), e => { bumps = !bumps; e.target.textContent = bumps ? tx("Hide the bumps", "Hide the kernel terms") : tx("Show the bumps", "Show the kernel terms"); draw(); });
    draw();
  };

  // ---- support vector machine: the dual solved in the page, as svm() does ----
  // lines where a grid of values crosses a level
  function contour(f, v, lev) {
    const at = (i, j) => v[j * f.nx + i] - lev, out = [], mid = (a, b, p, q) => p + (q - p) * a / (a - b);
    for (let j = 0; j < f.ny - 1; j++) for (let i = 0; i < f.nx - 1; i++) {
      const a = at(i, j), b = at(i + 1, j), c = at(i + 1, j + 1), d = at(i, j + 1), x0 = f.X(f.gx[i]), x1 = f.X(f.gx[i + 1]), y0 = f.Y(f.gy[j]), y1 = f.Y(f.gy[j + 1]), p = [];
      if (a * b < 0) p.push([mid(a, b, x0, x1), y0]); if (b * c < 0) p.push([x1, mid(b, c, y0, y1)]);
      if (d * c < 0) p.push([mid(d, c, x0, x1), y1]); if (a * d < 0) p.push([x0, mid(a, d, y0, y1)]);
      for (let k = 0; k + 1 < p.length; k += 2) out.push("M" + p[k].map(z => z.toFixed(1)).join(" ") + "L" + p[k + 1].map(z => z.toFixed(1)).join(" "));
    }
    return out.join("");
  }
  // sequential minimal optimisation with second-order choice of the pair (Fan, Chen and Lin 2005)
  function smo(K, y, C) {
    const n = y.length, a = new Float64Array(n), v = Float64Array.from(y); // v = -y * gradient
    const up = i => y[i] > 0 ? a[i] < C : a[i] > 0, low = i => y[i] > 0 ? a[i] > 0 : a[i] < C; let hi, lo;
    for (let it = 0; it < 50000; it++) {
      let i = -1, j = -1, best = 0; hi = -Infinity; lo = Infinity;
      for (let t = 0; t < n; t++) if (up(t) && v[t] > hi) { hi = v[t]; i = t; }
      for (let t = 0; t < n; t++) if (low(t)) { if (v[t] < lo) lo = v[t]; const g = hi - v[t]; if (g > 0) { const s = g * g / Math.max(K[i][i] + K[t][t] - 2 * K[i][t], 1e-12); if (s > best) { best = s; j = t; } } }
      if (j < 0 || hi - lo <= 1e-3) break;
      const e = Math.min((hi - v[j]) / Math.max(K[i][i] + K[j][j] - 2 * K[i][j], 1e-12), y[i] > 0 ? C - a[i] : a[i], y[j] > 0 ? a[j] : C - a[j]);
      a[i] = clamp(a[i] + y[i] * e, 0, C); a[j] = clamp(a[j] - y[j] * e, 0, C);
      if (a[i] > C - 1e-10 * C) a[i] = C; if (a[j] > C - 1e-10 * C) a[j] = C;
      for (let t = 0; t < n; t++) v[t] -= e * (K[i][t] - K[j][t]);
    }
    const free = range(n).filter(t => a[t] > 0 && a[t] < C);
    return { a, rho: free.length ? mean(free.map(t => v[t])) : (hi + lo) / 2 };
  }
  WIDGETS.svm = function (host, d) {
    let P, kern = "rbf", lc = 0, lg = Math.log10(0.5), brush = 0;
    const f = classMap(host, { x: d.xr, y: d.yr, xl: d.xl, yl: d.yl, label: "Penguins by bill length and depth, with the border between chinstraps and the other two species. Click to add a penguin." });
    const M = s("path", { class: "rr-cut" }), B = s("path", { class: "rr-line rr-edge" }), D = f.layer(), R = f.layer(); f.g.insertBefore(M, D); f.g.insertBefore(B, D); f.clip(M, B);
    const read = readout(host, tx(["penguins that hold the border", "penguins on the wrong side"], ["support vectors", "training misclassifications"]));
    function draw() {
      const n = P.x.length, sd = a => { const m = mean(a); return [m, Math.sqrt(sum(a.map(v => (v - m) ** 2)) / (a.length - 1))]; }, [mx, sx] = sd(P.x), [my, sy] = sd(P.y);
      const u = P.x.map(v => (v - mx) / sx), w = P.y.map(v => (v - my) / sy), y = P.c.map(c => c ? -1 : 1), g = 10 ** lg, C = 10 ** lc;
      const k = kern === "rbf" ? (a, b, i) => Math.exp(-g * ((a - u[i]) ** 2 + (b - w[i]) ** 2)) : (a, b, i) => a * u[i] + b * w[i];
      const K = u.map((_, i) => Float64Array.from(u, (_, j) => k(u[j], w[j], i))), { a, rho } = smo(K, y, C), sv = range(n).filter(i => a[i] > 0);
      const dec = (p, q) => { let t = rho; for (const i of sv) t += a[i] * y[i] * k(p, q, i); return t; };
      const V = new Float64Array(f.nx * f.ny); f.gy.forEach((q, j) => f.gx.forEach((p, i) => { V[j * f.nx + i] = dec((p - mx) / sx, (q - my) / sy); }));
      f.paint((i, j) => { const q = 0.5 + 0.5 * clamp(V[j * f.nx + i], -1, 1); return [q, 1 - q]; });
      B.setAttribute("d", contour(f, V, 0)); M.setAttribute("d", contour(f, V, 1) + contour(f, V, -1));
      classDots(f, D, P); R.replaceChildren(...sv.map(i => s("circle", { cx: f.X(P.x[i]), cy: f.Y(P.y[i]), r: 5.5, class: "rr-sv" })));
      read(sv.length + " of " + n, range(n).filter(i => (dec(u[i], w[i]) > 0) !== (y[i] > 0)).length);
    }
    const c = bar(host);
    choose(c, tx("Shape of the border", "Kernel"), [["rbf", tx("Curved", "Gaussian kernel")], ["linear", tx("Straight", "Linear kernel")]], kern, v => { kern = v; draw(); });
    slider(c, tx("Price of a mistake", "Cost C ="), { min: -2, max: 3, step: 0.25, value: lc, show: v => isTech() ? sig3(10 ** v) : v < -0.75 ? "low" : v < 1.25 ? "medium" : "high" }, v => { lc = v; draw(); });
    slider(c, tx("Bendiness", "Kernel parameter \u03b3 ="), { min: -2, max: 2, step: 0.1, value: lg, show: v => isTech() ? sig3(10 ** v) : v < -0.9 ? "stiff" : v < 0.6 ? "medium" : "very bendy" }, v => { lg = v; if (kern === "rbf") draw(); });
    choose(c, "Penguin to add", d.lv.map((t, i) => [i, "Add " + t]), 0, v => { brush = v; });
    const reset = () => { P = { x: d.x.slice(), y: d.y.slice(), c: d.c.slice() }; draw(); }; button(c, tx("Start over", "Reset"), reset);
    f.svg.style.cursor = "crosshair";
    f.svg.addEventListener("click", e => { const [a, b] = f.at(e); if (a < f.m.l || a > f.W - f.m.r || b < f.m.t || b > f.H - f.m.b) return; P.x.push(f.ix(a)); P.y.push(f.iy(b)); P.c.push(brush); draw(); });
    legend(host, [["rr-c1", d.lv[0]], ["rr-c2", d.lv[1]], ["rr-sv-key", tx("holds the border", "support vector")]]); reset();
  };

  // ---- neural network: one hidden layer, trained in the page by L-BFGS as mlp() does ----
  WIDGETS.mlp = function (host, d) {
    const ord = range(d.x.length), tr = ord.filter(i => i % 2 === 0), te = ord.filter(i => i % 2), T = 200, at = (ix, a) => ix.map(i => a[i]);
    const mx = mean(d.x), sx = Math.sqrt(mean(d.x.map(v => (v - mx) ** 2))), my = mean(at(tr, d.y)), sy = Math.sqrt(mean(at(tr, d.y).map(v => (v - my) ** 2)));
    const u = at(tr, d.x).map(v => (v - mx) / sx), t = at(tr, d.y).map(v => (v - my) / sy), ut = at(te, d.x).map(v => (v - mx) / sx), yt = at(te, d.y), n = u.length;
    const gx = range(161).map(i => i * 0.375), gz = gx.map(v => (v - mx) / sx); let H = 10, la = -4, act = "relu", seed = 1, k = T, run, parts = true;
    const f = frame(host, { x: [0, 60], y: [-145, 90], xl: d.xl, yl: d.yl, label: "Motorcycle crash data with the curve of a small neural network." });
    const U = f.layer("rr-bumps"); dots(f, f.layer(), at(te, d.x), at(te, d.y), "rr-dot rr-open"); dots(f, f.layer(), at(tr, d.x), at(tr, d.y));
    const line = s("path", { class: "rr-line rr-s1" }); f.g.append(line); f.clip(U, line);
    const read = readout(host, tx(["error on the points it learns from (g)", "error on the points held back (g)", "numbers it has learned"], ["training root mean squared error (g)", "held-out root mean squared error (g)", "parameters"]));
    const sig = z => act === "relu" ? Math.max(z, 0) : Math.tanh(z), dsig = (z, a) => act === "relu" ? +(z > 0) : 1 - a * a;
    // parameters: H weights in, H biases, H weights out, one bias
    const out = (w, z) => { let o = w[3 * H]; for (let j = 0; j < H; j++) o += w[2 * H + j] * sig(w[j] * z + w[H + j]); return o; };
    function obj(w, g) {
      const al = 10 ** la; let v = 0; if (g) g.fill(0);
      for (let i = 0; i < n; i++) {
        const e = out(w, u[i]) - t[i]; v += e * e / 2; if (!g) continue; g[3 * H] += e;
        for (let j = 0; j < H; j++) { const z = w[j] * u[i] + w[H + j], a = sig(z), b = e * w[2 * H + j] * dsig(z, a); g[j] += b * u[i]; g[H + j] += b; g[2 * H + j] += e * a; }
      }
      for (let j = 0; j < 3 * H; j++) { if (j >= H && j < 2 * H) continue; v += al / 2 * w[j] * w[j]; if (g) g[j] += al * w[j]; }
      if (g) for (let j = 0; j < g.length; j++) g[j] /= n;
      return v / n;
    }
    function train() {
      const r = rng(100 + seed), m = 3 * H + 1, lim = Math.sqrt(6 / (1 + H)), dot = (a, b) => { let v = 0; for (let i = 0; i < m; i++) v += a[i] * b[i]; return v; };
      let w = Float64Array.from(range(m), () => lim * (2 * r() - 1)), g = new Float64Array(m), v = obj(w, g), mem = []; run = [w];
      for (let it = 0; it < T; it++) {
        const q = g.slice(), al = []; for (let i = mem.length - 1; i >= 0; i--) { const p = mem[i]; al[i] = dot(p.s, q) / p.sy; for (let j = 0; j < m; j++) q[j] -= al[i] * p.y[j]; }
        if (mem.length) { const p = mem[mem.length - 1], c = p.sy / dot(p.y, p.y); for (let j = 0; j < m; j++) q[j] *= c; }
        mem.forEach((p, i) => { const b = dot(p.y, q) / p.sy; for (let j = 0; j < m; j++) q[j] += (al[i] - b) * p.s[j]; });
        const gd = -dot(g, q); let st = mem.length ? 1 : Math.min(1, 1 / Math.sqrt(dot(g, g))), w2, v2, ok = false;
        for (let b = 0; b < 30 && !ok; b++) { w2 = w.map((a, j) => a - st * q[j]); v2 = obj(w2); ok = v2 <= v + 1e-4 * st * gd; if (!ok) st /= 2; }
        if (!ok) { while (run.length <= T) run.push(w); break; }
        const g2 = new Float64Array(m); obj(w2, g2); const S = w2.map((a, j) => a - w[j]), Y = g2.map((a, j) => a - g[j]), c = dot(S, Y);
        if (c > 1e-10 * dot(Y, Y)) { mem.push({ s: S, y: Y, sy: c }); if (mem.length > 10) mem.shift(); }
        w = w2; g = g2; v = v2; run.push(w);
      }
      draw(k);
    }
    const rmse = (w, z, y) => Math.sqrt(mean(z.map((a, i) => (my + sy * out(w, a) - y[i]) ** 2)));
    function draw(q) {
      k = q; const w = run[k]; line.setAttribute("d", f.path(gx, gz.map(z => clamp(my + sy * out(w, z), -400, 400))));
      U.replaceChildren(...(parts ? range(H).map(j => s("path", { d: f.path(gx, gz.map(z => clamp(my + sy * w[2 * H + j] * sig(w[j] * z + w[H + j]), -400, 400))) })) : []));
      read(fmt(rmse(w, u, at(tr, d.y)), 1), fmt(rmse(w, ut, yt), 1), 3 * H + 1);
    }
    const c = bar(host), sl = slider(c, tx("Training steps", "L-BFGS iterations"), { min: 0, max: T, value: k }, draw); player(c, sl, T, draw, 50);
    slider(c, tx("Units", "Hidden units H ="), { min: 1, max: 40, value: H }, v => { H = v; train(); });
    slider(c, tx("Penalty", "Penalty \u03b1 ="), { min: -4, max: 1, step: 0.25, value: la, show: v => isTech() ? sig3(10 ** v) : v < -2.5 ? "light" : v < -0.5 ? "medium" : "heavy" }, v => { la = v; train(); });
    choose(c, tx("Shape of a unit", "Activation"), [["relu", tx("Hinges", "ReLU")], ["tanh", tx("S-curves", "tanh")]], act, v => { act = v; train(); });
    button(c, tx("New random start", "New starting weights"), () => { seed++; train(); });
    button(c, tx("Hide the units", "Hide the unit contributions"), e => { parts = !parts; e.target.textContent = parts ? tx("Hide the units", "Hide the unit contributions") : tx("Show the units", "Show the unit contributions"); draw(k); });
    train();
  };

  // curves computed in R, one per slider step
  WIDGETS.hal = function (host, d) {
    let m = "1", k = d.s1.best;
    const f = frame(host, { x: [0, 60], y: [-145, 90], xl: d.xl, yl: d.yl, label: "Motorcycle crash data with the hal() fit for each budget." });
    dots(f, f.layer(), d.x, d.y); const line = s("path", { class: "rr-line rr-s1" }); f.g.append(line);
    const read = readout(host, tx(["pieces in use", "cross-validated error (g)"], ["non-zero coefficients", "cross-validated root mean squared error (g)"])), D = () => m === "1" ? d.s1 : d.s0;
    const draw = () => { line.setAttribute("d", f.path(d.gx, D().fit[k])); read(D().df[k], fmt(D().cv[k], 1)); };
    const c = bar(host);
    choose(c, tx("Kind of piece", "Basis"), [["1", tx("Ramps", "Smoothness 1")], ["0", tx("Steps", "Smoothness 0")]], m, v => { m = v; draw(); });
    const sl = slider(c, tx("Budget", "Path position (\u03bb decreasing)"), { min: 0, max: d.s1.fit.length - 1, value: k, show: v => v === 0 ? tx("nothing", "\u03bb max") : v + " of " + (d.s1.fit.length - 1) }, v => { k = v; draw(); });
    button(c, tx("Use the cross-validated choice", "Use \u03bb from cross-validation"), () => { k = D().best; sl.set(k); draw(); });
    draw();
  };

  WIDGETS.bart = function (host, d) {
    const f = frame(host, { x: [0, 60], y: [-145, 90], xl: d.xl, yl: d.yl, label: "Motorcycle crash data with curves drawn from the posterior of bart()." });
    const band = s("path", { class: "rr-band", visibility: "hidden" }); f.g.append(band);
    band.setAttribute("d", f.path(d.gx, d.lo) + f.path(d.gx.slice().reverse(), d.hi.slice().reverse()).replace("M", "L") + "Z");
    const T = f.layer("rr-trail"); dots(f, f.layer(), d.x, d.y);
    const cur = s("path", { class: "rr-line rr-s1" }), avg = s("path", { class: "rr-line rr-s2", d: f.path(d.gx, d.mean), visibility: "hidden" }); f.g.append(cur, avg);
    const P = d.draws.map(v => f.path(d.gx, v)), c = bar(host), max = P.length - 1;
    const draw = k => { cur.setAttribute("d", P[k]); T.replaceChildren(...P.slice(0, k).map(p => s("path", { d: p }))); };
    const sl = slider(c, "Draw", { min: 0, max, value: 0, show: v => v + 1 + " of " + (max + 1) }, draw);
    player(c, sl, max, draw, 160);
    button(c, tx("Show the average and 95% band", "Show the posterior mean and 95% credible band"), e => { const on = avg.getAttribute("visibility") === "hidden"; [avg, band].forEach(q => q.setAttribute("visibility", on ? "visible" : "hidden")); e.target.textContent = on ? tx("Hide the average and band", "Hide the posterior mean and band") : tx("Show the average and 95% band", "Show the posterior mean and 95% credible band"); });
    legend(host, [["rr-c1", tx("one draw", "one posterior draw of f")], ["rr-c2", tx("average of all 1,000 draws", "posterior mean, 1,000 draws")]]); draw(0);
  };

  WIDGETS.boost = function (host, d) {
    const tr = range(d.x.length).filter(i => i % 2 === 0), te = range(d.x.length).filter(i => i % 2), M = 300; let depth = 2, rate = 0.1, k = 0, run;
    const f = frame(host, { x: [0, 60], y: [-145, 90], xl: d.xl, yl: d.yl, label: "Motorcycle crash data with the sum of many small trees." });
    const at = (ix, a) => ix.map(i => a[i]); dots(f, f.layer(), at(te, d.x), at(te, d.y), "rr-dot rr-open"); dots(f, f.layer(), at(tr, d.x), at(tr, d.y));
    const line = s("path", { class: "rr-line rr-s1" }); f.g.append(line);
    host.append(h("div", { class: "rr-sub", text: tx("Error after each tree", "Root mean squared error by number of trees") }));
    const eb = h("div"); host.append(eb);
    const e = frame(eb, { x: [0, M], y: [0, 55], h: 170, xl: "trees", yl: tx("typical error (g)", "error (g)"), label: "Training and held-out error by number of trees." });
    const pa = s("path", { class: "rr-line rr-s1" }), pb = s("path", { class: "rr-line rr-s2" }), now = s("line", { class: "rr-cut", y1: e.m.t, y2: e.H - e.m.b }); e.g.append(pa, pb, now);
    const gx = range(241).map(i => i / 4), xs = at(tr, d.x), ys = at(tr, d.y);
    function tree(ix, r, dep) { // regression tree on one column, rows in order of x
      const n = ix.length, S = sum(ix.map(i => r[i])), leaf = { p: S / n };
      if (dep === 0 || n < 4) return leaf;
      let L = 0, best = S * S / n + 1e-9, cut = null, at = 0;
      for (let q = 0; q < n - 1; q++) { L += r[ix[q]]; if (q < 1 || q > n - 3 || xs[ix[q]] === xs[ix[q + 1]]) continue; const g = L * L / (q + 1) + (S - L) * (S - L) / (n - q - 1); if (g > best) { best = g; cut = (xs[ix[q]] + xs[ix[q + 1]]) / 2; at = q + 1; } }
      return cut === null ? leaf : { cut, l: tree(ix.slice(0, at), r, dep - 1), r: tree(ix.slice(at), r, dep - 1) };
    }
    const go = (t, v) => { while (t.cut !== undefined) t = v < t.cut ? t.l : t.r; return t.p; };
    function train() {
      const m = mean(ys), F = xs.map(() => m), G = gx.map(() => m), H = te.map(() => m), ord = range(xs.length).sort((a, b) => xs[a] - xs[b]); run = { G: [G.slice()], a: [], b: [] };
      const rm = (p, y) => Math.sqrt(mean(p.map((v, i) => (v - y[i]) ** 2))), yt = at(te, d.y);
      for (let q = 0; ; q++) {
        run.a.push(rm(F, ys)); run.b.push(rm(H, yt)); if (q === M) break;
        const t = tree(ord, F.map((v, i) => ys[i] - v), depth);
        xs.forEach((v, i) => { F[i] += rate * go(t, v); }); gx.forEach((v, i) => { G[i] += rate * go(t, v); }); te.forEach((i, j) => { H[j] += rate * go(t, d.x[i]); }); run.G.push(G.slice());
      }
      pa.setAttribute("d", e.path(range(M + 1), run.a)); pb.setAttribute("d", e.path(range(M + 1), run.b)); draw(k);
    }
    const read = readout(host, tx(["error on the points it learns from (g)", "error on the points held back (g)", "best number of trees"], ["training root mean squared error (g)", "held-out root mean squared error (g)", "trees at the held-out minimum"]));
    function draw(v) { k = v; line.setAttribute("d", f.path(gx, run.G[k])); now.setAttribute("x1", e.X(k)); now.setAttribute("x2", e.X(k)); read(fmt(run.a[k], 1), fmt(run.b[k], 1), run.b.indexOf(Math.min(...run.b))); }
    const c = bar(host), sl = slider(c, tx("Trees", "Trees M ="), { min: 0, max: M, value: 0 }, draw);
    player(c, sl, M, draw, 40);
    slider(c, tx("Learning rate", "Learning rate \u03b7 ="), { min: 1, max: 50, value: 10, show: v => fmt(v / 100) }, v => { rate = v / 100; train(); });
    slider(c, "Tree depth", { min: 1, max: 5, value: 2 }, v => { depth = v; train(); });
    legend(host, [["rr-c1", tx("points it learns from", "training set")], ["rr-c2", tx("points held back (hollow above)", "held-out set (hollow above)")]]); k = 5; sl.set(5); train();
  };

  WIDGETS.bgam = function (host, d) {
    const box = h("div", { class: "rr-panels" }); host.append(box);
    const all = [].concat(...d.terms.map(t => t.y[t.y.length - 1])), yr = pad(extent(all), 0.08);
    const cells = d.terms.map(() => h("div")); box.append(...cells);
    const P = d.terms.map((t, i) => {
      const c = cells[i]; const ti = h("div", { class: "rr-sub" }); c.append(ti);
      const w = c.clientWidth || 220, f = frame(c, { x: extent(t.x), y: yr, xt: ticks(extent(t.x), 3), yt: [-2, 0, 2], minW: 200, h: Math.round(clamp(w, 200, 420) * 0.6), m: { l: 34, b: 24, t: 6 }, label: t.name });
      f.g.append(s("line", { class: "rr-zero", x1: f.m.l, x2: f.W - f.m.r, y1: f.Y(0), y2: f.Y(0) }));
      const p = s("path", { class: "rr-line rr-s1" }); f.g.append(p); return { f, p, ti, t };
    });
    const read = readout(host, tx(["rounds so far", "columns in use", "variation explained"], ["boosting iterations", "components selected", "training R\u00b2"]));
    const draw = k => { P.forEach(q => { q.p.setAttribute("d", q.f.path(q.t.x, q.t.y[k])); const on = q.t.n[k] > 0; q.ti.textContent = q.t.name + (on ? tx(" \u00b7 picked ", " \u00b7 selected ") + q.t.n[k] + "\u00d7" : ""); q.p.classList.toggle("rr-off", !on); }); read(d.steps[k], P.filter(q => q.t.n[k] > 0).length + " of " + P.length, pct(d.r2[k])); };
    const k0 = Math.max(0, d.steps.findIndex(v => v >= 20)); // start with something to see
    const c = bar(host), sl = slider(c, tx("Rounds", "Iterations M ="), { min: 0, max: d.steps.length - 1, value: k0, show: v => d.steps[v] }, draw);
    player(c, sl, d.steps.length - 1, draw, 180); draw(k0);
  };

  WIDGETS.plda = function (host, d) {
    const f = frame(host, { x: [0, 2001], y: [-1.08, 1.08], yt: [-1, 0, 1], yf: v => v ? (v > 0 ? "+" : "\u2212") : "0", xl: "gene", yl: tx("Weight on each gene (relative to the largest)", "Coefficient per gene (relative to the largest)"), h: 210, m: { l: 30 }, label: "Weights on 2,000 genes." }), L = f.layer();
    host.append(h("div", { class: "rr-sub", text: tx("The 62 tissue samples, scored with those genes", "The 62 samples projected on the first discriminant vector") }));
    const e = frame(host, { x: [-3.2, 3.2], y: [-0.6, 1.6], yt: [], h: 130, m: { l: 30, b: 38, t: 4 }, xl: tx("score", "discriminant score"), label: "Samples along the discriminant." }), D = e.layer(), u = rng(5), jit = d.y.map(() => (u() - 0.5) * 0.5);
    const read = readout(host, tx(["genes in use", "samples wrong in cross-validation"], ["non-zero coefficients", "cross-validated misclassifications"]));
    const draw = k => {
      const q = d.fits[k]; L.replaceChildren(...q.i.map((g, j) => s("line", { x1: f.X(g), x2: f.X(g), y1: f.Y(0), y2: f.Y(q.w[j]), class: q.w[j] > 0 ? "rr-stem rr-k1" : "rr-stem rr-k2" })), s("line", { class: "rr-zero", x1: f.m.l, x2: f.W - f.m.r, y1: f.Y(0), y2: f.Y(0) }));
      D.replaceChildren(...q.z.map((z, j) => s("circle", { cx: e.X(clamp(z, -3.1, 3.1)), cy: e.Y(d.y[j] + jit[j]), r: 4.5, class: "rr-pt " + SP[1 - d.y[j]] })));
      read(q.i.length.toLocaleString("en-US") + " of 2,000", q.err + " of 62");
    };
    const c = bar(host); slider(c, tx("Penalty", "Penalty \u03bb"), { min: 0, max: d.fits.length - 1, value: 0, show: v => v === 0 ? "none" : v === d.fits.length - 1 ? "strongest" : v + " of " + (d.fits.length - 1) }, draw);
    legend(host, [["rr-c1", "healthy tissue"], ["rr-c2", "tumour"]]); draw(0);
  };

  // grow a tree by hand
  WIDGETS.cart = function (host, d) {
    const P = { x: d.x, y: d.y, c: d.c }, n = d.x.length, f = classMap(host, { x: d.xr, y: d.yr, xl: d.xl, yl: d.yl, label: "Penguins by bill length and depth. Click to cut a region in two." }), C = f.layer(), D = f.layer(), G = s("line", { class: "rr-cut" }); f.g.append(G);
    classDots(f, D, P); let root, dir = 0, hist = [], auto = false;
    const mk = idx => { const k = [0, 0, 0]; idx.forEach(i => k[d.c[i]]++); return { idx, p: k.map(v => v / Math.max(1, idx.length)) }; };
    const leaves = t => t.l ? [...leaves(t.l), ...leaves(t.r)] : [t];
    const read = readout(host, tx(["penguins you get wrong", "regions you used", "cart()"], ["training misclassifications", "leaves", "cart()"])), say = note(host);
    function cells(t, b) { if (!t.l) return []; const [x0, x1, y0, y1] = b; return t.v ? [s("line", { x1: f.X(x0), x2: f.X(x1), y1: f.Y(t.cut), y2: f.Y(t.cut) }), ...cells(t.l, [x0, x1, y0, t.cut]), ...cells(t.r, [x0, x1, t.cut, y1])] : [s("line", { x1: f.X(t.cut), x2: f.X(t.cut), y1: f.Y(y0), y2: f.Y(y1) }), ...cells(t.l, [x0, t.cut, y0, y1]), ...cells(t.r, [t.cut, x1, y0, y1])]; }
    const wrong = t => sum(leaves(t).map(q => q.idx.length - Math.round(Math.max(...q.p) * q.idx.length)));
    function split(t, v, cut) { const a = v ? d.y : d.x; t.v = v; t.cut = cut; t.l = mk(t.idx.filter(i => a[i] < cut)); t.r = mk(t.idx.filter(i => a[i] >= cut)); }
    function draw() {
      f.paint((i, j) => drop(root, f.gx[i], f.gy[j]).p); C.setAttribute("class", "rr-walls"); C.replaceChildren(...cells(root, [...d.xr, ...d.yr]));
      const w = wrong(root), k = leaves(root).length; read(w + " of " + n, k, d.wrong + tx(" wrong, ", " errors, ") + d.leaves + tx(" regions", " leaves"));
      say(tx(auto ? "These are the cuts cart() made." : k === 1 ? "One region: every penguin is called " + d.lv[root.p.indexOf(Math.max(...root.p))] + ". Make a cut." : w < d.wrong ? (k <= d.leaves ? "You beat cart() with no more regions than it used." : "Fewer mistakes than cart(), but with more regions. That is how trees overfit.") : w === d.wrong ? "Level with cart()." : "Keep cutting.",
        auto ? "The pruned tree of cart()." : k === 1 ? "Root node, majority class " + d.lv[root.p.indexOf(Math.max(...root.p))] + "." : w < d.wrong ? (k <= d.leaves ? "Fewer training errors than cart() at no more leaves: greedy splitting is not globally optimal." : "Fewer training errors than cart() with more leaves. Training error never rises with further splits, so it cannot guide tree size.") : w === d.wrong ? "Same training error as cart()." : "More training errors than cart()."));
    }
    const reset = () => { root = mk(range(n)); hist = []; auto = false; draw(); };
    const inside = e => { const [a, b] = f.at(e); return a > f.m.l && a < f.W - f.m.r && b > f.m.t && b < f.H - f.m.b ? [f.ix(a), f.iy(b)] : null; };
    f.svg.style.cursor = "crosshair";
    f.svg.addEventListener("pointermove", e => { const q = inside(e); if (!q) { G.setAttribute("visibility", "hidden"); return; } let b = [...d.xr, ...d.yr], t = root; while (t.l) { const lo = q[t.v] < t.cut; b = b.slice(); b[t.v * 2 + (lo ? 1 : 0)] = t.cut; t = lo ? t.l : t.r; } add(G, dir ? { x1: f.X(b[0]), x2: f.X(b[1]), y1: f.Y(q[1]), y2: f.Y(q[1]), visibility: "visible" } : { x1: f.X(q[0]), x2: f.X(q[0]), y1: f.Y(b[2]), y2: f.Y(b[3]), visibility: "visible" }); });
    f.svg.addEventListener("pointerleave", () => G.setAttribute("visibility", "hidden"));
    f.svg.addEventListener("click", e => { const q = inside(e); if (!q) return; if (auto) reset(); const t = drop(root, q[0], q[1]); split(t, dir, q[dir]); hist.push(t); draw(); });
    const c = bar(host);
    choose(c, tx("Direction of the cut", "Splitting variable"), [[0, tx("Cut bill length", "Split on bill length")], [1, tx("Cut bill depth", "Split on bill depth")]], 0, v => { dir = v; });
    button(c, "Undo", () => { const t = hist.pop(); if (t) { delete t.l; delete t.r; draw(); } });
    button(c, tx("Start over", "Reset"), reset);
    button(c, tx("Show what cart() does", "Show the cart() fit"), () => { reset(); auto = true; (function g(t, q) { if (q.cut !== undefined) { split(t, q.v, q.cut); g(t.l, q.l); g(t.r, q.r); } })(root, d.tree); draw(); });
    speciesKey(host, d.lv); reset();
  };

  function ensemble(host, d, kind) {
    const MAX = 200, P = { x: d.x.slice(), y: d.y.slice(), c: d.c.slice() }; let T = 1, brush = 0, depth = 3, E, acc;
    const f = classMap(host, { x: d.xr, y: d.yr, xl: d.xl, yl: d.yl, nx: 72, ny: 50, label: "Penguins by bill length and depth, with the region given to each species. Click to add a penguin." }), C = f.layer("rr-walls rr-faint"), D = f.layer();
    const read = readout(host, [kind === "frf" ? "number of trees" : "number of ferns", tx("penguins wrong, judged only by " + (kind === "frf" ? "trees" : "ferns") + " that never saw them", "out-of-bag misclassifications")]);
    const cells = f.nx * f.ny;
    function one(u) {
      const n = P.x.length, bag = range(n).map(() => u.int(n)), seen = new Set(bag);
      if (kind === "frf") { const t = growTree(P, bag, { K: 3, one: true, u }); return { seen, p: (x, y) => { const q = drop(t, x, y).p; return q.map(v => +(v === Math.max(...q))); } }; }
      const cut = range(depth).map(() => { const v = u.int(2); let i = u.int(n), j = u.int(n); const a = v ? P.y : P.x; return [v, (a[i] + a[j]) / 2]; });
      const key = (x, y) => cut.reduce((k, [v, c]) => k * 2 + ((v ? y : x) < c ? 0 : 1), 0), tab = range(2 ** depth).map(() => [1, 1, 1]), tot = [0, 0, 0];
      bag.forEach(i => { tab[key(P.x[i], P.y[i])][P.c[i]]++; tot[P.c[i]]++; });
      const sc = tab.map(r => { const q = r.map((v, c) => v / (tot[c] + 2 ** depth)), m = sum(q); return q.map(v => Math.log(v / m * 3)); });
      return { seen, cut, p: (x, y) => sc[key(x, y)] };
    }
    function train() { const u = rng(11); E = range(MAX).map(() => one(u)); acc = null; classDots(f, D, P); draw(); }
    function draw() {
      if (!acc || acc.T > T) acc = { T: 0, g: new Float64Array(cells * 3), o: P.x.map(() => [0, 0, 0]) };
      for (; acc.T < T; acc.T++) {
        const m = E[acc.T];
        for (let j = 0, k = 0; j < f.ny; j++) for (let i = 0; i < f.nx; i++, k += 3) { const q = m.p(f.gx[i], f.gy[j]); acc.g[k] += q[0]; acc.g[k + 1] += q[1]; acc.g[k + 2] += q[2]; }
        P.x.forEach((x, i) => { if (!m.seen.has(i)) m.p(x, P.y[i]).forEach((v, c) => { acc.o[i][c] += v; }); });
      }
      f.paint((i, j) => { const k = (j * f.nx + i) * 3, a = [acc.g[k], acc.g[k + 1], acc.g[k + 2]]; if (kind === "frf") return a.map(v => v / T); const m = Math.max(...a), e = a.map(v => Math.exp(v - m)), t = sum(e); return e.map(v => v / t); });
      C.replaceChildren(...(kind === "ferns" && T <= 3 ? E[T - 1].cut.map(([v, c]) => v ? s("line", { x1: f.m.l, x2: f.W - f.m.r, y1: f.Y(c), y2: f.Y(c) }) : s("line", { x1: f.X(c), x2: f.X(c), y1: f.m.t, y2: f.H - f.m.b })) : []));
      let bad = 0, n = 0; acc.o.forEach((a, i) => { if (a.some(v => v !== 0)) { n++; if (a.indexOf(Math.max(...a)) !== P.c[i]) bad++; } }); read(T, n ? bad + " of " + n : "none yet");
    }
    const c = bar(host), steps = [1, 2, 3, 5, 10, 20, 50, 100, 200];
    const sl = slider(c, kind === "frf" ? "Trees" : "Ferns", { min: 0, max: steps.length - 1, value: 0, show: v => steps[v] }, v => { T = steps[v]; draw(); });
    if (kind === "ferns") slider(c, tx("Questions per fern", "Tests per fern, D ="), { min: 1, max: 6, value: depth }, v => { depth = v; train(); });
    choose(c, "Species to add", d.lv.map((t, i) => [i, "Add " + t]), 0, v => { brush = v; });
    button(c, tx("Start over", "Reset"), () => { P.x = d.x.slice(); P.y = d.y.slice(); P.c = d.c.slice(); sl.set(0); T = 1; train(); });
    f.svg.style.cursor = "crosshair";
    f.svg.addEventListener("click", e => { const [a, b] = f.at(e); if (a < f.m.l || a > f.W - f.m.r || b < f.m.t || b > f.H - f.m.b) return; P.x.push(f.ix(a)); P.y.push(f.iy(b)); P.c.push(brush); train(); });
    speciesKey(host, d.lv); train();
  }
  WIDGETS.frf = (host, d) => ensemble(host, d, "frf");
  WIDGETS.ferns = (host, d) => ensemble(host, d, "ferns");

  WIDGETS.lda = function (host) {
    const u = rng(21), n = 45, S = [[1.25, 0.55, 0.45], [0.75, -0.3, 0.9], [0.5, 0.1, 0.5]], z = range(3).map(() => range(n).map(() => [u.normal(), u.normal()]));
    const start = [[-2.6, -1], [2.4, -1.2], [0.2, 2.4]]; let M = start.map(v => v.slice()), m = "lda";
    const f = classMap(host, { x: [-7, 7], y: [-4.6, 5], xt: [], yt: [], m: { l: 14, b: 14 }, label: "Three groups of points. Drag a centre and the boundary follows." });
    const E = f.layer("rr-ell"), D = f.layer(), hs = M.map((_, k) => { const g = s("circle", { r: 11, class: "rr-handle " + SP[k], "aria-label": "Centre of group " + "ABC"[k] }); f.g.append(g); const mv = (a, b) => { M[k] = [clamp(a, -6, 6), clamp(b, -3.8, 4.2)]; draw(); }; draggable(f, g, mv, (a, b) => mv(M[k][0] + a * 0.2, M[k][1] + b * 0.2)); return g; });
    const read = readout(host, [tx("points on the wrong side", "training misclassifications")]);
    function draw() {
      const X = z.map((q, k) => q.map(([a, b]) => [M[k][0] + S[k][0] * a, M[k][1] + S[k][1] * a + S[k][2] * b]));
      const mu = X.map(q => [mean(q.map(v => v[0])), mean(q.map(v => v[1]))]);
      const cov = X.map((q, k) => { const c = (i, j) => sum(q.map(v => (v[i] - mu[k][i]) * (v[j] - mu[k][j]))) / (n - 1); return [c(0, 0), c(0, 1), c(1, 1)]; });
      const pool = [0, 1, 2].map(i => mean(cov.map(c => c[i]))), use = cov.map(c => m === "lda" ? pool : c);
      const score = (x, y) => { const g = mu.map((v, k) => { const [a, b, c] = use[k], det = a * c - b * b, p = x - v[0], q = y - v[1]; return -0.5 * Math.log(det) - 0.5 * (c * p * p - 2 * b * p * q + a * q * q) / det; }), t = Math.max(...g), e = g.map(v => Math.exp(v - t)), w = sum(e); return e.map(v => v / w); };
      f.paint((i, j) => score(f.gx[i], f.gy[j]));
      E.replaceChildren(...mu.map((v, k) => { const [a, b, c] = use[k], l = Math.sqrt(a), q = b / l, r = Math.sqrt(c - q * q); return s("path", { class: SP[k], d: f.path(range(61).map(i => v[0] + 2 * l * Math.cos(i * Math.PI / 30)), range(61).map(i => v[1] + 2 * (q * Math.cos(i * Math.PI / 30) + r * Math.sin(i * Math.PI / 30)))) }); }));
      D.replaceChildren(...[].concat(...X.map((q, k) => q.map(v => s("circle", { cx: f.X(v[0]), cy: f.Y(v[1]), r: 3.5, class: "rr-pt " + SP[k] })))));
      hs.forEach((g, k) => { g.setAttribute("cx", f.X(M[k][0])); g.setAttribute("cy", f.Y(M[k][1])); });
      let bad = 0; X.forEach((q, k) => q.forEach(v => { const p = score(v[0], v[1]); if (p.indexOf(Math.max(...p)) !== k) bad++; })); read(bad + " of " + 3 * n);
    }
    const c = bar(host);
    choose(c, "Method", [["lda", tx("lda(): one shared shape", "lda(): pooled covariance")], ["qda", tx("qda(): a shape each", "qda(): class covariances")]], m, v => { m = v; draw(); });
    button(c, tx("Start over", "Reset"), () => { M = start.map(v => v.slice()); draw(); });
    legend(host, [["rr-c1", tx("group A", "class A")], ["rr-c2", tx("group B", "class B")], ["rr-c3", tx("group C (simulated data)", "class C (simulated data)")]]); draw();
  };

  // blend the learners by hand; d.A holds mean products of their residuals
  WIDGETS.meep = function (host, d) {
    const k = d.names.length; let w = Array(k).fill(50);
    const err = v => { const t = sum(v); if (!t) return NaN; const q = v.map(a => a / t); return Math.sqrt(sum(q.map((a, i) => sum(q.map((b, j) => a * b * d.A[i][j]))))); };
    const best = err(d.w), one = d.names.map((_, i) => Math.sqrt(d.A[i][i])), box = h("div", { class: "rr-mix" }); host.append(box);
    const bars = d.names.map((nm, i) => { const sh = h("i"), v = h("b"); const sl = slider(box, nm, { min: 0, max: 100, value: 50, show: () => "" }, a => { w[i] = a; draw(); }); box.lastChild.append(h("span", { class: "rr-mixbar" }, sh), h("small", {}, "weight ", v, ", alone " + fmt(one[i], 4))); return { sh, v, sl }; });
    const read = readout(host, tx(["error of your blend", "error of the stack in meep()", "error of the best single learner"], ["out-of-fold error, your weights", "out-of-fold error, stacked weights", "out-of-fold error, best single learner"])), say = note(host);
    function draw() {
      const t = sum(w) || 1; bars.forEach((b, i) => { b.sh.style.width = 100 * w[i] / t + "%"; b.v.textContent = pct(w[i] / t); });
      const e = err(w); read(isNaN(e) ? "\u2013" : fmt(e, 4), fmt(best, 4), fmt(Math.min(...one), 4));
      say(isNaN(e) ? tx("Give at least one learner some weight.", "At least one weight must be positive.") : e < best - 5e-5 ? tx("You beat the stack on these rows.", "Below the stacked weights on these rows.") : e < best + 5e-5 ? tx("Level with the stack.", "Equal to the stacked weights.") : e < Math.min(...one) ? tx("Your blend already beats every learner on its own.", "Below the best single learner.") : tx("Not there yet: the best single learner is ahead of this blend.", "Above the best single learner."));
    }
    const c = bar(host); const set = v => { w = v.slice(); bars.forEach((b, i) => b.sl.set(w[i])); draw(); };
    button(c, "Equal weights", () => set(Array(k).fill(50))); button(c, tx("Use the weights of meep()", "Use the stacked weights"), () => { const m = Math.max(...d.w); set(d.w.map(v => 100 * v / m)); }); draw();
  };

  // ---- overview ------------------------------------------------------------
  WIDGETS.curves = function (host, d) {
    const f = frame(host, { x: [0, 60], y: [-145, 90], xl: d.xl, yl: d.yl, label: "Motorcycle crash data with the fit of each learner." });
    dots(f, f.layer(), d.x, d.y); const a = s("path", { class: "rr-line rr-s2" }), b = s("path", { class: "rr-line rr-s1" }); f.g.append(a, b); const say = note(host);
    const go = k => { a.setAttribute("d", b.getAttribute("d") || ""); b.setAttribute("d", f.path(d.gx, d.fits[k].y)); key(k); say(tx(d.fits[k].note, d.fits[k].note2)); };
    let prev = null; const K = h("div"); const key = k => { K.replaceChildren(); legend(K, prev === null || prev === k ? [["rr-c1", d.fits[k].name]] : [["rr-c1", d.fits[k].name], ["rr-c2", d.fits[prev].name + tx(" (the one before)", " (previous)")]]); prev = k; };
    const c = bar(host); choose(c, "Learner", d.fits.map((q, i) => [i, q.name]), 1, go); host.append(K); go(1); a.setAttribute("d", "");
  };
  WIDGETS.maps = function (host, d) {
    const f = classMap(host, { x: d.xr, y: d.yr, xl: d.xl, yl: d.yl, nx: d.nx, ny: d.ny, label: "Penguins by bill length and depth, with the region each classifier gives to each species." }), D = f.layer(); classDots(f, D, d);
    const say = note(host), go = k => { const m = d.maps[k]; f.paint((i, j) => { const c = +m.z[j * d.nx + i]; return [0, 1, 2].map(q => q === c ? 0.9 : 0.05); }); say(tx(m.note, m.note2)); };
    const c = bar(host); choose(c, "Learner", d.maps.map((q, i) => [i, q.name]), 0, go); speciesKey(host, d.lv); go(0);
  };

  // every dataset a learner was tried on, against the usual package
  WIDGETS.scores = function (host, d) {
    const all = (window.RR_SCORES || {})[d.learner]; if (!all) { host.append(h("p", { text: "The results did not load." })); return; }
    const kinds = [["reg", tx("Predicting numbers", "Regression")], ["cls", tx("Predicting classes", "Classification")]].filter(k => all.rows.some(r => r[4] === k[0])); let kind = kinds[0][0], q = "";
    const c = bar(host); if (kinds.length > 1) choose(c, "Kind of outcome", kinds, kind, v => { kind = v; draw(); });
    const inp = h("input", { type: "search", placeholder: "Find a dataset or package", "aria-label": "Find a dataset or package", class: "rr-find", oninput: () => { q = inp.value.toLowerCase(); draw(); } }); c.append(inp);
    const box = h("div"); host.append(box); const read = readout(host, ["datasets", tx("roadrunner better", "roadrunner lower by over 2%"), tx("about the same", "within 2%"), tx(d.ref + " better", d.ref + " lower by over 2%")]), pick = note(host);
    legend(host, [["rr-c1", "roadrunner has the lower error"], ["rr-c0", "within 2%"], ["rr-c2", d.ref + " has the lower error"]]);
    const side = r => { const a = r[5], b = r[6], t = 0.02 * Math.max(b, 1e-9); return Math.abs(a - b) <= t ? 0 : a < b ? 1 : 2; };
    function draw() {
      box.replaceChildren(); const reg = kind === "reg", R = all.rows.filter(r => r[4] === kind), top = reg ? 1.5 : 1;
      const f = frame(box, { x: [0, top], y: [0, top], xt: reg ? [0, 0.5, 1, 1.5] : [0, 0.25, 0.5, 0.75, 1], yt: reg ? [0, 0.5, 1, 1.5] : [0, 0.25, 0.5, 0.75, 1], xf: reg ? undefined : pct, yf: reg ? undefined : pct, xl: tx("error of ", reg ? "relative error of " : "misclassification rate of ") + d.ref, yl: (reg ? tx("Error of roadrunner (1 = no better than guessing the average; anything over 1.5 sits on the edge)", "roadrunner: root mean squared error relative to predicting the training mean (values above 1.5 are drawn at 1.5)") : tx("Share of cases roadrunner gets wrong", "roadrunner: misclassification rate")), h: clamp(box.clientWidth, 300, 440), label: "Error of roadrunner against " + d.ref + ", one dot per dataset." });
      f.g.append(s("line", { class: "rr-zero", x1: f.X(0), y1: f.Y(0), x2: f.X(top), y2: f.Y(top) }));
      const hit = r => q && (r[0] + " " + r[1]).toLowerCase().includes(q), L = f.layer(), n = [0, 0, 0], px = [];
      R.forEach(r => { const k = side(r); n[k]++; });
      R.slice().sort((a, b) => hit(a) - hit(b)).forEach(r => { const x = f.X(Math.min(top, r[6])), y = f.Y(Math.min(top, r[5])), on = hit(r); px.push([x, y, r]); L.append(s("circle", { cx: x, cy: y, r: on ? 6 : 3.2, class: "rr-pt " + ["rr-c0", "rr-c1", "rr-c2"][side(r)] + (q && !on ? " rr-dim" : "") })); });
      const ring = s("circle", { r: 7, class: "rr-ring", visibility: "hidden" }); f.g.append(ring);
      const v = e => reg ? fmt(e) : pct(e), near = e => { const [a, b] = f.at(e); let m = null, t = 400; px.forEach(p => { const D = (p[0] - a) ** 2 + (p[1] - b) ** 2; if (D <= t) { t = D; m = p; } }); return m; };
      const show = e => { const m = near(e); if (!m) { hideTip(); ring.setAttribute("visibility", "hidden"); return; } add(ring, { cx: m[0], cy: m[1], visibility: "visible" }); const r = m[2]; showTip(e, [h("b", { text: r[0] }), h("div", { text: r[1] + " \u00b7 " + r[2].toLocaleString("en-US") + " rows, " + r[3].toLocaleString("en-US") + " columns" }), h("div", { text: "roadrunner " + v(r[5]) + " \u00b7 " + d.ref + " " + v(r[6]) })]); };
      f.svg.addEventListener("pointermove", show); f.svg.addEventListener("click", show); f.svg.addEventListener("pointerleave", () => { hideTip(); ring.setAttribute("visibility", "hidden"); });
      const N = R.length; read(N.toLocaleString("en-US"), pct(n[1] / N), pct(n[0] / N), pct(n[2] / N));
      const m = R.filter(hit); pick(q ? m.length + (m.length === 1 ? " match" : " matches") + (m.length ? ": " + m.slice(0, 4).map(r => r[0] + " " + v(r[5]) + " vs " + v(r[6])).join("; ") + (m.length > 4 ? "; \u2026" : "") : "") : "");
    }
    draw();
  };

  // fifty-odd datasets, one from each field, every learner
  const FULL = {
    ols: "ordinary least squares", logreg: "logistic regression", ridge: "ridge regression", lasso: "least absolute shrinkage and selection operator", enet: "elastic net",
    ares: "multivariate adaptive regression splines", krls: "kernel regularized least squares", bgam: "boosted generalised additive model", hal: "highly adaptive lasso",
    cart: "classification tree", frf: "random forest", survival_frf: "random survival forest", boosted_trees: "gradient-boosted symmetric trees", bart: "Bayesian additive regression trees",
    svm: "support vector machine", mlp: "multilayer perceptron", ferns: "random ferns", lda: "linear discriminant analysis", qda: "quadratic discriminant analysis", plda: "penalised linear discriminant analysis", meep: "stacked ensemble"
  };
  WIDGETS.fields = function (host, d) {
    const c = bar(host), sel = h("select", { "aria-label": "Field", class: "rr-find", onchange: () => draw(+sel.value) }); d.sets.forEach((q, i) => sel.append(h("option", { value: i, text: q.field })));
    button(c, "\u2039 Previous", () => step(-1)); c.append(sel); button(c, "Next \u203a", () => step(1)); button(c, tx("Surprise me", "Random field"), () => step(1 + Math.floor(Math.random() * (d.sets.length - 1))));
    const step = a => { sel.value = (+sel.value + a + d.sets.length) % d.sets.length; draw(+sel.value); };
    const ask = h("p", { class: "rr-ask" }); host.append(ask); const info = note(host), box = h("div", { class: "rr-rank" }), foot = note(host); host.insertBefore(box, host.lastChild);
    function draw(i) {
      const q = d.sets[i], surv = q.kind === "surv", cls = q.kind === "cls", top = surv ? 1 : Math.max(1.05 * (cls ? q.null : 1), ...q.r.map(r => Math.min(r[1], 1.6)));
      ask.textContent = tx("Predict ", "Response: ") + q.question + "."; info(q.src + " \u00b7 " + q.n.toLocaleString("en-US") + " rows, " + q.p.toLocaleString("en-US") + " columns" + tx(cls ? " \u00b7 share of cases wrong" : surv ? " \u00b7 how often it orders two people correctly" : " \u00b7 error, where 1 is guessing the average",
        cls ? " \u00b7 misclassification rate" : surv ? " \u00b7 concordance index" : " \u00b7 root mean squared error relative to predicting the training mean"));
      box.replaceChildren(...q.r.map((r, j) => h("div", { class: "rr-row" + (j ? "" : " rr-first") }, h("a", { href: r[2], text: r[0] }, ...(isTech() ? [h("small", { text: FULL[r[0].slice(0, -2)] || "" })] : [])), h("span", { class: "rr-track" }, h("i", { style: "width:" + 100 * Math.min(r[1], top) / top + "%" }), surv ? "" : h("u", { style: "left:" + 100 * (cls ? q.null : 1) / top + "%" })), h("b", { text: surv && isTech() ? fmt(r[1], 3) : cls || surv ? fmt(100 * r[1], 1) + "%" : fmt(r[1]) }))));
      foot(tx(surv ? "50% is a coin toss. Higher is better." : "Shorter is better. The thin line marks guessing the " + (cls ? "most common class" : "average") + " every time.",
        surv ? "0.5 corresponds to random ordering; higher is better." : "Lower is better. The thin line marks " + (cls ? "the majority-class rule." : "the training mean.")));
    }
    const k = Math.max(0, d.sets.findIndex(q => q.id === d.first)); sel.value = k; draw(k);
  };

  // tuned against default settings, every learner and dataset, and a replay of each search
  WIDGETS.tuning = function (host, d) {
    const R = window.RR_TUNING; if (!R) { host.append(h("p", { text: "The results did not load." })); return; }
    R.forEach(r => { r.r = Math.max(r.got, 1e-4) / Math.max(r.def, 1e-4); });
    const names = [...new Set(R.map(r => r.l))], cls = r => r.r < 0.95 ? "rr-c1" : r.r > 1.05 ? "rr-c2" : "rr-c0", small = (host.clientWidth || 680) < 460;
    const change = q => { const p = Math.round(100 * (q - 1)); return p === 0 ? "no change" : p <= -100 ? "over 99% lower" : Math.abs(p) + "% " + (p < 0 ? "lower" : "higher"); };
    const num = v => v === null || v === undefined ? "\u2013" : typeof v !== "number" ? String(v) : Math.abs(v) >= 1000 ? Math.round(v).toLocaleString("en-US") : String(+v.toPrecision(3)).replace("-", "\u2212");
    const lo = Math.log(0.25), hi = Math.log(2), rowH = small ? 34 : 38, lab = { 0.25: "\u221275%", 0.5: "\u221250%", 0.75: "\u221225%", 1: tx("same", "0%"), 1.5: "+50%", 2: "+100%" };
    const f = frame(host, { x: [lo - 0.07, hi + 0.07], y: [names.length - 0.5, -0.5], xt: (small ? [0.25, 0.5, 1, 2] : [0.25, 0.5, 0.75, 1, 1.5, 2]).map(Math.log), xf: v => lab[+Math.exp(v).toFixed(2)], yt: names.map((_, i) => i), yf: i => names[i] + "()",
      xl: tx("change in error on new rows, tuned against defaults", "change in held-out loss, tuned relative to default"), h: rowH * names.length + 62, m: { l: small ? 108 : 122, r: 16, t: 6 }, label: "Change in error from tuning, one dot per learner and dataset." });
    f.g.append(s("line", { class: "rr-zero", x1: f.X(0), x2: f.X(0), y1: f.m.t, y2: f.H - f.m.b }));
    const L = f.layer(), step = small ? 3.6 : 4.4, px = [];
    names.forEach((n, k) => {
      const put = [];
      R.filter(r => r.l === n).sort((a, b) => a.r - b.r).forEach(r => {
        const x = f.X(clamp(Math.log(r.r), lo, hi)); let y = 0;
        for (let j = 0; j < 8; j++) { y = (j % 2 ? 1 : -1) * Math.ceil(j / 2) * step; if (!put.some(p => Math.hypot(p[0] - x, p[1] - y) < 2 * step - 1)) break; }
        put.push([x, y]); px.push([x, f.Y(k) + y, r]); L.append(s("circle", { cx: x, cy: f.Y(k) + y, r: small ? 3.2 : 4, class: "rr-pt " + cls(r) }));
      });
    });
    const ring = s("circle", { r: 7, class: "rr-ring" }); f.g.append(ring); f.svg.style.cursor = "pointer";
    const near = e => { const [a, b] = f.at(e); let m = null, t = 300; px.forEach(p => { const D = (p[0] - a) ** 2 + (p[1] - b) ** 2; if (D < t) { t = D; m = p; } }); return m && m[2]; };
    f.svg.addEventListener("pointermove", e => { const r = e.pointerType === "mouse" && near(e); if (r) showTip(e, [h("b", { text: r.l + "() on " + r.d }), h("div", { text: tx("error ", "held-out loss ") + change(r.r) })]); else hideTip(); });
    f.svg.addEventListener("pointerleave", hideTip); f.svg.addEventListener("click", e => { const r = near(e); hideTip(); if (r) pick(r); });
    legend(host, [["rr-c1", tx("error fell by more than 5%", "loss lower by over 5%")], ["rr-c0", "within 5%"], ["rr-c2", tx("error rose by more than 5%", "loss higher by over 5%")]]);

    const ti = h("div", { class: "rr-sub" }); host.append(ti); const box = h("div"); host.append(box); const say = note(host);
    const read = readout(host, [tx("error on new rows", "held-out loss, tuned vs default"), tx("rows to learn from", "training rows"), "columns", tx("time for the search", "search time, one thread")]);
    const c = bar(host), A = h("select", { class: "rr-find", "aria-label": "Learner", onchange: () => pick(sorted(A.value)[0]) }), B = h("select", { class: "rr-find", "aria-label": "Dataset", onchange: () => pick(R[+B.value]) });
    names.forEach(n => A.append(h("option", { value: n, text: n + "()" }))); c.append(A, B);
    const sorted = n => R.filter(r => r.l === n).sort((a, b) => Math.abs(Math.log(b.r)) - Math.abs(Math.log(a.r)));
    let cur, draw = () => {}, sl, stop;
    const ctl = h("div"); host.append(ctl);
    const METRIC = { rmse: "root mean squared error", logloss: "log loss", brier: "Brier score", error: "misclassification rate" };
    function pick(r) {
      if (stop) stop(); cur = r; A.value = r.l; B.replaceChildren(...sorted(r.l).map(q => h("option", { value: R.indexOf(q), text: q.d + (q.cls ? " (classes)" : "") + ": " + change(q.r) }))); B.value = R.indexOf(r);
      const p = px.find(q => q[2] === r); add(ring, { cx: p[0], cy: p[1] });
      ti.textContent = tx("The search by " + r.l + "() on " + r.d, "Trials of " + r.l + "() on " + r.d + ", package " + r.pkg); read(change(r.r), r.n.toLocaleString("en-US"), r.p, r.sec < 1 ? "under 1 s" : Math.round(r.sec) + " s");
      const n = r.v.length, ok = r.v.filter(v => v !== null).sort((a, b) => a - b), top = Math.max(r.v[0], ok[Math.floor(0.9 * (ok.length - 1))]), gap = (top - ok[0] || Math.abs(top) * 0.01 || 1) * 0.1, yr = [ok[0] - gap, top + gap];
      box.replaceChildren(); ctl.replaceChildren();
      const g = frame(box, { x: [0, n + 1], y: yr, h: 230, xl: tx("try", "trial"), yl: tx("Error in the search (lower is better)", "Validation " + METRIC[r.m]), label: "Score of every try in the search." }), V = g.layer(), best = s("path", { class: "rr-line rr-s1" }); g.g.insertBefore(best, V);
      draw = k => {
        let b = null, path = ""; const C = [];
        for (let i = 0; i < k; i++) {
          if (r.v[i] === null) continue; const done = r.s[i] === "d", y = g.Y(clamp(r.v[i], ...yr));
          if (done && (b === null || r.v[i] < r.v[b])) b = i;
          if (b !== null) path += path ? "H" + g.X(i + 1) + "V" + g.Y(clamp(r.v[b], ...yr)) : "M" + g.X(i + 1) + " " + g.Y(clamp(r.v[b], ...yr));
          C.push(s("circle", { cx: g.X(i + 1), cy: y, r: i === 0 || (k === n && i === r.b) ? 6 : 4, class: !done ? "rr-pt rr-open" : i === 0 ? "rr-dot" : "rr-pt " + (k === n && i === r.b ? "rr-c1" : "rr-c0") }));
        }
        best.setAttribute("d", path); V.replaceChildren(...C);
        const set = i => Object.keys(r.t).map(z => z + " = " + num(r.t[z][i])).join(", "), i = k - 1;
        say(k === n ? (r.b === 0 ? "The defaults won: " : tx("The winner is try ", "Selected: trial ") + (r.b + 1) + ", ") + set(r.b) + ". " + tx("The defaults were ", "Defaults: ") + set(0) + "."
          : tx("Try ", "Trial ") + k + (i === 0 ? " (defaults)" : "") + ": " + set(i) + (r.s[i] !== "d" ? tx(". Dropped early.", ". Stopped after two or more folds.") : "."));
      };
      const e = bar(ctl); sl = slider(e, tx("Try", "Trial"), { min: 1, max: n, value: n, show: v => v + " of " + n }, v => draw(v));
      stop = player(e, sl, n, v => draw(Math.max(1, v)), 260); draw(n);
    }
    pick(R.find(r => r.l === d.first[0] && r.d === d.first[1]) || R[0]);
    legend(host, [["rr-k0", "defaults"], ["rr-c1", tx("the winner", "selected")], ["rr-c0", tx("other tries (hollow: dropped early)", "other trials (hollow: stopped by racing)")]]);
  };

  const stops = []; // running players, stopped when the figures are drawn again
  function init() {
    stops.splice(0).forEach(f => f()); onTheme.length = 0; hideTip();
    document.querySelectorAll(".rr-widget").forEach(el => {
      const j = el.querySelector("script"), data = j ? JSON.parse(j.textContent) : {}, old = el.querySelector(".rr-body"), host = h("div", { class: "rr-body" });
      if (old) old.replaceWith(host); else el.append(host);
      WIDGETS[el.dataset.widget](host, data);
    });
  }
  document.addEventListener("rr:view", init);
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init); else init();
})();
