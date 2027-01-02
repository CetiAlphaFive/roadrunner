/* The "Technical" switch. Pages hold both versions of the text: class "plain"
   and class "tech"; extra.css hides one of them. Headings carry the technical
   wording in data-tech, the lede carries the technical title. It is on
   unless the reader turns it off; the choice is kept from page to page, and a
   link ending in ?view=plain or ?view=technical opens that version. */
(function () {
  "use strict";
  const root = document.documentElement, KEY = "rr-view";
  const load = () => { try { return localStorage.getItem(KEY); } catch (e) { return null; } };
  const save = v => { try { localStorage.setItem(KEY, v); } catch (e) { /* private window */ } };
  const asked = new URLSearchParams(location.search).get("view");
  const isTech = () => root.dataset.rrView === "technical";
  root.dataset.rrView = (asked || load()) === "plain" ? "plain" : "technical";
  if (asked) save(root.dataset.rrView);

  // menu entry, title and one-line description of every page, in full
  const NAMES = {
    overview: ["All learners, formally", "The learners", "Estimators, definitions and how to choose among them."],
    fields: [null, "Benchmark on 56 datasets", "Out-of-sample error of every learner on one dataset from each of 56 fields."],
    tuning: [null, "Hyperparameter tuning: rr_tune()", "Bayesian optimisation of the settings, and held-out results on 60 datasets."],
    development: [null, "Development and verification", "Reference sources, formal verification, stress tests and limitations."],
    ols: ["ols(): ordinary least squares", "Ordinary least squares: ols()", "Linear projection with classical and heteroskedasticity-consistent standard errors."],
    logreg: ["logreg(): binary logistic regression", "Binary logistic regression: logreg()", "Bernoulli maximum likelihood with a logit link, by Fisher scoring."],
    enet: ["ridge(), lasso(), enet(): penalised regression", "Ridge, lasso and elastic-net regression: ridge(), lasso(), enet()", "Least squares and generalised linear models under L1 and L2 penalties."],
    ares: ["ares(): multivariate adaptive regression splines", "Multivariate adaptive regression splines: ares()", "Adaptive hinge-function bases, pruned by generalised cross-validation."],
    krls: ["krls(): kernel regularized least squares", "Kernel regularized least squares: krls()", "Regression in a Gaussian reproducing kernel Hilbert space, with marginal effects."],
    svm: ["svm(): support vector machine", "Support vector machine: svm()", "Maximum-margin classification and epsilon-insensitive regression with kernels."],
    mlp: ["mlp(): multilayer perceptron", "Multilayer perceptron: mlp()", "A feed-forward neural network with a weight penalty, trained by L-BFGS or Adam."],
    bgam: ["bgam(): boosted generalised additive model", "Component-wise boosted generalised additive model: bgam()", "Gradient boosting with one penalised B-spline base-learner per predictor."],
    hal: ["hal(): highly adaptive lasso", "Highly adaptive lasso: hal()", "L1-penalised regression on a data-adaptive tensor-product spline basis."],
    cart: ["cart(): classification tree (CART)", "Classification tree (CART): cart()", "Recursive partitioning by the Gini index with cost-complexity pruning."],
    frf: ["frf(): random forest", "Random forest: frf()", "Bootstrap-aggregated randomised trees; quantile and survival forests."],
    boosted_trees: ["boosted_trees(): gradient-boosted symmetric trees", "Gradient-boosted symmetric decision trees: boosted_trees()", "Newton boosting of oblivious trees with ordered target statistics."],
    bart: ["bart(): Bayesian additive regression trees", "Bayesian additive regression trees: bart()", "A sum-of-trees model with regularising priors, fitted by Markov chain Monte Carlo."],
    ferns: ["ferns(): random ferns", "Random ferns: ferns()", "An ensemble of semi-naive Bayes classifiers on random binary tests."],
    lda: ["lda(), qda(): linear and quadratic discriminant analysis", "Linear and quadratic discriminant analysis: lda(), qda()", "Gaussian class-conditional densities with a common or class-specific covariance."],
    plda: ["plda(): penalised linear discriminant analysis", "Penalised linear discriminant analysis: plda()", "Fisher's criterion with a diagonal within-class covariance and an L1 or fused penalty."],
    meep: ["meep(): cross-fitted stacked ensemble", "Cross-fitted stacked ensemble: meep()", "Super learning by non-negative least squares on out-of-fold predictions."]
  };
  const page = href => { const m = /learners\/([a-z_]+)\.html/.exec(href || ""); return m && Object.prototype.hasOwnProperty.call(NAMES, m[1]) ? m[1] : null; };

  const swaps = []; // [text node, plain, technical]
  const swap = (el, tech) => {
    const t = el && [...el.childNodes].find(n => n.nodeType === 3 && n.data.trim());
    if (t && tech) swaps.push([t, t.data, tech]);
  };
  let button;
  function apply() {
    const on = isTech();
    swaps.forEach(([t, a, b]) => { t.data = on ? b : a; });
    button.setAttribute("aria-checked", on);
  }
  // keep what the reader is looking at in place while the text above it changes
  function toggle() {
    const marks = [...document.querySelectorAll("main h1, main h2, main .rr-widget")].filter(e => e.getClientRects().length);
    const el = marks.filter(e => e.getBoundingClientRect().top < innerHeight / 2).pop(), y = el && el.getBoundingClientRect().top;
    root.dataset.rrView = isTech() ? "plain" : "technical"; save(root.dataset.rrView); apply();
    document.dispatchEvent(new Event("rr:view"));
    if (el && scrollY > 0) scrollBy({ top: el.getBoundingClientRect().top - y, behavior: "instant" });
  }

  function init() {
    const bar = document.querySelector(".navbar > .container"), menu = document.getElementById("navbar"); if (!bar) return;
    button = document.createElement("button");
    Object.assign(button, { type: "button", className: "rr-tech", title: "Full names, formulas and formal definitions" });
    button.setAttribute("role", "switch"); button.append("Technical", document.createElement("i"));
    button.addEventListener("click", toggle); bar.insertBefore(button, bar.querySelector(".navbar-toggler") || menu);
    document.querySelectorAll(".navbar .dropdown-item").forEach(a => { const k = page(a.getAttribute("href")); if (k) swap(a, NAMES[k][0]); });
    document.querySelectorAll(".template-article-index main dt a").forEach(a => {
      const k = page(a.getAttribute("href")); if (!k) return;
      swap(a, NAMES[k][1]); const d = a.closest("dt").nextElementSibling; if (d) swap(d.querySelector("p") || d, NAMES[k][2]);
    });
    if (document.querySelector("main .rr-lede")) {
      const k = page("learners/" + location.pathname.split("/").pop()); if (k) { swap(document.querySelector("main h1"), NAMES[k][1]); swap(document.querySelector("title"), NAMES[k][1] + " \u2022 roadrunner"); }
    }
    document.querySelectorAll("main [data-tech]").forEach(s => {
      const t = s.dataset.tech, hd = s.matches("h2, h3") ? s : s.querySelector("h2, h3"); if (!hd) return;
      swap(hd, t); swap(document.querySelector(`#toc a[href="#${CSS.escape(hd.id || s.id)}"]`), t);
    });
    apply();
  }
  // after pkgdown.js has built the table of contents
  document.addEventListener("DOMContentLoaded", () => setTimeout(init, 0));
})();
