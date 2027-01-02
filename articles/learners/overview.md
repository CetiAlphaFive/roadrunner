# Meet the learners

Seventeen ways to learn from data. Each page has something to play with,
a plain explanation, real data, and the papers behind it.

Seventeen estimators with their full names, the function each one fits
and how it is fitted. Every page gives the model, the objective and
algorithm, worked examples on real data, and references.

[**ols()**The straight line with the smallest squared error.Ordinary
least squares, with heteroskedasticity-consistent standard
errors.](https://cetialphafive.github.io/roadrunner/articles/learners/ols.md)
[**logreg()**An S-shaped curve for the chance of yes.Binary logistic
regression by maximum
likelihood.](https://cetialphafive.github.io/roadrunner/articles/learners/logreg.md)
[**ridge(), lasso(), enet()**Linear models that stay calm with many
columns.Ridge regression, the least absolute shrinkage and selection
operator, and the elastic
net.](https://cetialphafive.github.io/roadrunner/articles/learners/enet.md)
[**ares()**A line that bends where the data bend.Multivariate adaptive
regression
splines.](https://cetialphafive.github.io/roadrunner/articles/learners/ares.md)
[**krls()**Smooth surfaces from similarity.Kernel regularized least
squares.](https://cetialphafive.github.io/roadrunner/articles/learners/krls.md)
[**svm()**The widest gap between two groups.Support vector machine, for
classes and
numbers.](https://cetialphafive.github.io/roadrunner/articles/learners/svm.md)
[**mlp()**Simple bends, added up and adjusted.Multilayer perceptron, a
feed-forward neural
network.](https://cetialphafive.github.io/roadrunner/articles/learners/mlp.md)
[**bgam()**One smooth curve per column.Component-wise boosted
generalised additive
model.](https://cetialphafive.github.io/roadrunner/articles/learners/bgam.md)
[**hal()**A budget of up and down, spent where it counts.Highly adaptive
lasso.](https://cetialphafive.github.io/roadrunner/articles/learners/hal.md)
[**cart()**Twenty questions with your data.Classification and regression
trees
(classification).](https://cetialphafive.github.io/roadrunner/articles/learners/cart.md)
[**frf()**Hundreds of trees that vote.Random forest, with quantile and
survival
versions.](https://cetialphafive.github.io/roadrunner/articles/learners/frf.md)
[**boosted_trees()**Small trees that fix each other's
mistakes.Gradient-boosted symmetric decision
trees.](https://cetialphafive.github.io/roadrunner/articles/learners/boosted_trees.md)
[**bart()**Trees that tell you how sure they are.Bayesian additive
regression
trees.](https://cetialphafive.github.io/roadrunner/articles/learners/bart.md)
[**ferns()**Hundreds of random quizzes.Random ferns, a semi-naive Bayes
ensemble.](https://cetialphafive.github.io/roadrunner/articles/learners/ferns.md)
[**lda(), qda()**A cloud for each class.Linear and quadratic
discriminant
analysis.](https://cetialphafive.github.io/roadrunner/articles/learners/lda.md)
[**plda()**Clouds for more columns than rows.Penalised linear
discriminant
analysis.](https://cetialphafive.github.io/roadrunner/articles/learners/plda.md)
[**meep()**A blend of the others.Cross-fitted stacked ensemble (super
learner).](https://cetialphafive.github.io/roadrunner/articles/learners/meep.md)

## Same data, different ideas

A simulated motorcycle crash, used to test helmets. Sensors recorded how
hard the head was thrown back and forth.

Head acceleration after a simulated motorcycle impact (133 observations,
heteroskedastic). Each curve is the fitted conditional mean at default
settings.

Pick a learner. The one you looked at before stays in gold, so you can
compare.

Select an estimator. The previous selection stays in gold for
comparison.

## Three penguins, nine opinions

Each classifier gets the length and depth of a penguin’s bill and must
name the species.

Species given bill length and depth, a three-class problem with two
predictors.

Pick a classifier and look at the corners, where there are no penguins.
That is where they disagree.

Select a classifier. Disagreement is largest where the predictor density
is low, that is, where the model assumptions decide.

## Which one should I use?

| If you want | Start with |
|:---|:---|
| to explain the effect of each column | [`ols()`](https://cetialphafive.github.io/roadrunner/articles/learners/ols.md), [`logreg()`](https://cetialphafive.github.io/roadrunner/articles/learners/logreg.md) |
| a short list of the columns that matter | [`lasso()`](https://cetialphafive.github.io/roadrunner/articles/learners/enet.md), [`plda()`](https://cetialphafive.github.io/roadrunner/articles/learners/plda.md) |
| a model that bends but can be read | [`ares()`](https://cetialphafive.github.io/roadrunner/articles/learners/ares.md), [`bgam()`](https://cetialphafive.github.io/roadrunner/articles/learners/bgam.md) |
| rules to follow by hand | [`cart()`](https://cetialphafive.github.io/roadrunner/articles/learners/cart.md) |
| good accuracy with no fuss | [`frf()`](https://cetialphafive.github.io/roadrunner/articles/learners/frf.md) |
| top accuracy on a bigger table | [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/articles/learners/boosted_trees.md) |
| curved borders between groups | [`svm()`](https://cetialphafive.github.io/roadrunner/articles/learners/svm.md) |
| smooth patterns from many rows | [`mlp()`](https://cetialphafive.github.io/roadrunner/articles/learners/mlp.md) |
| to know how sure the model is | [`bart()`](https://cetialphafive.github.io/roadrunner/articles/learners/bart.md) |
| the most from a small dataset | [`krls()`](https://cetialphafive.github.io/roadrunner/articles/learners/krls.md), [`hal()`](https://cetialphafive.github.io/roadrunner/articles/learners/hal.md) |
| not to choose | [`meep()`](https://cetialphafive.github.io/roadrunner/articles/learners/meep.md) |

| Estimator | Form of the fit | Estimated by |
|:---|:---|:---|
| [Ordinary least squares](https://cetialphafive.github.io/roadrunner/articles/learners/ols.md) | x^\top \beta | least squares |
| [Logistic regression](https://cetialphafive.github.io/roadrunner/articles/learners/logreg.md) | \operatorname{logit}^{-1}(x^\top \beta) | maximum likelihood |
| [Ridge, lasso, elastic net](https://cetialphafive.github.io/roadrunner/articles/learners/enet.md) | x^\top \beta | loss plus \lambda \[\alpha \lVert \beta \rVert_1 + \frac{1-\alpha}{2} \lVert \beta \rVert_2^2\] |
| [Multivariate adaptive regression splines](https://cetialphafive.github.io/roadrunner/articles/learners/ares.md) | \sum_m \beta_m \prod_k \[\pm(x\_{v\_{km}} - t\_{km})\]\_+ | greedy search, generalised cross-validation |
| [Kernel regularized least squares](https://cetialphafive.github.io/roadrunner/articles/learners/krls.md) | \sum_i c_i\\ k(x, x_i) | squared error plus \lambda\\ c^\top K c |
| [Support vector machine](https://cetialphafive.github.io/roadrunner/articles/learners/svm.md) | \sum_i \alpha_i y_i\\ k(x, x_i) + b | hinge loss plus \frac12 \lVert w \rVert^2, by its dual |
| [Multilayer perceptron](https://cetialphafive.github.io/roadrunner/articles/learners/mlp.md) | W_2\\ \sigma(W_1 x + b_1) + b_2 | loss plus \frac{\alpha}{2} \lVert W \rVert_F^2, by L-BFGS |
| [Boosted generalised additive model](https://cetialphafive.github.io/roadrunner/articles/learners/bgam.md) | \sum_j f_j(x_j) | component-wise gradient boosting |
| [Highly adaptive lasso](https://cetialphafive.github.io/roadrunner/articles/learners/hal.md) | \sum\_{s,u} \beta\_{s,u}\\ \phi\_{s,u}(x) | squared error plus \lambda \lVert \beta \rVert_1 |
| [Classification tree](https://cetialphafive.github.io/roadrunner/articles/learners/cart.md) | \sum\_\ell \hat p\_\ell\\ \mathbf{1}\\x \in R\_\ell\\ | recursive partitioning, cost-complexity pruning |
| [Random forest](https://cetialphafive.github.io/roadrunner/articles/learners/frf.md) | \frac1B \sum_b T_b(x) | bootstrap aggregation |
| [Gradient-boosted symmetric trees](https://cetialphafive.github.io/roadrunner/articles/learners/boosted_trees.md) | \eta \sum_m h_m(x) | Newton boosting |
| [Bayesian additive regression trees](https://cetialphafive.github.io/roadrunner/articles/learners/bart.md) | \sum_j g(x; T_j, M_j) | Markov chain Monte Carlo |
| [Random ferns](https://cetialphafive.github.io/roadrunner/articles/learners/ferns.md) | \frac1K \sum_k S_k(\ell_k(x), c) | counts on random tests |
| [Discriminant analysis](https://cetialphafive.github.io/roadrunner/articles/learners/lda.md) | \log \pi_g + \log \mathcal{N}(x; \mu_g, \Sigma_g) | sample moments |
| [Penalised discriminant analysis](https://cetialphafive.github.io/roadrunner/articles/learners/plda.md) | \beta^\top x, sparse | penalised Fisher criterion |
| [Stacked ensemble](https://cetialphafive.github.io/roadrunner/articles/learners/meep.md) | \sum_j w_j \hat f_j(x) | non-negative least squares, out of fold |

For inference on coefficients, use least squares or logistic regression;
for posterior intervals, Bayesian additive regression trees; for
conditional quantiles and censored outcomes, [`quantile_frf()` and
`survival_frf()`](https://cetialphafive.github.io/roadrunner/articles/learners/frf.md).
Among the flexible learners, let cross-validation decide, or combine
them by stacking.

No learner wins everywhere. See for yourself in [56 datasets from 56
fields](https://cetialphafive.github.io/roadrunner/articles/learners/fields.md).

Out-of-sample errors for every learner are in the [benchmark on 56
datasets](https://cetialphafive.github.io/roadrunner/articles/learners/fields.md).
