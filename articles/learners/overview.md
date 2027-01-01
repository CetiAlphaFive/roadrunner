# Meet the learners

Fifteen ways to learn from data. Each page has something to play with, a
plain explanation, real data, and the papers behind it.

[**ols()**The straight line with the smallest squared
error.](https://cetialphafive.github.io/roadrunner/articles/learners/ols.md)
[**logreg()**An S-shaped curve for the chance of
yes.](https://cetialphafive.github.io/roadrunner/articles/learners/logreg.md)
[**ridge(), lasso(), enet()**Linear models that stay calm with many
columns.](https://cetialphafive.github.io/roadrunner/articles/learners/enet.md)
[**ares()**A line that bends where the data
bend.](https://cetialphafive.github.io/roadrunner/articles/learners/ares.md)
[**krls()**Smooth surfaces from
similarity.](https://cetialphafive.github.io/roadrunner/articles/learners/krls.md)
[**bgam()**One smooth curve per
column.](https://cetialphafive.github.io/roadrunner/articles/learners/bgam.md)
[**hal()**A budget of up and down, spent where it
counts.](https://cetialphafive.github.io/roadrunner/articles/learners/hal.md)
[**cart()**Twenty questions with your
data.](https://cetialphafive.github.io/roadrunner/articles/learners/cart.md)
[**frf()**Hundreds of trees that
vote.](https://cetialphafive.github.io/roadrunner/articles/learners/frf.md)
[**boosted_trees()**Small trees that fix each other's
mistakes.](https://cetialphafive.github.io/roadrunner/articles/learners/boosted_trees.md)
[**bart()**Trees that tell you how sure they
are.](https://cetialphafive.github.io/roadrunner/articles/learners/bart.md)
[**ferns()**Hundreds of random
quizzes.](https://cetialphafive.github.io/roadrunner/articles/learners/ferns.md)
[**lda(), qda()**A cloud for each
class.](https://cetialphafive.github.io/roadrunner/articles/learners/lda.md)
[**plda()**Clouds for more columns than
rows.](https://cetialphafive.github.io/roadrunner/articles/learners/plda.md)
[**meep()**A blend of the
others.](https://cetialphafive.github.io/roadrunner/articles/learners/meep.md)

## Same data, different ideas

A simulated motorcycle crash, used to test helmets. Sensors recorded how
hard the head was thrown back and forth.

Pick a learner. The one you looked at before stays in gold, so you can
compare.

## Three penguins, seven opinions

Each classifier gets the length and depth of a penguin’s bill and must
name the species.

Pick a classifier and look at the corners, where there are no penguins.
That is where they disagree.

## Which one should I use?

| If you want | Start with |
|:---|:---|
| to explain the effect of each column | [`ols()`](https://cetialphafive.github.io/roadrunner/articles/learners/ols.md), [`logreg()`](https://cetialphafive.github.io/roadrunner/articles/learners/logreg.md) |
| a short list of the columns that matter | [`lasso()`](https://cetialphafive.github.io/roadrunner/articles/learners/enet.md), [`plda()`](https://cetialphafive.github.io/roadrunner/articles/learners/plda.md) |
| a model that bends but can be read | [`ares()`](https://cetialphafive.github.io/roadrunner/articles/learners/ares.md), [`bgam()`](https://cetialphafive.github.io/roadrunner/articles/learners/bgam.md) |
| rules to follow by hand | [`cart()`](https://cetialphafive.github.io/roadrunner/articles/learners/cart.md) |
| good accuracy with no fuss | [`frf()`](https://cetialphafive.github.io/roadrunner/articles/learners/frf.md) |
| top accuracy on a bigger table | [`boosted_trees()`](https://cetialphafive.github.io/roadrunner/articles/learners/boosted_trees.md) |
| to know how sure the model is | [`bart()`](https://cetialphafive.github.io/roadrunner/articles/learners/bart.md) |
| the most from a small dataset | [`krls()`](https://cetialphafive.github.io/roadrunner/articles/learners/krls.md), [`hal()`](https://cetialphafive.github.io/roadrunner/articles/learners/hal.md) |
| not to choose | [`meep()`](https://cetialphafive.github.io/roadrunner/articles/learners/meep.md) |

No learner wins everywhere. See for yourself in [56 datasets from 56
fields](https://cetialphafive.github.io/roadrunner/articles/learners/fields.md).
