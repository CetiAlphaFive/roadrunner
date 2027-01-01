import RR.Prelude

/-!
# Feed-forward networks: the forward pass, back-propagation and symmetries

`mlp()` fits a fully connected feed-forward network. A network with inputs
`Fin m`, hidden layers of widths `hs` and outputs `Fin n` is a value of
`Net K n m hs`: a list of layers, each a weight matrix `W j k` (from input `k`
to unit `j`) and a bias vector. Everything in this file is algebra over a
commutative ring (or field) `K`, so it holds for the real numbers and can be
run exactly on the rationals.

* `eval σ N a`: the output (before the output transformation) for the input
  `a`, with hidden activation `σ`.
* `back σ σ' N a δ`: what the code computes in its backward pass for one row,
  given the derivative `δ` of the loss with respect to the output: a network
  of the same shape holding the derivative with respect to every weight and
  bias, and the derivative with respect to the input.
* `tan σ σ' N D a da`: the forward-mode derivative of the output when the
  parameters move in direction `D` and the input in direction `da`.
* `adjoint`: back-propagation is the transpose of the forward-mode derivative,
  `⟨back, D⟩ + ⟨back_input, da⟩ = ⟨δ, tan⟩`. `RR/Mlp/Deriv.lean` proves that
  `tan` is the derivative; together they say that the backward pass returns
  the gradient.
* `grad`: the gradient of the whole objective as the code accumulates it, and
  `dot_grad`: its inner product with any direction.
* Symmetries: an affine change of the inputs (standardisation) and of the
  outputs is a change of the first and last layer (`eval_inAffine`,
  `eval_outAffine`); hidden units can be permuted (`eval_permHidden`) and, for
  an activation with `σ (c x) = c σ x`, rescaled (`eval_rescale`); with the
  identity activation the network is one affine map (`eval_identity`).
-/

set_option linter.unusedSectionVars false
set_option linter.unusedVariables false

namespace RR.Mlp

open Finset

universe u

/-- One layer: weight `W j k` from input `k` to unit `j`, and the biases. -/
structure Layer (K : Type u) (m h : ℕ) where
  W : Fin h → Fin m → K
  b : Fin h → K

/-- A network with `m` inputs, hidden layers of widths `hs`, and `n` outputs. -/
inductive Net (K : Type u) (n : ℕ) : ℕ → List ℕ → Type u
  | out {m : ℕ} (L : Layer K m n) : Net K n m []
  | cons {m h : ℕ} {hs : List ℕ} (L : Layer K m h) (N : Net K n h hs) : Net K n m (h :: hs)

variable {K : Type u} [CommRing K] {n m h : ℕ} {hs : List ℕ}

namespace Layer

@[ext] theorem ext' {L M : Layer K m h} (hW : L.W = M.W) (hb : L.b = M.b) : L = M := by
  cases L; cases M; simp_all

/-- The affine map of a layer: `b j + Σ k, W j k * a k`. -/
def lin (L : Layer K m h) (a : Fin m → K) (j : Fin h) : K := L.b j + ∑ k, L.W j k * a k

/-- Derivative of `lin` when the layer moves in direction `D` and the input in
direction `da`. -/
def dlin (L D : Layer K m h) (a da : Fin m → K) (j : Fin h) : K :=
  D.b j + ∑ k, D.W j k * a k + ∑ k, L.W j k * da k

/-- The gradient of one layer for one row: `d j * a k` for the weights, `d j`
for the biases. -/
def outer (d : Fin h → K) (a : Fin m → K) : Layer K m h := ⟨fun j k => d j * a k, d⟩

/-- The signal passed down to the layer below: `Σ j, d j * W j k`. -/
def pull (L : Layer K m h) (d : Fin h → K) (k : Fin m) : K := ∑ j, d j * L.W j k

/-- Inner product of two layers (weights and biases). -/
def dot (G D : Layer K m h) : K := ∑ j, (G.b j * D.b j + ∑ k, G.W j k * D.W j k)

/-- Inner product of the weights only. -/
def dotW (G D : Layer K m h) : K := ∑ j, ∑ k, G.W j k * D.W j k

/-- `L + t D`. -/
def line (L D : Layer K m h) (t : K) : Layer K m h :=
  ⟨fun j k => L.W j k + t * D.W j k, fun j => L.b j + t * D.b j⟩

def zero : Layer K m h := ⟨fun _ _ => 0, fun _ => 0⟩
def add (L M : Layer K m h) : Layer K m h := ⟨fun j k => L.W j k + M.W j k, fun j => L.b j + M.b j⟩
def scale (c : K) (L : Layer K m h) : Layer K m h := ⟨fun j k => c * L.W j k, fun j => c * L.b j⟩
/-- The layer with its biases set to zero (the part that is penalised). -/
def wpart (L : Layer K m h) : Layer K m h := ⟨L.W, fun _ => 0⟩
def sum {ι : Type*} [Fintype ι] (f : ι → Layer K m h) : Layer K m h :=
  ⟨fun j k => ∑ i, (f i).W j k, fun j => ∑ i, (f i).b j⟩

/-- Input `a` replaced by `s * a + t`: folded into the weights and biases. -/
def inAffine (s t : Fin m → K) (L : Layer K m h) : Layer K m h :=
  ⟨fun j k => L.W j k * s k, fun j => L.b j + ∑ k, L.W j k * t k⟩
/-- Output `z` replaced by `c * z + d`. -/
def outAffine (c d : Fin h → K) (L : Layer K m h) : Layer K m h :=
  ⟨fun j k => c j * L.W j k, fun j => c j * L.b j + d j⟩
def inPerm (e : Equiv.Perm (Fin m)) (L : Layer K m h) : Layer K m h :=
  ⟨fun j k => L.W j (e k), L.b⟩
def outPerm (e : Equiv.Perm (Fin h)) (L : Layer K m h) : Layer K m h :=
  ⟨fun j k => L.W (e j) k, fun j => L.b (e j)⟩
/-- `M` after `L` as one layer. -/
def comp {l : ℕ} (M : Layer K h l) (L : Layer K m h) : Layer K m l :=
  ⟨fun i k => ∑ j, M.W i j * L.W j k, fun i => M.b i + ∑ j, M.W i j * L.b j⟩

theorem adjoint (L D : Layer K m h) (d : Fin h → K) (a da : Fin m → K) :
    (outer d a).dot D + ∑ k, L.pull d k * da k = ∑ j, d j * L.dlin D a da j := by
  have hp : ∑ k, L.pull d k * da k = ∑ j, d j * ∑ k, L.W j k * da k := by
    simp only [pull, Finset.sum_mul, Finset.mul_sum]
    rw [Finset.sum_comm]
    exact Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun k _ => by ring
  rw [hp]
  simp only [dot, outer, dlin]
  rw [← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun j _ => ?_
  simp only [mul_add, Finset.mul_sum]
  congr 2
  exact Finset.sum_congr rfl fun k _ => by ring

@[simp] theorem line_zero (L D : Layer K m h) : L.line D 0 = L := by
  ext <;> simp [line]

theorem dot_line (A G D : Layer K m h) (c : K) : (A.line G c).dot D = A.dot D + c * G.dot D := by
  simp only [dot, line, add_mul, Finset.sum_add_distrib, Finset.mul_sum, mul_add]
  simp only [mul_assoc]
  ring

@[simp] theorem dot_zero (D : Layer K m h) : (zero : Layer K m h).dot D = 0 := by simp [dot, zero]

theorem dot_add (L M D : Layer K m h) : (L.add M).dot D = L.dot D + M.dot D := by
  simp only [dot, add, add_mul, Finset.sum_add_distrib]; ring

theorem dot_scale (c : K) (L D : Layer K m h) : (L.scale c).dot D = c * L.dot D := by
  simp only [dot, scale, Finset.mul_sum, mul_add, mul_assoc]

theorem dot_wpart (L D : Layer K m h) : L.wpart.dot D = L.dotW D := by simp [dot, wpart, dotW]

theorem dot_sum {ι : Type*} [Fintype ι] (f : ι → Layer K m h) (D : Layer K m h) :
    (Layer.sum f).dot D = ∑ i, (f i).dot D := by
  have hr : ∑ i, (f i).dot D
      = ∑ j, ∑ i, ((f i).b j * D.b j + ∑ k, (f i).W j k * D.W j k) := by
    simp only [dot]
    exact Finset.sum_comm
  rw [hr]
  simp only [dot, Layer.sum, Finset.sum_mul]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [Finset.sum_add_distrib]
  congr 1
  exact Finset.sum_comm

theorem lin_inAffine (s t : Fin m → K) (L : Layer K m h) (a : Fin m → K) :
    (L.inAffine s t).lin a = L.lin (fun k => s k * a k + t k) := by
  funext j
  simp only [lin, inAffine, mul_add, Finset.sum_add_distrib]
  have : ∑ k, L.W j k * s k * a k = ∑ k, L.W j k * (s k * a k) :=
    Finset.sum_congr rfl fun k _ => by ring
  rw [this]; ring

theorem lin_outAffine (c d : Fin h → K) (L : Layer K m h) (a : Fin m → K) (j : Fin h) :
    (L.outAffine c d).lin a j = c j * L.lin a j + d j := by
  simp only [lin, outAffine, mul_add, Finset.mul_sum, mul_assoc]; ring

theorem lin_inPerm (e : Equiv.Perm (Fin m)) (L : Layer K m h) (a : Fin m → K) :
    (L.inPerm e).lin (fun k => a (e k)) = L.lin a := by
  funext j
  simp only [lin, inPerm]
  rw [Equiv.sum_comp e (fun k => L.W j k * a k)]

theorem lin_outPerm (e : Equiv.Perm (Fin h)) (L : Layer K m h) (a : Fin m → K) (j : Fin h) :
    (L.outPerm e).lin a j = L.lin a (e j) := rfl

theorem lin_comp {l : ℕ} (M : Layer K h l) (L : Layer K m h) (a : Fin m → K) :
    (M.comp L).lin a = M.lin (L.lin a) := by
  funext i
  simp only [lin, comp, mul_add, Finset.sum_add_distrib, Finset.sum_mul, Finset.mul_sum]
  rw [Finset.sum_comm]
  simp only [mul_assoc]; ring

end Layer

/-! ### The forward pass, its derivative, and the backward pass -/

/-- The output of the network for input `a`; `σ` is the hidden activation. The
output layer is affine: the output transformation (none, logistic, softmax)
belongs to the loss. -/
def eval (σ : K → K) : {m : ℕ} → {hs : List ℕ} → Net K n m hs → (Fin m → K) → Fin n → K
  | _, _, .out L, a => L.lin a
  | _, _, .cons L N, a => eval σ N (fun j => σ (L.lin a j))

/-- Forward-mode derivative of the output: parameters move along `D`, the
input along `da`; `σ'` is the derivative of the activation as a function of
the pre-activation. -/
def tan (σ σ' : K → K) : {m : ℕ} → {hs : List ℕ} → Net K n m hs → Net K n m hs →
    (Fin m → K) → (Fin m → K) → Fin n → K
  | _, _, .out L, .out D, a, da => L.dlin D a da
  | _, _, .cons L N, .cons D E, a, da =>
      tan σ σ' N E (fun j => σ (L.lin a j)) (fun j => σ' (L.lin a j) * L.dlin D a da j)

/-- The backward pass for one row. `δ` is the derivative of the loss with
respect to the output. Returns the derivatives with respect to all weights and
biases (a network of the same shape) and with respect to the input. -/
def back (σ σ' : K → K) : {m : ℕ} → {hs : List ℕ} → Net K n m hs → (Fin m → K) → (Fin n → K) →
    Net K n m hs × (Fin m → K)
  | _, _, .out L, a, δ => (.out (Layer.outer δ a), L.pull δ)
  | _, _, .cons L N, a, δ =>
      let r := back σ σ' N (fun j => σ (L.lin a j)) δ
      let d : Fin _ → K := fun j => r.2 j * σ' (L.lin a j)
      (.cons (Layer.outer d a) r.1, L.pull d)

/-- Inner product of two networks of the same shape. -/
def dot : {m : ℕ} → {hs : List ℕ} → Net K n m hs → Net K n m hs → K
  | _, _, .out G, .out D => G.dot D
  | _, _, .cons G N, .cons D E => G.dot D + dot N E

/-- Inner product of the weights only. -/
def dotW : {m : ℕ} → {hs : List ℕ} → Net K n m hs → Net K n m hs → K
  | _, _, .out G, .out D => G.dotW D
  | _, _, .cons G N, .cons D E => G.dotW D + dotW N E

/-- The sum of all squared weights (biases are not penalised). -/
def sqW (N : Net K n m hs) : K := dotW N N

/-- `N + t D`, entry by entry. -/
def line : {m : ℕ} → {hs : List ℕ} → Net K n m hs → Net K n m hs → K → Net K n m hs
  | _, _, .out L, .out D, t => .out (L.line D t)
  | _, _, .cons L N, .cons D E, t => .cons (L.line D t) (line N E t)

def add : {m : ℕ} → {hs : List ℕ} → Net K n m hs → Net K n m hs → Net K n m hs
  | _, _, .out L, .out D => .out (L.add D)
  | _, _, .cons L N, .cons D E => .cons (L.add D) (add N E)

def scale (c : K) : {m : ℕ} → {hs : List ℕ} → Net K n m hs → Net K n m hs
  | _, _, .out L => .out (L.scale c)
  | _, _, .cons L N => .cons (L.scale c) (scale c N)

/-- The network with its biases set to zero. -/
def wpart : {m : ℕ} → {hs : List ℕ} → Net K n m hs → Net K n m hs
  | _, _, .out L => .out L.wpart
  | _, _, .cons L N => .cons L.wpart (wpart N)

def outLayer : Net K n m [] → Layer K m n
  | .out L => L
def headLayer : Net K n m (h :: hs) → Layer K m h
  | .cons L _ => L
def tailNet : Net K n m (h :: hs) → Net K n h hs
  | .cons _ N => N

/-- The entrywise sum of a family of networks of the same shape. -/
def sumNet {ι : Type*} [Fintype ι] : {hs : List ℕ} → {m : ℕ} → (ι → Net K n m hs) → Net K n m hs
  | [], _, f => .out (Layer.sum fun i => outLayer (f i))
  | _ :: _, _, f => .cons (Layer.sum fun i => headLayer (f i)) (sumNet fun i => tailNet (f i))

/-- The biases of the output layer. -/
def outBias : {m : ℕ} → {hs : List ℕ} → Net K n m hs → Fin n → K
  | _, _, .out L => L.b
  | _, _, .cons _ N => outBias N

/-- **Back-propagation is the transpose of the forward-mode derivative.** -/
theorem adjoint (σ σ' : K → K) (N D : Net K n m hs) (a da : Fin m → K) (δ : Fin n → K) :
    dot (back σ σ' N a δ).1 D + ∑ k, (back σ σ' N a δ).2 k * da k
      = ∑ j, δ j * tan σ σ' N D a da j := by
  induction N with
  | out L =>
    cases D with
    | out D => exact Layer.adjoint L D δ a da
  | cons L N ih =>
    cases D with
    | cons D E =>
      simp only [back, dot, tan]
      rw [← ih E, add_assoc, add_comm (dot _ E), ← add_assoc, Layer.adjoint, add_comm]
      congr 1
      refine Finset.sum_congr rfl fun j _ => by ring

/-- With the input held fixed: `⟨back, D⟩ = ⟨δ, tan⟩`. -/
theorem adjoint_param (σ σ' : K → K) (N D : Net K n m hs) (a : Fin m → K) (δ : Fin n → K) :
    dot (back σ σ' N a δ).1 D = ∑ j, δ j * tan σ σ' N D a 0 j := by
  rw [← adjoint]; simp

@[simp] theorem line_zero (N D : Net K n m hs) : line N D 0 = N := by
  induction N with
  | out L => cases D; simp [line]
  | cons L N ih => cases D; simp [line, ih]

theorem dot_add (A B D : Net K n m hs) : dot (add A B) D = dot A D + dot B D := by
  induction A with
  | out L => cases B; cases D; exact Layer.dot_add _ _ _
  | cons L N ih => cases B; cases D; simp only [add, dot, Layer.dot_add, ih]; ring

theorem dot_scale (c : K) (A D : Net K n m hs) : dot (scale c A) D = c * dot A D := by
  induction A with
  | out L => cases D; exact Layer.dot_scale _ _ _
  | cons L N ih => cases D; simp only [scale, dot, Layer.dot_scale, ih]; ring

theorem dot_wpart (A D : Net K n m hs) : dot (wpart A) D = dotW A D := by
  induction A with
  | out L => cases D; exact Layer.dot_wpart _ _
  | cons L N ih => cases D; simp only [wpart, dot, dotW, Layer.dot_wpart, ih]

theorem dot_sumNet {ι : Type*} [Fintype ι] (f : ι → Net K n m hs) (D : Net K n m hs) :
    dot (sumNet f) D = ∑ i, dot (f i) D := by
  induction D with
  | out D =>
    have : ∀ i, dot (f i) (.out D) = (outLayer (f i)).dot D := fun i => by
      cases f i; rfl
    simp only [sumNet, dot, Layer.dot_sum, this]
  | cons D E ih =>
    have : ∀ i, dot (f i) (.cons D E) = (headLayer (f i)).dot D + dot (tailNet (f i)) E :=
      fun i => by cases f i; rfl
    simp only [sumNet, dot, Layer.dot_sum, this, ih, Finset.sum_add_distrib]

@[simp] theorem outBias_back (σ σ' : K → K) (N : Net K n m hs) (a : Fin m → K) (δ : Fin n → K) :
    outBias (back σ σ' N a δ).1 = δ := by
  induction N with
  | out L => rfl
  | cons L N ih => simp only [back, outBias, ih]

theorem outBias_add (A B : Net K n m hs) (j : Fin n) :
    outBias (add A B) j = outBias A j + outBias B j := by
  induction A with
  | out L => cases B; rfl
  | cons L N ih => cases B; simp only [add, outBias, ih]

theorem outBias_scale (c : K) (A : Net K n m hs) (j : Fin n) :
    outBias (scale c A) j = c * outBias A j := by
  induction A with
  | out L => rfl
  | cons L N ih => simp only [scale, outBias, ih]

@[simp] theorem outBias_wpart (A : Net K n m hs) (j : Fin n) : outBias (wpart A) j = 0 := by
  induction A with
  | out L => rfl
  | cons L N ih => simp only [wpart, outBias, ih]

theorem outBias_sumNet {ι : Type*} [Fintype ι] (f : ι → Net K n m hs) (j : Fin n) :
    outBias (sumNet f) j = ∑ i, outBias (f i) j := by
  induction hs generalizing m with
  | nil =>
    have : ∀ i, outBias (f i) j = (outLayer (f i)).b j := fun i => by cases f i; rfl
    simp only [sumNet, outBias, Layer.sum, this]
  | cons h hs ih =>
    have : ∀ i, outBias (f i) j = outBias (tailNet (f i)) j := fun i => by cases f i; rfl
    simp only [sumNet, outBias, ih, this]

/-! ### The objective and its gradient as the code accumulates them -/

section Objective

variable {F : Type u} [Field F] {ι : Type*} [Fintype ι]

/-- The objective `mlp()` minimises: the weighted mean of the loss `ℓ output y`
over the rows, plus `α / 2` times the sum of the squared weights divided by the
total weight. For a mini-batch, `ι` is the batch. -/
def obj (σ : F → F) (ℓ : (Fin n → F) → (Fin n → F) → F) (α : F) (w : ι → F)
    (x : ι → Fin m → F) (y : ι → Fin n → F) (N : Net F n m hs) : F :=
  (∑ i, w i * ℓ (eval σ N (x i)) (y i) + α / 2 * sqW N) / ∑ i, w i

/-- The gradient the code returns: back-propagate every row with
`δ = dℓ output y`, add them up with the weights, add `α` times the weights of
the network, divide by the total weight. -/
def grad (σ σ' : F → F) (dℓ : (Fin n → F) → (Fin n → F) → Fin n → F) (α : F) (w : ι → F)
    (x : ι → Fin m → F) (y : ι → Fin n → F) (N : Net F n m hs) : Net F n m hs :=
  scale (1 / ∑ i, w i)
    (add (sumNet fun i => scale (w i) (back σ σ' N (x i) (dℓ (eval σ N (x i)) (y i))).1)
      (scale α (wpart N)))

theorem dot_grad (σ σ' : F → F) (dℓ : (Fin n → F) → (Fin n → F) → Fin n → F) (α : F)
    (w : ι → F) (x : ι → Fin m → F) (y : ι → Fin n → F) (N D : Net F n m hs) :
    dot (grad σ σ' dℓ α w x y N) D
      = (∑ i, w i * ∑ j, dℓ (eval σ N (x i)) (y i) j * tan σ σ' N D (x i) 0 j + α * dotW N D)
          / ∑ i, w i := by
  simp only [grad, dot_scale, dot_add, dot_sumNet, dot_wpart, adjoint_param]
  rw [one_div, inv_mul_eq_div]

/-- The output-bias entries of the gradient are the weighted mean of `δ`. -/
theorem outBias_grad (σ σ' : F → F) (dℓ : (Fin n → F) → (Fin n → F) → Fin n → F) (α : F)
    (w : ι → F) (x : ι → Fin m → F) (y : ι → Fin n → F) (N : Net F n m hs) (j : Fin n) :
    outBias (grad σ σ' dℓ α w x y N) j
      = (∑ i, w i * dℓ (eval σ N (x i)) (y i) j) / ∑ i, w i := by
  simp only [grad, outBias_scale, outBias_add, outBias_sumNet, outBias_back, outBias_wpart,
    mul_zero, add_zero]
  rw [one_div, inv_mul_eq_div]

/-- At a point where the gradient vanishes (in the output biases), the
weighted sum of `δ` is zero: for squared error the residuals add up to zero,
for the logistic and softmax losses observed and fitted class shares agree. -/
theorem sum_delta_eq_zero (σ σ' : F → F) (dℓ : (Fin n → F) → (Fin n → F) → Fin n → F) (α : F)
    (w : ι → F) (x : ι → Fin m → F) (y : ι → Fin n → F) (N : Net F n m hs) (j : Fin n)
    (hw : ∑ i, w i ≠ 0) (h0 : outBias (grad σ σ' dℓ α w x y N) j = 0) :
    ∑ i, w i * dℓ (eval σ N (x i)) (y i) j = 0 := by
  rw [outBias_grad] at h0
  exact (div_eq_zero_iff.mp h0).resolve_right hw

end Objective

/-! ### Symmetries -/

/-- Replace the input `a` by `s * a + t` by changing the first layer. -/
def inAffine (s t : Fin m → K) : {hs : List ℕ} → Net K n m hs → Net K n m hs
  | _, .out L => .out (L.inAffine s t)
  | _, .cons L N => .cons (L.inAffine s t) N

/-- Replace the output `o` by `c * o + d` by changing the last layer. -/
def outAffine (c d : Fin n → K) : {m : ℕ} → {hs : List ℕ} → Net K n m hs → Net K n m hs
  | _, _, .out L => .out (L.outAffine c d)
  | _, _, .cons L N => .cons L (outAffine c d N)

def inPerm (e : Equiv.Perm (Fin m)) : {hs : List ℕ} → Net K n m hs → Net K n m hs
  | _, .out L => .out (L.inPerm e)
  | _, .cons L N => .cons (L.inPerm e) N

/-- The network as a single layer when the activation is the identity. -/
def collapse : {m : ℕ} → {hs : List ℕ} → Net K n m hs → Layer K m n
  | _, _, .out L => L
  | _, _, .cons L N => (collapse N).comp L

/-- **Standardising the inputs is a change of the first layer**: fitting on
`(x - μ) / s` gives the function `x ↦ eval N ((x - μ) / s)`, which is the
network `inAffine (1 / s) (-μ / s) N` on the raw inputs. -/
theorem eval_inAffine (σ : K → K) (s t : Fin m → K) (N : Net K n m hs) (a : Fin m → K) :
    eval σ (inAffine s t N) a = eval σ N (fun k => s k * a k + t k) := by
  cases N with
  | out L => exact Layer.lin_inAffine s t L a
  | cons L N => simp only [inAffine, eval, Layer.lin_inAffine]

/-- **Scaling the response back is a change of the last layer.** -/
theorem eval_outAffine (σ : K → K) (c d : Fin n → K) (N : Net K n m hs) (a : Fin m → K)
    (j : Fin n) : eval σ (outAffine c d N) a j = c j * eval σ N a j + d j := by
  induction N with
  | out L => exact Layer.lin_outAffine c d L a j
  | cons L N ih => simp only [outAffine, eval, ih]

theorem eval_inPerm (σ : K → K) (e : Equiv.Perm (Fin m)) (N : Net K n m hs) (a : Fin m → K) :
    eval σ (inPerm e N) (fun k => a (e k)) = eval σ N a := by
  cases N with
  | out L => exact Layer.lin_inPerm e L a
  | cons L N => simp only [inPerm, eval, Layer.lin_inPerm]

/-- **Hidden units can be reordered**: the weights of a network are not
identified. -/
theorem eval_permHidden (σ : K → K) (e : Equiv.Perm (Fin h)) (L : Layer K m h)
    (N : Net K n h hs) (a : Fin m → K) :
    eval σ (.cons (L.outPerm e) (inPerm e N)) a = eval σ (.cons L N) a := by
  simp only [eval, Layer.lin_outPerm]
  exact eval_inPerm σ e N (fun j => σ (L.lin a j))

/-- **Hidden units can be rescaled** when `σ (c x) = c σ x`: multiply what
goes into unit `j` by `c j` and what comes out of it by `d j = 1 / c j`. -/
theorem eval_rescale (σ : K → K) (c d : Fin h → K) (hcd : ∀ j, d j * c j = 1)
    (hσ : ∀ j x, σ (c j * x) = c j * σ x) (L : Layer K m h) (N : Net K n h hs)
    (a : Fin m → K) :
    eval σ (.cons (L.outAffine c 0) (inAffine d 0 N)) a = eval σ (.cons L N) a := by
  simp only [eval, eval_inAffine, Layer.lin_outAffine, Pi.zero_apply, add_zero, hσ]
  congr 1
  funext j
  rw [← mul_assoc, hcd, one_mul]

/-- **With the identity activation the network is one affine map.** -/
theorem eval_identity (N : Net K n m hs) (a : Fin m → K) :
    eval (fun x => x) N a = (collapse N).lin a := by
  induction N with
  | out L => rfl
  | cons L N ih => simp only [eval, collapse, ih, Layer.lin_comp]

/-- Two rows with the same inputs get the same output, whatever the weights. -/
theorem eval_congr (σ : K → K) (N : Net K n m hs) {a a' : Fin m → K} (h : a = a') :
    eval σ N a = eval σ N a' := by rw [h]

end RR.Mlp
