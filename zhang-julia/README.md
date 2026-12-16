# Control and Synchronization of Julia Sets of Complex Perturbed Rational Maps

An interactive mathematical research and visualization suite implementing the theory, proofs, and computational algorithms for **controlling** and **synchronizing** Julia sets of complex perturbed rational maps.

* **Live Interactive Web Application:** [Control & Synchronization of Julia Sets Explorer](https://abhi20-stat.github.io/Fractal_and_Research/zhang-julia/)
* **Detailed Research Report:** [Dynamics of Julia Sets in Rational Maps — Abhirup Moitra](https://www.google.com/search?q=https://abhi20-stat.netlify.app/research/report-intern/report.html)
* **Companion Python Notebook:** [`Control_and_Synchronization_with_Complex_Perturbations.ipynb`](https://github.com/ABHI20-STAT/Fractal_and_Research/blob/main/Control_and_Synchronization_with_Complex_Perturbations.ipynb)
* **Primary Reference:** Yongping Zhang, *"Control and Synchronization of Julia Sets of the Complex Perturbed Rational Maps"*, *International Journal of Bifurcation and Chaos* (IJBC), Vol. 23, No. 5 (2013), 1350083. DOI: `10.1142/S0218127413500831`.

## 1. Mathematical Background & Problem Statement

Classical polynomial complex dynamics studies iterations of the form $z_{n+1} = z_n^q + c$ ($q > 1$, $c \in \mathbb{C}$), where the generalized Julia set represents the closure of unstable periodic orbits in velocity space (Beck, 1999). Adding a singular perturbation (a pole at the origin) produces the rational family

$$
z_{n+1} = z_n^q + c + \frac{\lambda}{z_n^p}, \qquad p, q \in \mathbb{Z}^+,\; \lambda, c \in \mathbb{C},
$$

where $\lambda \neq 0$ increases the topological degree from $q$ to $p + q$ and can shatter the unit-circle Julia set ($c = 0$) into a Cantor set of simple closed curves (McMullen, 1988).

This computational suite focuses on the complex perturbed rational map studied by Zhang (2013):

$$
z_{n+1} = f_{\lambda,q}(z_n) = \frac{1}{2}\left(z_n + \frac{\lambda}{z_n^q}\right) = \frac{z_n^{q+1} + \lambda}{2z_n^q}, \qquad q \ge 0,\; \lambda, z \in \mathbb{C}.
$$

As a classical special case, taking $q = 1$ and $\lambda = 1$ yields the **Zhukovskii (Joukowsky) map** $z_{n+1} = \frac{1}{2}(z_n + z_n^{-1})$ from fluid dynamics (Acheson, 1990), which is identically Newton's method for $z^2 - 1 = 0$.

For a rational map $R(z) = P(z)/Q(z)$ on the Riemann sphere $\widehat{\mathbb{C}}$ with $\deg P > \deg Q$, the point at infinity $\infty$ is a fixed point. Writing $p_n$ and $q_m$ for the leading coefficients of $P$ and $Q$, its stability is classified by Getz & Helmstedt (2004):

1. If $\deg P > \deg Q + 1$, then $\infty$ is **superattracting**.
2. If $\deg P = \deg Q + 1$, let $\alpha = \lvert q_m / p_n \rvert$:
   * $\alpha < 1 \implies \infty$ is **attracting** (and $\exists\, S > 0$ such that $\lvert z \rvert > S \implies \lvert R^n(z) \rvert \to \infty$);
   * $\alpha = 1 \implies \infty$ is **neutral**;
   * $\alpha > 1 \implies \infty$ is **repelling**.

For the uncontrolled base map $f_{\lambda,q}$, we have $P(z) = z^{q+1} + \lambda$ and $Q(z) = 2z^q$, so $\deg P = \deg Q + 1$ and

$$
\alpha = \left\lvert \frac{2}{1} \right\rvert = 2 > 1.
$$

Thus **$\infty$ is repelling** in the uncontrolled system, and standard finite-fixed-point chaos control methods (OGY, Pyragas) cannot be applied directly because the target fixed point $\infty$ cannot appear explicitly in a feedback difference term.

## 2. Control Lab — Proofs & Computational Algorithms

### 2.1 Derivation of the Optimal Control Function

Following de Sousa & Lichtenberg (1996), introduce a 2D nonlinear feedback controller with memory:

$$
\begin{aligned}
z_{n+1} &= f_{\lambda,q}(z_n) + u_n, \\
u_{n+1} &= -k\big[f_{\lambda,q}(z_{n+1}) - f_{\lambda,q}(z_n)\big] + t u_n.
\end{aligned}
$$

**Proof of 1D Reduction via Superstability.** Linearizing the 2D map yields the Jacobian eigenvalues

$$
\lambda_{1,2} = \frac{(1-k)f'_{\lambda,q} + t \pm \sqrt{\big[(1-k)f'_{\lambda,q} + t\big]^2 + 4(k-t)f'_{\lambda,q}}}{2}.
$$

Setting $\lambda_{1,2} = 0$ (superstability) produces two branches: $(t = 0,\, f'_{\lambda,q}(\infty) = 0)$ and the optimized control branch

$$
t = k, \qquad k = \frac{f'_{\lambda,q}(\infty)}{f'_{\lambda,q}(\infty) - 1}.
$$

Substituting $t = k$ into the memory equation gives $u_{n+1} = -k[f_{\lambda,q}(z_{n+1}) - (f_{\lambda,q}(z_n) + u_n)] = -k[f_{\lambda,q}(z_{n+1}) - z_{n+1}]$. Eliminating $u_n$ collapses the 2D system to the explicit 1D controlled rational map:

$$
R(z) = f_{\lambda,q}(z) - k\big[f_{\lambda,q}(z) - z\big] = \frac{(1+k)z^{q+1} + \lambda(1-k)}{2z^q}.
$$

**Symmetry Property.** If $q$ is odd, then $q + 1$ is even, so

$$
R(-z) = \frac{(1+k)(-z)^{q+1} + \lambda(1-k)}{2(-z)^q} = \frac{(1+k)z^{q+1} + \lambda(1-k)}{-2z^q} = -R(z),
$$

establishing odd symmetry of $J(R)$ with respect to the origin.

### 2.2 Dual-Regime Stability & Escape Criterion Proofs

For $R(z) = \frac{(1+k)z^{q+1} + \lambda(1-k)}{2z^q}$, the multiplier at $\infty$ is

$$
\alpha(k) = \left\lvert \frac{2}{1+k} \right\rvert.
$$

This partitions the real control parameter $k$ into two distinct dynamical regimes separated by the degenerate identity map $R(z) = z$ at $k = 1$.

Here $\alpha(k) > 1$, so $\infty$ is **not attracting**. Define the auxiliary function

$$
S(z) = \big(z^{q+1} - \lambda\big)^{\frac{2}{(1-k)(q+1)}}.
$$

**Proof of Newton Representation.** Differentiating $S(z)$ gives

$$
S'(z) = \frac{2}{(1-k)(q+1)}\big(z^{q+1} - \lambda\big)^{\frac{2}{(1-k)(q+1)} - 1}(q+1)z^q = \frac{2z^q}{1-k}\big(z^{q+1} - \lambda\big)^{-1} S(z).
$$

Therefore,

$$
z - \frac{S(z)}{S'(z)} = z - \frac{(1-k)(z^{q+1} - \lambda)}{2z^q} = \frac{2z^{q+1} - (1-k)z^{q+1} + \lambda(1-k)}{2z^q} = R(z).
$$

Solving $R(z) = z$ for $k \neq 1$ yields the $q + 1$ finite fixed points $z_*^{q+1} = \lambda$. Differentiating $R(z) = \frac{1+k}{2}z + \frac{\lambda(1-k)}{2}z^{-q}$ gives

$$
R'(z) = \frac{1+k}{2} - \frac{q\lambda(1-k)}{2z^{q+1}} \implies R'(z_*) = \frac{(1+k) - q(1-k)}{2} = \frac{(q+1)k - (q-1)}{2}.
$$

Consequently:

- The finite fixed points are **superattracting** ($`R'(z_{\ast}) = 0`$) at $`k = \frac{q-1}{q+1}`$ (e.g., $`k = \frac{1}{3}`$ for $`q = 2`$).
- For $`q = 2`$ and $`0 \le k < 1`$, $`\lvert R'(z_{\ast}) \rvert = \left\lvert \frac{3k-1}{2} \right\rvert < 1`$, so all $`3`$ roots are attracting.
- For $`q = 3, k = 0`$, $`R'(z_{\ast}) = -1`$ (period-doubling bifurcation); for $`q = 4, k = 0`$, $`R'(z_{\ast}) = -1.5`$ (repelling fixed points giving rise to attracting period-2 cycles). By Carleson & Gamelin (1993), $`J(R)`$ is the **common boundary** of the basins of attraction of these finite attractors.

Here $\alpha(k) < 1$, so $\infty$ is an **attracting fixed point**.

**Proof of Analytical Escape Radius $M^*$.** By the reverse triangle inequality,

$$
\lvert R(z) \rvert = \frac{\lvert (1+k)z^{q+1} + \lambda(1-k) \rvert}{2\lvert z \rvert^q} \ge \frac{\lvert 1+k \rvert \lvert z \rvert^{q+1} - \lvert (1-k)\lambda \rvert}{2\lvert z \rvert^q} =: h(\lvert z \rvert).
$$

Evaluating $h(x) - x$ for $x > 0$:

$$
h(x) - x = \frac{(\lvert 1+k \rvert - 2)x^{q+1} - \lvert (1-k)\lambda \rvert}{2x^q}.
$$

Because $\lvert 1+k \rvert - 2 > 0$, the numerator $g(x) = (\lvert 1+k \rvert - 2)x^{q+1} - \lvert (1-k)\lambda \rvert$ is strictly increasing on $(0, \infty)$ with unique positive root

$$
M^* = \left(\frac{\lvert (1-k)\lambda \rvert}{\lvert 1+k \rvert - 2}\right)^{\frac{1}{q+1}}.
$$

For every $z \in \mathbb{C}$ with $\lvert z \rvert > M^{\ast}$, we have $\lvert R(z) \rvert \ge h(\lvert z \rvert) > \lvert z \rvert$ and inductively $\lvert R^n(z) \rvert \to \infty$. Note the exact algebraic simplification for all real $k > 1$: since $\lvert 1 - k \rvert = k - 1$ and $\lvert 1 + k \rvert - 2 = k - 1$, the threshold simplifies to $M^{\ast} = \lvert \lambda \rvert^{1/(q+1)}$ (independent of $k$), while the asymptotic outward expansion factor $\frac{1+k}{2}$ grows linearly with $k$, compressing $J(R)$ toward the origin.

### 2.3 Computational Algorithm for the Control Lab

A standard polynomial escape-time loop fails completely when $\lvert 1+k \rvert < 2$ because no finite point escapes to $\infty$. The Control Lab therefore implements an **automatic dual-regime renderer**:

```text
Algorithm 1: Dual-Regime Julia Set Renderer for Controlled Map R(z)
Input:  q, lambda, k, center (cx, cy), halfSpan, resolution N, maxIter, mode
Output: RGBA ImageData buffer of size N x N

1. If |k - 1| < 1e-4:
      Display degenerate identity-map overlay (R(z) = z); return.

2. If |1 + k| > 2:                                   // Regime II: Infinity Attracting
      M_star <- (|(1 - k) * lambda| / (|1 + k| - 2))^(1 / (q + 1))
      bail2  <- max(36 * M_star^2, 144)
      For each pixel (px, py) mapped to z0 = x + i*y:
          z <- z0; escaped <- false
          For n = 0 to maxIter - 1:
              If |z|^2 > bail2 or |z|^2 < 1e-18:     // Escaped or hit pole at origin
                  escaped <- true; break
              z <- ((1 + k) * z + (1 - k) * lambda / cPowInt(z, q)) / 2
          Color pixel by (escaped, n, mode)          // Basins / Zhang Monochrome / Inferno

3. Else (|1 + k| < 2):                               // Regime I: Finite Attractors
      theta0 <- arg(lambda) / (q + 1); sectors <- q + 1
      For each pixel cell = py * N + px mapped to z0:
          z <- z0; z_prev1 <- z0; conv <- false
          For n = 0 to maxIter - 1:
              z_next <- ((1 + k) * z + (1 - k) * lambda / cPowInt(z, q)) / 2
              If |z_next - z|^2 < 1e-7:              // Period-1 attracting fixed point
                  z <- z_next; conv <- true; break
              If n > 2 and |z_next - z_prev1|^2 < 1e-7: // Period-2 attracting cycle
                  z <- canonicalPoint(z, z_next); conv <- true; break
              z_prev1 <- z; z <- z_next
          iters[cell] <- n
          basin[cell] <- sectorIndex(arg(z) - theta0, sectors) if conv else -1

      // Pass 2: Basin Coloring & Exact Julia Boundary Extraction
      For each pixel (px, py):
          isBoundary <- (basin[cell] == -1)
                        OR (basin[cell] != basin[right])
                        OR (basin[cell] != basin[down])
          Render pixel using (basin[cell], iters[cell], isBoundary, mode)
```

**Fast Integer Complex Power (`cPowInt`).** Computing $z^q$ via polar `atan2`/`pow`/`cos`/`sin` inside the inner pixel loop is expensive. The engine computes $z^q$ for $q \in \{1, 2, 3, 4, 5\}$ using unrolled real-imaginary multiplications (and binary exponentiation for higher $q$), reducing frame render time to under 50 ms at $440 \times 440$.

## 3. Synchronization Lab — Convergence Proof & Coupled Algorithm

### 3.1 Coupled Driving–Response System

Consider a **driving system** with parameters $(p, \mu)$ and a **response system** with parameters $(q, \lambda)$, where $p \neq q$ or $\mu \neq \lambda$:

$$
\begin{aligned}
w_{n+1} &= \frac{1}{2}\left(w_n + \frac{\mu}{w_n^p}\right), \\
z_{n+1} &= \frac{1}{2}\left(z_n + \frac{\lambda}{z_n^q}\right) - k\left[\frac{1}{2}\left(z_n + \frac{\lambda}{z_n^q}\right) - \frac{1}{2}\left(w_n + \frac{\mu}{w_n^p}\right)\right], \qquad 0 \le k \le 1.
\end{aligned}
$$

Equivalently, $z_{n+1} = (1-k)f_{\lambda,q}(z_n) + k f_{\mu,p}(w_n)$. At $k = 0$, the response system is uncoupled; at $k = 1$, it coincides identically with the driving system.

### 3.2 Complete Proof of Trajectory & Julia Set Synchronization

Subtracting $w_{n+1}$ from $z_{n+1}$ yields

$$
z_{n+1} - w_{n+1} = \frac{1-k}{2}\left[(z_n - w_n) + \left(\frac{\lambda}{z_n^q} - \frac{\mu}{w_n^p}\right)\right].
$$

Away from the pole at $0$ (e.g., on orbits bounded away from $0$, or with large modulus near the basin boundary of $\infty$), there exists $T > 0$ such that $\left\lvert \frac{\lambda}{z_n^q} \right\rvert \le T$ and $\left\lvert \frac{\mu}{w_n^p} \right\rvert \le T$ for all $n$. Applying the triangle inequality recursively:

$$
\begin{aligned}
\lvert z_{n+1} - w_{n+1} \rvert
&\le \frac{\lvert 1-k \rvert}{2}\left(\lvert z_n - w_n \rvert + \left\lvert \frac{\lambda}{z_n^q} - \frac{\mu}{w_n^p} \right\rvert\right) \\
&\le \frac{\lvert 1-k \rvert}{2}\big(\lvert z_n - w_n \rvert + 2T\big) \\
&\le \left(\frac{\lvert 1-k \rvert}{2}\right)^2 \lvert z_{n-1} - w_{n-1} \rvert + 2T\left[\frac{\lvert 1-k \rvert}{2} + \left(\frac{\lvert 1-k \rvert}{2}\right)^2\right] \\
&\;\vdots \\
&\le \left(\frac{\lvert 1-k \rvert}{2}\right)^n \lvert z_1 - w_1 \rvert + 2T \sum_{j=1}^{n} \left(\frac{\lvert 1-k \rvert}{2}\right)^j.
\end{aligned}
$$

Summing the finite geometric series with ratio $r = \frac{\lvert 1-k \rvert}{2} \le \frac{1}{2} < 1$ (since $0 \le k \le 1$) gives Zhang's exact finite-time error bound:

$$
\lvert z_{n+1} - w_{n+1} \rvert \le \left(\frac{\lvert 1-k \rvert}{2}\right)^n \lvert z_1 - w_1 \rvert + 2T\,\frac{\lvert 1-k \rvert\left[1 - \left(\frac{\lvert 1-k \rvert}{2}\right)^n\right]}{2 - \lvert 1-k \rvert}.
$$

Taking $n \to \infty$, the transient term vanishes exponentially ($\left(\frac{\lvert 1-k \rvert}{2}\right)^n \to 0$), leaving the asymptotic upper bound

$$
\limsup_{n \to \infty} \lvert z_{n+1} - w_{n+1} \rvert \le \frac{2T\lvert 1-k \rvert}{2 - \lvert 1-k \rvert}.
$$

Finally, letting $k \to 1$ drives the right-hand side monotonically to $0$, proving $\lvert z_{n+1} - w_{n+1} \rvert \to 0$ and forcing the response Julia set to morph continuously into the driving Julia set.

### 3.3 Computational Algorithm for the Synchronization Lab

```text
Algorithm 2: Coupled Julia Set Morphing & Live Error Verification
Input:  Response (q, lambda), Driving (p, mu), coupling k in [0, 1], extent E, N, maxIter
Output: Coupled fractal canvas, reference endpoint canvases (k=0, k=1), error plot

1. Reference Endpoints:
      Render Response baseline at k = 0 and Driving target at k = 1 on mini canvases.

2. Coupled Grid Iteration:
      sectors <- max(q, p) + 1
      For each pixel (px, py) in [-E, E]^2 mapped to c0:
          z <- c0; w <- c0; z_prev1 <- c0; conv <- false
          For n = 0 to maxIter - 1:
              fw <- 0.5 * (w + mu / cPowInt(w, p))
              fz <- 0.5 * (z + lambda / cPowInt(z, q))
              z_next <- (1 - k) * fz + k * fw
              w_next <- fw
              If |z_next - z|^2 < 1e-6 or (n > 2 and |z_next - z_prev1|^2 < 1e-6):
                  z <- canonicalPoint(z, z_next); conv <- true; break
              z_prev1 <- z; z <- z_next; w <- w_next
          Assign basin[cell] and extract 4-neighbor Julia boundary J.

3. Interactive Trajectory Verification (on canvas click z0):
      Set w0 <- z0 + (0.4 + 0.3i). Iterate 25 steps of (z_n, w_n).
      Compute empirical T <- max_n( |lambda / z_n^q|, |mu / w_n^p| ).
      Plot actual |z_n - w_n| against Zhang's analytical bound for n = 0..25.
```

### 3.4 Verified Parameter Presets (Zhang 2013 & Moitra Report)

| Preset | Lab | System Parameters | Control / Coupling $k$ | Domain |
| :--- | :--- | :--- | :--- | :--- |
| Zhang Fig. 1 | Control | $q = 2,\; \lambda = 0.073i$ | $k = 0.0$ | $[-1.5, 1.5]^2$ |
| Zhang Fig. 2(a)–(b) | Control | $q = 2,\; \lambda = 0.073i$ | $k = 0.4,\; 0.6$ | $[-1.5, 1.5]^2$ |
| Zhang Fig. 3 | Control | $q = 2,\; \lambda = 0.073i$ | $k = 1.1$ ($\infty$ attracting) | $[-1.5, 1.5]^2$ |
| Zhang Fig. 4(a)–(b) | Control | $(q=3, \lambda=0.03)$ and $(q=4, \lambda=0.3)$ | $k = 0.0$ | $[-3.5, 3.5]^2$ |
| Zhukovskii Map | Control | $q = 1,\; \lambda = 1.0$ | $k = 0.0$ | $[-2.5, 2.5]^2$ |
| Zhang Fig. 5 | Sync | Response $(q=3, \lambda=0.03) \to$ Driving $(p=2, \mu=0.073i)$ | $k = 0.1,\; 0.4,\; 0.6$ | $[-3.5, 3.5]^2$ |
| Zhang Fig. 6 | Sync | Response $(q=4, \lambda=0.3) \to$ Driving $(p=2, \mu=0.073i)$ | $k = 0.2,\; 0.96,\; 0.98$ | $[-3.5, 3.5]^2$ |
| Zhang Fig. 7 | Sync | Response $(q=2, \lambda=0.073i) \to$ Driving $(p=3, \mu=0.03)$ | $k = 0.005,\; 0.05,\; 0.75$ | $[-3.5, 3.5]^2$ |
| Moitra Report Case | Sync | Response $(q=2, \lambda=0.073i) \to$ Driving $(p=3, \mu=0.1)$ | $k = 0.1,\; 0.4,\; 0.75$ | $[-3.0, 3.0]^2$ |

> **Scholarly Note on Zhang (2013) Figs. 5–7:** In the original printed article, the figure captions of Figs. 5–7 contain a typographical carryover repeating "$q=2, \lambda=0.073i$". The authoritative parameter assignments are given in the Section 4 prose (p. 1350083-9) and match the table above.

## 4. Stability & Bifurcation Lab — Quantitative Analytics

The third interactive tab computes and plots three exact analytical curves parameterized by $`q \in \{1, \dots, 5\}`$ and $`\lvert \lambda \rvert`$:

1. **Stability Exchange Diagram:** Plots $`\lvert \alpha(k) \rvert = \left\lvert \frac{2}{1+k} \right\rvert`$ (multiplier at $`\infty`$) alongside $`\lvert R'(z_{\ast}) \rvert = \left\lvert \frac{(q+1)k - (q-1)}{2} \right\rvert`$ (multiplier at finite roots $`z_{\ast}^{q+1} = \lambda`$) against the unit stability threshold $`y = 1`$. Visualizes the exact superstability point $`k = \frac{q-1}{q+1}`$ and the transcritical stability exchange at $`k = 1`$.
2. **Asymptotic Synchronization Error Bound:** Plots $`\frac{2T\lvert 1-k \rvert}{2 - \lvert 1-k \rvert}`$ over $`k \in [0, 1]`$ for $`T \in \{0.5, 1.0, 2.0\}`$, verifying monotonic convergence to $`0`$ as $`k \to 1`$ with step contraction factor $`\rho(k) = \frac{\lvert 1-k \rvert}{2} \le \frac{1}{2}`$.
3. **Critical Point Radius vs. Escape Radius:** Solving $`R'(z_c) = 0`$ gives $`(1+k)z_c^{q+1} = q\lambda(1-k)`$, hence

$$
\lvert z_c(k) \rvert = \left\lvert \frac{q(1-k)}{1+k}\lambda \right\rvert^{\frac{1}{q+1}}.
$$

The chart compares $`\lvert z_c(k) \rvert`$ against the constant escape threshold $`M^{\ast}(k) = \lvert \lambda \rvert^{1/(q+1)}`$ for $`k > 1`$.

## 5. Interactive Web Architecture & Performance Engineering

To make all three laboratories responsive in a zero-backend, single-file browser application (`index.html`), the implementation uses four architectural techniques:

* **Dual-Canvas Layered Rendering:** The fractal raster is written directly into a flat `Uint8ClampedArray` (`ImageData`) on the base `<canvas>`, while coordinate axes, the $(q+1)$ fixed points $z_{*}$, the analytical escape circle $`\lvert z \rvert = M^{\ast}`$, and clicked complex orbits $z_0 \to z_1 \to \dots \to z_{40}$ are drawn on a transparent vector overlay `<canvas>`. Clicking to inspect an orbit redraws only the overlay in $< 1\text{ ms}$ without recomputing the fractal grid.
* **Adaptive Resolution During Animation:** When sweeping $k$ via `requestAnimationFrame` (`Animate k`), the engine temporarily lowers grid resolution ($320 \times 320$ in Control Lab, $240 \times 240$ in Synchronization Lab) for smooth frame pacing and automatically restores full crisp resolution upon pausing.
* **Pointer-Capture Pan & Wheel Zoom:** Dragging translates the complex viewport center $(c_x, c_y)$ in real-time using `setPointerCapture`, while scroll-wheel zooming scales `halfSpan` smoothly between $0.02$ and $12.0$.
* **Client-Side Mathematical Typesetting & Plotting:** All equations in the embedded Mathematical Report render via KaTeX (`0.16.11`), quantitative charts render via Chart.js (`4.4.1`), and high-resolution fractal snapshots export directly to PNG via `canvas.toDataURL('image/png')`.

## 6. References

1. **Zhang, Y. \[2013\]** "Control and synchronization of Julia sets of the complex perturbed rational maps," *Int. J. Bifurcation and Chaos* **23**(5), 1350083.
2. **Moitra, A. \[2024\]** *Dynamics of Julia Sets in Rational Maps — Control and Synchronization with Complex Perturbations*. [Report](https://www.google.com/search?q=https://abhi20-stat.netlify.app/research/report-intern/report.html) · [Code](https://github.com/ABHI20-STAT/Fractal_and_Research/blob/main/Control_and_Synchronization_with_Complex_Perturbations.ipynb).
3. **de Sousa, V. M. & Lichtenberg, A. J. \[1996\]** "Controlling chaos using nonlinear feedback with delay," *Phys. Rev. E* **54**, 1200–1207.
4. **Getz, C. & Helmstedt, J. \[2004\]** *Graphics with Mathematica: Fractals, Julia Sets, Patterns and Natural Forms* (Elsevier).
5. **Carleson, L. C. & Gamelin, T. W. \[1993\]** *Complex Dynamics* (Springer-Verlag).
6. **McMullen, C. \[1988\]** "Automorphisms of rational maps," in *Holomorphic Functions and Moduli I*, MSRI Publ. 10 (Springer).
7. **Beck, C. \[1999\]** "Physical meaning for Mandelbrot and Julia sets," *Physica D* **125**, 171–182.
8. **Acheson, D. J. \[1990\]** *Elementary Fluid Dynamics* (Clarendon Press, Oxford).
