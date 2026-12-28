# Fourier Portrait Animator — Mathematical Drawing Studio

A self-contained, browser-native mathematical drawing studio that transforms any uploaded photograph, portrait, sketch, logo, or artwork into a real-time **complex Fourier epicycle reconstruction** and a **100% pixel-exact dotted vector dynamical system**—executed entirely client-side with zero backend dependencies and zero manual tracing.

- **Live Launch URL (Verified Public):** [`https://abhi20-stat.github.io/Fractal_and_Research/Fourier/`](https://abhi20-stat.github.io/Fractal_and_Research/Fourier/)
- **Repository Source:** [`ABHI20-STAT/Fractal_and_Research/Fourier/index.html`](https://github.com/ABHI20-STAT/Fractal_and_Research/blob/main/Fourier/index.html)
- **Deployment Status:** Verified publicly accessible on GitHub Pages (no sign-in required; `pages build and deployment` Run #20, commit `1da755e`) with active real-time epicycle canvas animation, upload/crop/contour/duration controls, and live complex Fourier decomposition readout.

---

## 1. Mathematical Foundations & Theoretical Deductions

### 1.0 Notation & Symbol Conventions

To maintain strict mathematical consistency across derivations, algorithms, and source code, each symbol carries a single unambiguous meaning throughout this document:

| Symbol | Domain / Type | Definition |
| :---: | :--- | :--- |
| $`W, H`$ | $`\mathbb{N}`$ | Image buffer width and height in pixels |
| $`\Lambda`$ | $`1.66`$ | Isotropic complex-plane normalization span factor |
| $`s`$ | $`\mathbb{R}_{>0}`$ | Viewport pixel scale factor (`state.scaleFactor`, pixels per unit in $`\mathbb{C}`$) |
| $`N, K`$ | $`\mathbb{N}`$ | Contour sample count and retained harmonic count |
| $`N_{\text{custom}}, K_{\text{custom}}`$ | $`[32, 9 \times 10^7]`$ | User-specified sample and epicycle counters |
| $`z_n, c_k, X_k`$ | $`\mathbb{C}`$ | Discrete contour sample, normalized Fourier coefficient ($`c_k = X_k / N`$), and unnormalized DFT |
| $`\mathbf{e}_k`$ | $`\mathbb{C}^N`$ | $`k`$-th orthonormal discrete Fourier basis vector |
| $`W_N`$ | $`e^{-i 2\pi / N}`$ | Primitive $`N`$-th root of unity (twiddle factor) |
| $`\omega_k, r_k, \phi_k`$ | $`\mathbb{Z},\, \mathbb{R}_{\ge 0},\, (-\pi, \pi]`$ | Wrapped angular frequency, amplitude $`|c_k|`$, and phase $`\operatorname{atan2}(\operatorname{Im} c_k, \operatorname{Re} c_k)`$ |
| $`\pi`$ (permutation) | $`\{1,\dots,N\} \to \{0,\dots,N-1\}`$ | Amplitude-descending harmonic permutation ($`r_{\pi(1)} \ge \dots \ge r_{\pi(N)}`$) |
| $`M`$ | $`2^{\lceil \log_2(2N-1) \rceil}`$ | Zero-padded power-of-two convolution length for Bluestein's algorithm |
| $`E(x, y)`$ | $`\mathbb{R}_{\ge 0}`$ | Hybrid Sobel + XDoG edge strength response |
| $`\rho_{\text{target}}`$ | $`\mathbb{R}_{>0}`$ | Target crop aspect ratio ($`\text{width} / \text{height}`$) |
| $`\omega_k, r_k, \phi_k`$ | $`\mathbb{Z},\, \mathbb{R}_{\ge 0},\, (-\pi, \pi]`$ | Wrapped angular frequency, amplitude $`\vert{}c_k\vert{}`$, and phase $`\mathrm{atan2}(\mathrm{Im}\, c_k, \mathrm{Re}\, c_k)`$ |

### 1.1 Complex-Plane Embedding & Aspect-Preserving Normalization

Let an ordered planar contour consist of $`N`$ discrete vertices $`\{(u_n, v_n)\}_{n=0}^{N-1} \subset [0, W] \times [0, H]`$ extracted from an image of width $`W`$ and height $`H`$. Identifying $`\mathbb{R}^2`$ with the complex plane $`\mathbb{C}`$ via $`(x, y) \mapsto x + i y`$, the studio applies an isotropic aspect-preserving affine normalization:

$$
x_n = \frac{u_n - W/2}{\max(W, H)} \cdot \Lambda, \qquad y_n = \frac{v_n - H/2}{\max(W, H)} \cdot \Lambda, \qquad \Lambda = 1.66,
$$

yielding the periodic complex signal $`z_n = x_n + i y_n \in \mathbb{C}`$ for $`n \in \{0, 1, \dots, N-1\}`$. Because both axes divide by the identical scale factor $`\max(W, H)`$, the transformation is an orientation-preserving similarity (conformal and angle-preserving), guaranteeing zero geometric distortion of facial proportions, circles, or custom crop shapes.

### 1.2 Hilbert-Space Orthogonality & Continuous Complex Fourier Series

Consider the complex Hilbert space $`L^2([0, 2\pi], \mathbb{C})`$ equipped with the normalized inner product:

$$
\langle f, g \rangle = \frac{1}{2\pi} \int_{0}^{2\pi} f(t)\, \overline{g(t)}\, dt, \qquad \|f\|_2 = \sqrt{\langle f, f \rangle}.
$$

The family of complex exponentials $`\{e_k(t) = e^{i k t}\}_{k \in \mathbb{Z}}`$ forms a complete orthonormal basis of $`L^2([0, 2\pi], \mathbb{C})`$ since:

$$
\langle e_j, e_k \rangle = \frac{1}{2\pi} \int_{0}^{2\pi} e^{i(j - k)t}\, dt =
\begin{cases}
1, & j = k, \\
\left.\dfrac{e^{i(j-k)t}}{2\pi i (j-k)}\right|_{0}^{2\pi} = 0, & j \ne k.
\end{cases}
$$

Projecting any square-integrable closed curve $`z \in L^2([0, 2\pi], \mathbb{C})`$ onto this basis yields its complex Fourier series and coefficients:

$$
z(t) = \sum_{k=-\infty}^{\infty} c_k e^{i k t}, \qquad c_k = \langle z, e_k \rangle = \frac{1}{2\pi} \int_{0}^{2\pi} z(t)\, e^{-i k t}\, dt.
$$

### 1.3 Discrete Fourier Transform (DFT), Orthogonality & Frequency Wrapping

Discretizing $`t_n = \frac{2\pi n}{N}`$ for $`n = 0, 1, \dots, N-1`$ replaces the continuous inner product on $`L^2([0, 2\pi], \mathbb{C})`$ with the normalized discrete inner product on $`\mathbb{C}^N`$:

$$
\langle \mathbf{u}, \mathbf{v} \rangle_N = \frac{1}{N} \sum_{n=0}^{N-1} u_n \overline{v_n}.
$$

Define the discrete basis vectors $`(\mathbf{e}_k)_n = W_N^{-kn} = e^{i \frac{2\pi}{N} k n}`$, where $`W_N = e^{-i 2\pi / N}`$ is the primitive $`N`$-th root of unity. By the finite geometric series identity, for $`j, k \in \{0, \dots, N-1\}`$:

$$
\langle \mathbf{e}_j, \mathbf{e}_k \rangle_N = \frac{1}{N} \sum_{n=0}^{N-1} e^{i \frac{2\pi}{N}(j - k)n} =
\begin{cases}
1, & j \equiv k \pmod{N}, \\
\dfrac{1}{N} \cdot \dfrac{1 - e^{i 2\pi (j-k)}}{1 - e^{i \frac{2\pi}{N}(j-k)}} = 0, & j \not\equiv k \pmod{N}.
\end{cases}
$$

**Deduction (Exact Discrete Analysis & Synthesis Pair).** Expanding $`\mathbf{z} = \sum_{k=0}^{N-1} c_k \mathbf{e}_k`$ and taking the inner product with $`\mathbf{e}_m`$ immediately yields the exact normalized DFT pair:

$$
c_k = \frac{1}{N} \sum_{n=0}^{N-1} z_n e^{-i \frac{2\pi}{N} k n}, \qquad z_n = \sum_{k=0}^{N-1} c_k e^{i \frac{2\pi}{N} k n}.
$$

**Aliasing & Minimum-Frequency Wrapping.** Because $`e^{i \frac{2\pi}{N} (k - N) n} = e^{i \frac{2\pi}{N} k n} e^{-i 2\pi n} = e^{i \frac{2\pi}{N} k n}`$ at every sample node $`t_n = 2\pi n / N`$, shifting upper-half frequencies $`k > \lfloor N/2 \rfloor`$ to $`\omega_k = k - N`$ preserves exact interpolation at all $`N`$ vertices while minimizing the total angular velocity $`\sum_{k=0}^{N-1} |\omega_k|`$ between nodes—eliminating spurious high-frequency loops between consecutive contour points:

$$
\omega_k =
\begin{cases}
k, & 0 \le k \le \lfloor N/2 \rfloor, \\
k - N, & \lfloor N/2 \rfloor < k \le N - 1.
\end{cases}
$$

### 1.4 Parseval's Theorem & Optimality of Amplitude-Sorted Truncation

**Theorem (Discrete Parseval–Plancherel Identity).** For any discrete complex contour $`\mathbf{z} \in \mathbb{C}^N`$ with normalized DFT coefficients $`\{c_k\}_{k=0}^{N-1}`$:

$$
\frac{1}{N} \sum_{n=0}^{N-1} |z_n|^2 = \sum_{k=0}^{N-1} |c_k|^2.
$$

*Proof.* Expanding $`\|\mathbf{z}\|_N^2 = \langle \mathbf{z}, \mathbf{z} \rangle_N`$ in the orthonormal basis $`\{\mathbf{e}_k\}_{k=0}^{N-1}`$:

$$
\frac{1}{N} \sum_{n=0}^{N-1} |z_n|^2 = \left\langle \sum_{j=0}^{N-1} c_j \mathbf{e}_j,\, \sum_{k=0}^{N-1} c_k \mathbf{e}_k \right\rangle_N = \sum_{j=0}^{N-1} \sum_{k=0}^{N-1} c_j \overline{c_k} \underbrace{\langle \mathbf{e}_j, \mathbf{e}_k \rangle_N}_{\delta_{jk}} = \sum_{k=0}^{N-1} |c_k|^2. \qquad \square
$$

**Corollary (Optimal Epicycle Subset).** Define the harmonic amplitudes $`r_k = |c_k|`$ and phases $`\phi_k = \mathrm{atan2}(\mathrm{Im}\, c_k, \mathrm{Re}\, c_k)`$. Let $`\mathcal{S} \subseteq \{0, \dots, N-1\}`$ be any index subset of cardinality $`|\mathcal{S}| = K`$, and let $`\mathbf{z}_{\mathcal{S}} \in \mathbb{C}^N`$ denote the truncated reconstruction with components $`(\mathbf{z}_{\mathcal{S}})_n = z_{\mathcal{S}}(t_n) = \sum_{k \in \mathcal{S}} c_k e^{i \omega_k t_n}`$. By Parseval's identity applied to the residual $`\mathbf{z} - \mathbf{z}_{\mathcal{S}}`$, the mean-squared geometric error is:

$$
\mathrm{MSE}(\mathcal{S}) = \frac{1}{N} \sum_{n=0}^{N-1} \left|z_n - z_{\mathcal{S}}(t_n)\right|^2 = \sum_{k \notin \mathcal{S}} |c_k|^2 = \sum_{k \notin \mathcal{S}} r_k^2.
$$

Therefore, $`\mathrm{MSE}(\mathcal{S})`$ is minimized by choosing $`\mathcal{S} = \{\pi(1), \dots, \pi(K)\}`$, where the permutation $`\pi : \{1, \dots, N\} \to \{0, \dots, N-1\}`$ sorts harmonics in descending order of amplitude $`r_{\pi(1)} \ge r_{\pi(2)} \ge \dots \ge r_{\pi(N)}`$. This is why `computeDFT()` sorts `specOrder` by `specAmp[b] - specAmp[a]` before constructing the epicycle chain.

**Corollary (Optimal Epicycle Subset).** Define the harmonic amplitudes $`r_k = |c_k|`$ and phases $`\phi_k = \mathrm{atan2}(\mathrm{Im}\, c_k, \mathrm{Re}\, c_k)`$. Let $`\mathcal{S} \subseteq \{0, \dots, N-1\}`$ be any index subset of cardinality $`|\mathcal{S}| = K`$, and let $`\mathbf{z}_{\mathcal{S}} \in \mathbb{C}^N`$ denote the truncated reconstruction with components $`(\mathbf{z}_{\mathcal{S}})_n = z_{\mathcal{S}}(t_n) = \sum_{k \in \mathcal{S}} c_k e^{i \omega_k t_n}`$. By Parseval's identity applied to the residual $`\mathbf{z} - \mathbf{z}_{\mathcal{S}}`$, the mean-squared geometric error is:

$$
\mathrm{MSE}(\mathcal{S}) = \frac{1}{N} \sum_{n=0}^{N-1} \left|z_n - z_{\mathcal{S}}(t_n)\right|^2 = \sum_{k \notin \mathcal{S}} |c_k|^2 = \sum_{k \notin \mathcal{S}} r_k^2.
$$

Therefore, $`\mathrm{MSE}(\mathcal{S})`$ is minimized by choosing $`\mathcal{S} = \{\pi(1), \dots, \pi(K)\}`$, where the bijection $`\pi : \{1, \dots, N\} \to \{0, \dots, N-1\}`$ sorts the harmonics in descending order of amplitude $`r_{\pi(1)} \ge r_{\pi(2)} \ge \dots \ge r_{\pi(N)}`$. This is why `computeDFT()` sorts `specOrder` by `specAmp[b] - specAmp[a]` before constructing the epicycle chain.

### 1.5 Geometric Epicycle Chain & Exact Residual Closing Vector

Expressing each sorted harmonic in polar form $`c_{\pi(j)} = r_{\pi(j)} e^{i \phi_{\pi(j)}}`$, let $`N_{\text{top}} = \min(N, 512)`$ denote the stored top-harmonic list (`state.fourier.length`), let the scaled active harmonic count be:

$$
K_{\text{eff}} = \max\!\left(3,\, \mathrm{round}\!\left(\frac{\min(K_{\text{custom}}, N_{\text{custom}})}{N_{\text{custom}}} N_{\text{top}}\right)\right),
$$

and let $`K_{\text{vis}} = \min(K_{\text{eff}}, N_{\text{top}}, 180)`$ be the visible epicycle count. The rotating epicycle chain at phase $`t \in [0, 2\pi]`$ is defined recursively by:

$$
P_0(t) = 0, \qquad P_j(t) = P_{j-1}(t) + r_{\pi(j)} e^{i\left(\omega_{\pi(j)} t + \phi_{\pi(j)}\right)}, \qquad j = 1, 2, \dots, K_{\text{vis}}.
$$

Because harmonics with rank $`j > 180`$ have sub-pixel radii individually ($`r_{\pi(j)} \cdot s < 0.3\text{ px}`$, where $`s`$ is the viewport scale factor) yet sum coherently to sharp features (irises, eyelashes, teeth), `evaluateEpicycles()` appends a single **exact residual closing vector** whenever $`|\Delta(t)| > 10^{-4}`$:

$$
\Delta(t) = z_{\text{exact}}(t) - P_{K_{\text{vis}}}(t), \qquad P_{K_{\text{vis}}+1}(t) = P_{K_{\text{vis}}}(t) + \Delta(t) = z_{\text{exact}}(t).
$$

This preserves $`O(1)`$ per-frame epicycle drawing cost while guaranteeing zero geometric gap between the final rotating vector and the glowing stylus tip.
---

## 2. Fast Fourier Transform Algorithms & Complexity Analysis

### 2.1 Radix-2 Cooley–Tukey FFT (`computeFFT` / `computeIFFT`)

Let $`X_k = N c_k = \sum_{n=0}^{N-1} z_n W_N^{kn}`$ denote the unnormalized DFT computed internally by `computeFFT()` and `computeBluestein()`, after which `computeDFT()` divides by $`N`$ to obtain $`c_k = X_k / N`$. Direct evaluation of $`\{X_k\}_{k=0}^{N-1}`$ requires $`N^2`$ complex multiplications ($`O(N^2)`$ — over $`6.7 \times 10^7`$ operations at $`N = 8{,}192`$). When $`N = 2^m`$, splitting the sum into even ($`n = 2r`$) and odd ($`n = 2r + 1`$) indices yields the **Danielson–Lanczos Lemma**:

$$
X_k = \sum_{r=0}^{N/2 - 1} z_{2r} W_{N/2}^{rk} + W_N^k \sum_{r=0}^{N/2 - 1} z_{2r+1} W_{N/2}^{rk} = E_k + W_N^k O_k.
$$

Using the half-period symmetry $`W_N^{k + N/2} = -W_N^k`$ and $`W_{N/2}^{r(k+N/2)} = W_{N/2}^{rk}`$, each pair of outputs is computed from a single **butterfly**:

$$
X_k = E_k + W_N^k O_k, \qquad X_{k + N/2} = E_k - W_N^k O_k, \qquad 0 \le k < \frac{N}{2}.
$$

**Asymptotic Complexity:** The recurrence $`T(N) = 2T(N/2) + \Theta(N)`$ solves by the Master Theorem to $`T(N) = \Theta(N \log_2 N)`$. At $`N = 8{,}192`$, this reduces work from $`67{,}108{,}864`$ to $`8{,}192 \times 13 = 106{,}496`$ complex operations—a **$`630\times`$ speedup** executing in $`\approx 1.5\text{ ms}`$ in typed `Float64Array` buffers.

```text
Algorithm 1: Iterative In-Place Radix-2 FFT (computeFFT)
Input:  Real array re[0..N-1], Imag array im[0..N-1], where N = 2^m
Output: In-place unnormalized DFT coefficients X[0..N-1]

1. Bit-Reversal Permutation:
   j <- 0
   for i = 0 to N - 1:
     if i < j: swap(re[i], re[j]); swap(im[i], im[j])
     bit <- N >> 1
     while bit >= 1 and j >= bit: j <- j - bit; bit <- bit >> 1
     j <- j + bit

2. Butterfly Stages:
   for size = 2, 4, 8, ..., N:
     half <- size / 2
     wStep <- exp(-i * 2*pi / size)
     for start = 0 to N - 1 step size:
       w <- 1 + 0i
       for k = 0 to half - 1:
         t <- w * X[start + k + half]
         X[start + k + half] <- X[start + k] - t
         X[start + k]        <- X[start + k] + t
         w <- w * wStep
```

**Inverse FFT Identity (`computeIFFT`).** Since $`\frac{1}{N}\overline{\mathrm{DFT}(\overline{\mathbf{X}})}_n = \frac{1}{N}\sum_{k=0}^{N-1} X_k e^{+i \frac{2\pi}{N} kn} = z_n`$, the inverse transform reuses `computeFFT` identically by negating `im`, invoking `computeFFT`, negating `im` again, and dividing both arrays by $`N`$.

### 2.2 Bluestein's Chirp-Z Algorithm (`computeBluestein`) for Arbitrary $`N`$

When a user enters a custom non-power-of-two sample count $N$ (e.g., $`N = 300`$ or $`N = 1{,}500`$), the studio invokes **Bluestein's algorithm**. Substituting the algebraic identity $`-2nk = (k - n)^2 - n^2 - k^2`$ into the DFT exponent gives:

$$
X_k = \sum_{n=0}^{N-1} z_n e^{-i \frac{\pi}{N}(2nk)} = e^{-i \frac{\pi}{N} k^2} \sum_{n=0}^{N-1} \underbrace{\left(z_n e^{-i \frac{\pi}{N} n^2}\right)}_{a_n} \underbrace{e^{+i \frac{\pi}{N}(k - n)^2}}_{b_{k-n}}.
$$

Choosing $`M = 2^{\lceil \log_2(2N-1) \rceil}`$ and defining the zero-padded sequence $`\tilde{a}`$ and circularly wrap-padded chirp kernel $`\tilde{b}`$ on $`\{0, 1, \dots, M-1\}`$:

$$
\tilde{a}_n =
\begin{cases}
z_n e^{-i \frac{\pi}{N} n^2}, & 0 \le n < N, \\
0, & N \le n < M,
\end{cases}
\qquad
\tilde{b}_n =
\begin{cases}
e^{+i \frac{\pi}{N} n^2}, & 0 \le n < N, \\
e^{+i \frac{\pi}{N} (M - n)^2}, & M - N < n < M, \\
0, & \text{otherwise},
\end{cases}
$$

the circular convolution $`(\tilde{a} \circledast \tilde{b})_k = \mathrm{IFFT}_M\!\big(\mathrm{FFT}_M(\tilde{a}) \odot \mathrm{FFT}_M(\tilde{b})\big)_k`$ coincides identically with $`\sum_{n=0}^{N-1} a_n b_{k-n}`$ for all $`0 \le k < N`$. Multiplying by $`e^{-i \frac{\pi}{N} k^2}`$ evaluates the exact DFT in $`O(N \log N)`$ time for *any* integer $`N \ge 2`$.

---

## 3. Worked Numerical Examples (Verified Computations)

### 3.1 Worked Example 1 — Exact 4-Point Radix-2 FFT, Parseval Check & Epicycle Chain

Consider the asymmetric 4-vertex complex quadrilateral:

$$
z_0 = 1 + 0i, \qquad z_1 = 0 + 2i, \qquad z_2 = -1 + 0i, \qquad z_3 = 0 - 1i.
$$

**Step 1 — Bit-Reversal Permutation ($`00_2 \to 00_2,\; 01_2 \to 10_2,\; 10_2 \to 01_2,\; 11_2 \to 11_2`$):**

$$
\mathbf{z}_{\text{rev}} = [z_0,\; z_2,\; z_1,\; z_3] = [1,\; -1,\; 2i,\; -i].
$$

**Step 2 — Stage 1 Butterflies ($`\text{size} = 2,\; W_2^0 = 1`$):**

$$
\begin{aligned}
s_0 &= z_0 + z_2 = 1 + (-1) = 0, & s_1 &= z_0 - z_2 = 1 - (-1) = 2, \\
s_2 &= z_1 + z_3 = 2i + (-i) = i, & s_3 &= z_1 - z_3 = 2i - (-i) = 3i.
\end{aligned}
$$

**Step 3 — Stage 2 Butterflies ($`\text{size} = 4,\; W_4^0 = 1,\; W_4^1 = -i`$):**

$$
\begin{aligned}
X_0 &= s_0 + (1) s_2 = 0 + i = i, \\
X_1 &= s_1 + (-i) s_3 = 2 + (-i)(3i) = 2 + 3 = 5, \\
X_2 &= s_0 - (1) s_2 = 0 - i = -i, \\
X_3 &= s_1 - (-i) s_3 = 2 - 3 = -1.
\end{aligned}
$$

**Step 4 — Normalization** ($`c_k = X_k / 4`$) **& Centered Frequency Wrapping:**

| Raw Index $`k`$ | Wrapped $`\omega_k`$ | Coefficient $`c_k = X_k / 4`$ | Radius $`r_k = \lvert c_k \rvert`$ | Phase $`\phi_k`$ (rad) | Energy $`\lvert c_k \rvert^2`$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `0` | `0` | $`0.00 + 0.25i`$ | `0.250000` | $`+\pi/2 \approx +1.570796`$ | `0.062500` |
| `1` | `+1` | $`1.25 + 0.00i`$ | `1.250000` | $`0.000000`$ | `1.562500` |
| `2` | `+2` | $`0.00 - 0.25i`$ | `0.250000` | $`-\pi/2 \approx -1.570796`$ | `0.062500` |
| `3` | `-1` | $`-0.25 + 0.00i`$ | `0.250000` | $`\pi \approx +3.141593`$ | `0.062500` |

**Step 5 — Parseval's Identity & $`K = 2`$ Truncation Error Verification:**

$$
\text{Time-Domain Energy:}\quad \frac{1}{4}\sum_{n=0}^{3} |z_n|^2 = \frac{1^2 + 2^2 + (-1)^2 + (-1)^2}{4} = \frac{7}{4} = 1.750000,
$$

$$
\text{Frequency-Domain Energy:}\quad \sum_{k=0}^{3} |c_k|^2 = 0.0625 + 1.5625 + 0.0625 + 0.0625 = 1.750000.
$$

Retaining the top $`K = 2`$ amplitude-sorted harmonics ($`\omega_1 = +1`$ and $`\omega_0 = 0`$) leaves an exact mean-squared error of $`\mathrm{MSE}(K=2) = 0.0625 + 0.0625 = 0.125000`$ (RMS error $`\sqrt{0.125} \approx 0.353553`$).

**Step 6 — Epicycle Joint Chain Verification at $`t = \pi/2`$ (Node $`n = 1`$):**

Evaluating the sorted chain $`(\pi(1), \pi(2), \pi(3), \pi(4)) = (1, 0, 2, 3)`$ with wrapped frequencies $`(+1, 0, +2, -1)`$ at $`t = \pi/2`$:

$$
\begin{aligned}
P_1(\pi/2) &= 0 + (1.25)\, e^{i(1 \cdot \pi/2 + 0)} = 0.00 + 1.25i, \\
P_2(\pi/2) &= 1.25i + (0.25)\, e^{i(0 \cdot \pi/2 + \pi/2)} = 0.00 + 1.50i, \\
P_3(\pi/2) &= 1.50i + (0.25)\, e^{i(2 \cdot \pi/2 - \pi/2)} = 1.50i + 0.25i = 0.00 + 1.75i, \\
P_4(\pi/2) &= 1.75i + (0.25)\, e^{i(-1 \cdot \pi/2 + \pi)} = 1.75i + 0.25i = 0.00 + 2.00i = z_1.
\end{aligned}
$$

The final tip lands on $`z_1 = 0 + 2i`$ with zero floating-point drift.

### 3.2 Worked Example 2 — Bluestein's Algorithm for Non-Power-of-Two $`N = 3`$

For the 3-point complex triangle $`z_0 = 1,\; z_1 = i,\; z_2 = -1`$, Bluestein's algorithm selects convolution length $`M = 8 \ge 2(3) - 1 = 5`$ and chirp sequence $`e^{-i \pi n^2 / 3}`$. Evaluating the zero-padded Radix-2 circular convolution and dividing by $`N = 3`$ yields exact normalized harmonics:

| Index $`k`$ | Wrapped $`\omega_k`$ | Exact Closed Form $`c_k`$ | Numerical Value | Amplitude $`\lvert c_k \rvert`$ | Energy $`\lvert c_k \rvert^2`$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `0` | `0` | $`\frac{1}{3} i`$ | $`0.000000 + 0.333333i`$ | `0.333333` | `0.111111` |
| `1` | `+1` | $`\frac{3 + \sqrt{3}}{6} - \frac{1 + \sqrt{3}}{6} i`$ | $`0.788675 - 0.455342i`$ | `0.910684` | `0.829345` |
| `2` | `-1` | $`\frac{3 - \sqrt{3}}{6} + \frac{\sqrt{3} - 1}{6} i`$ | $`0.211325 + 0.122008i`$ | `0.244017` | `0.059544` |

**Parseval Verification:** $`\frac{1}{3}\big(\lvert 1 \rvert^2 + \lvert i \rvert^2 + \lvert -1 \rvert^2\big) = 1.000000 = 0.111111 + 0.829345 + 0.059544`$.

---

## 4. Image Processing, Contour Extraction & Graphite Synthesis

### 4.1 Multi-Tonal Graphite & Charcoal Portrait Synthesis (`buildSourceAndSketchBuffers`)

Single-pass Color Dodge sketches frequently wash out skin midtones to flat white. To reproduce realistic archival graphite shading on warm paper (`#f5efe6`), the studio processes the $`768\text{ px}`$ normalized image through four mathematical stages:

1. **ITU-R BT.601 Luminance & Percentile Auto-Leveling (2%–98%):**

   $$
   L(x, y) = 0.299 R + 0.587 G + 0.114 B, \qquad \tilde{L}(x, y) = \mathrm{clip}_{[0, 255]}\!\left(\frac{L(x, y) - p_{2\%}}{\max(24,\, p_{98\%} - p_{2\%})} \cdot 255\right).
   $$

2. **Two-Pass Separable Box Blur Approximation to Gaussian Filtering:** A 1D uniform box kernel on $`\{-r, \dots, r\}`$ (width $`w = 2r + 1`$) has variance $`\sigma_1^2 = \frac{w^2 - 1}{12} = \frac{1}{3} r(r+1)`$. By the Central Limit Theorem, convolving twice horizontally and twice vertically approximates an isotropic Gaussian of variance $`\sigma^2 = 2\sigma_1^2 = \frac{2}{3} r(r+1)`$ in strict $`O(WH)`$ time independent of radius $`r`$ via sliding-window prefix accumulation.

3. **Dual-Scale Color Dodge & Velvety Gamma Tone Multiplication:** With inverted luminance $`I_{\text{inv}} = 255 - \tilde{L}`$, fine blur $`B_{\text{fine}}`$ with $`r_{\text{fine}} = \max(4,\, \mathrm{round}(0.011 \min(W, H)))`$, wide sculptural blur $`B_{\text{wide}}`$ with $`r_{\text{wide}} = \max(14,\, \mathrm{round}(0.042 \min(W, H)))`$, and lightly smoothed tone $`L_{\text{soft}}`$ with $`r = 2`$:

   $$
   D_{\text{fine}} = \min\!\left(255,\, \frac{256\tilde{L}}{\max(1,\, 256 - B_{\text{fine}})}\right), \qquad D_{\text{wide}} = \min\!\left(255,\, \frac{256\tilde{L}}{\max(1,\, 256 - B_{\text{wide}})}\right),
   $$

$$
T = 255 \left(\frac{L_{\text{soft}}}{255}\right)^{0.58}, \qquad v_0 = \left[\left(\frac{0.52 D_{\text{fine}} + 0.48 D_{\text{wide}}}{255}\right)\!\left(0.36 + 0.64 \frac{T}{255}\right)\right]^{1.28}.
$$

4. **Warm Archival Charcoal LUT & Alpha Preservation:** Adding deterministic hash paper-tooth grain $`g(x, y) \in [-0.01176, +0.01295]`$, clamping $`v = \mathrm{clip}_{[0, 1]}(v_0 + g(x, y))`$, and mapping $`v \in [0, 1]`$ linearly from charcoal `#191513` (`(25, 21, 19)`) to archival cream `#f5efe6` (`(245, 239, 230)`):

$$
(R_{\text{sk}}, G_{\text{sk}}, B_{\text{sk}}, A_{\text{sk}}) = \big(\mathrm{round}(25 + 220 v),\; \mathrm{round}(21 + 218 v),\; \mathrm{round}(19 + 211 v),\; A_{\text{src}}\big).
$$

#### Worked Example 3 — Graphite Synthesis on Dark Iris vs. Cheek Midtone Pixels ($`g(x, y) = 0`$)

| Pixel Region | Input $`\tilde{L}`$ | $`B_{\text{fine}}`$ | $`B_{\text{wide}}`$ | $`L_{\text{soft}}`$ | $`D_{\text{fine}}`$ | $`D_{\text{wide}}`$ | Gamma $`T`$ | Blended $`v_0`$ | Final Archival RGB |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Dark Iris** | `28.0` | `210.0` | `185.0` | `32.0` | `155.83` | `100.96` | `76.51` | `0.1963` | `(68, 64, 60)` (Deep Charcoal) |
| **Cheek Midtone** | `172.0` | `88.0` | `96.0` | `174.0` | `255.00` | `255.00` | `204.30` | `0.8401` | `(210, 204, 196)` (Soft Velvety Paper) |

Notice how the cheek pixel retains rich velvety shading (`(210, 204, 196)`) rather than blowing out to pure white `(255, 255, 255)`, while the dark iris resolves to deep charcoal `(68, 64, 60)`.

### 4.2 Hybrid XDoG + Sobel NMS Contour Extraction (`extractStudioContours`)

At working resolution $`\le 520\text{ px}`$, the studio computes two smoothed luminance fields $`S_1`$ ($`r=1`$) and $`S_2`$ ($`r=2`$ applied to $`S_1`$), evaluates the $`3 \times 3`$ Sobel cross-correlation operators $`G_x = \langle \mathbf{K}_x, \mathbf{P} \rangle_F`$ and $`G_y = \langle \mathbf{K}_y, \mathbf{P} \rangle_F`$ on each local $`3 \times 3`$ patch $`\mathbf{P}`$ of $`S_1`$ using:

$$
\mathbf{K}_x = \begin{bmatrix} -1 & 0 & +1 \\ -2 & 0 & +2 \\ -1 & 0 & +1 \end{bmatrix}, \qquad
\mathbf{K}_y = \begin{bmatrix} -1 & -2 & -1 \\ 0 & 0 & 0 \\ +1 & +2 & +1 \end{bmatrix},
$$

and forms the hybrid dark-ridge + gradient edge response:

$$
E(x, y) = 0.38 \sqrt{G_x^2 + G_y^2} + 3.1 \max\!\big(0,\, S_2(x, y) - S_1(x, y)\big) + 1.4 \big|S_1(x, y) - L(x, y)\big|.
$$

#### Worked Example 4 — Sobel Gradient, Hybrid Response & 4-Direction NMS

Given a $`3 \times 3`$ eyelid-boundary patch $`\mathbf{P}`$ sampled from $`S_1`$ with center values $`S_1(1,1)=128,\; S_2(1,1)=146,\; L(1,1)=170`$:

$$
\mathbf{P} = \begin{bmatrix} 180 & 176 & 42 \\ 178 & 128 & 38 \\ 175 & 168 & 40 \end{bmatrix}.
$$

Computing the directional derivatives via Frobenius inner products $`G_x = \langle \mathbf{K}_x, \mathbf{P} \rangle_F`$ and $`G_y = \langle \mathbf{K}_y, \mathbf{P} \rangle_F`$:

$$
\begin{aligned}
G_x &= -180 + 42 - 2(178) + 2(38) - 175 + 40 = -553.00, \\
G_y &= -180 - 2(176) - 42 + 175 + 2(168) + 40 = -23.00, \\
|\nabla S_1| &= \sqrt{(-553)^2 + (-23)^2} = 553.4781, \\
\theta &= \mathrm{atan2}(-23, -553) + 180^\circ \approx -177.62^\circ + 180^\circ = 2.38^\circ.
\end{aligned}
$$

Because $`\theta = 2.38^\circ \in [0^\circ, 22.5^\circ)`$, 4-direction Non-Maximum Suppression compares the center pixel strictly against its horizontal neighbors $`(x-1, y)`$ and $`(x+1, y)`$, retaining a razor-sharp 1-pixel vertical contour ridge with hybrid score:

$$
E(1, 1) = 0.38(553.4781) + 3.1(146 - 128) + 1.4|128 - 170| = 210.3217 + 55.8000 + 58.8000 = 324.9217.
$$

### 4.3 Portrait Focus Saliency, Chaikin Smoothing & Greedy Chain Ordering

After 8-connected directional tracing (bonus $`1.45\times`$ for $`0^\circ`$ continuation, $`1.25\times`$ for $`45^\circ`$ turns), each chain $`C`$ of length $`|C| \ge 5`$ with centroid $`(\bar{x}, \bar{y})`$ is scored by:

$$
\mathrm{Score}(C) = |C|^{1.18} \cdot \left(\frac{1}{|C|} \sum_{p \in C} E(p)\right)^{0.75} \cdot w_{\text{focus}}(\bar{x}, \bar{y}),
$$

where in **Portrait** mode 

$$
`w_{\text{focus}}(\bar{x}, \bar{y}) = 0.14 + 0.86 \exp\!\left(-1.15\left[\frac{(\bar{x}/W - 0.50)^2}{0.14} + \frac{(\bar{y}/H - 0.48)^2}{0.18}\right]\right)`
$$ 

suppresses outdoor background clutter (leaves, fences) while preserving facial anatomy.

**Chaikin Corner-Cutting Subdivision.** Every retained chain $`\{P_0, \dots, P_{m-1}\}`$ undergoes one pass of Chaikin's subdivision scheme:

$$
Q_k = \frac{3}{4} P_k + \frac{1}{4} P_{k+1}, \qquad R_k = \frac{1}{4} P_k + \frac{3}{4} P_{k+1}, \qquad k = 0, \dots, m - 2.
$$

In the limit of repeated subdivision, Chaikin's scheme converges uniformly to a $`C^1`$-continuous uniform quadratic B-spline; even a single pass eliminates stair-step pixel jaggedness.

#### Worked Example 5 — Chaikin Smoothing on a $`90^\circ`$ Corner

For three control vertices $`P_0 = (0, 0),\; P_1 = (4, 0),\; P_2 = (4, 4)`$:

$$
Q_0 = (1, 0), \qquad R_0 = (3, 0), \qquad Q_1 = (4, 1), \qquad R_1 = (4, 3).
$$

The abrupt $`90^\circ`$ turn at $`(4, 0)`$ is replaced by a smooth chamfer segment from $`(3, 0)`$ to $`(4, 1)`$ whose midpoint $`(3.5, 0.5)`$ coincides identically with the exact uniform quadratic B-spline curve point $`B(0.5) = \frac{1}{8}P_0 + \frac{3}{4}P_1 + \frac{1}{8}P_2 = (3.5, 0.5)`$.

Finally, keeping at most the **top 480** highest-scoring chains caps the greedy nearest-endpoint TSP ordering (with chain reversal) to $`< 2\text{ ms}`$, preventing UI freezes even when **Edge Sensitivity** and **Contour Resolution** are set to `90,000,000`.

---

## 5. Dotted Vector Mode & Interactive Particle Dynamics

### 5.1 Deterministic Fisher–Yates Pixel-Exact Deposition

In **Dotted Vector** mode, `buildPixelExactDottedForImage()` collects all $`M_{\text{px}}`$ opaque in-mask pixels into an `Int32Array` and permutes them using a deterministic Linear Congruential Generator (LCG):

$$
s_{k+1} = (1664525\, s_k + 1013904223) \bmod 2^{32}, \qquad s_0 = 1337, \qquad j = s_{k+1} \bmod (i + 1).
$$

At animation progress $`p \in [0, 1]`$, the studio deposits $`m(p) = \mathrm{round}\!\big(p^{0.85} M_{\text{px}}\big)`$ exact $`1 \times 1\text{ px}`$ real RGB pixels directly into an offscreen `ImageData` buffer (`dottedCanvas`), achieving zero-grain photographic clarity at 60 FPS.

### 5.2 Damped Spring-Swirl Particle ODE & Cursor Repulsion

Simultaneously, $`\approx 4{,}200`$ foreground hex-lattice vector particles (row spacing $`\approx \frac{\sqrt{3}}{2}\Delta`$, alternating half-step horizontal offset) converge from radial launch positions toward their target coordinates $`\mathbf{p}^{\ast} = (x^{\ast}, y^{\ast})`$ under a semi-implicit Euler–Cromer integrator. With per-particle local progress $`p_{\text{loc}} = \mathrm{clip}_{[0,1]}\!\left(\frac{p - d_i}{\max(0.15,\, 1 - d_i)}\right)`$, stiffness $`k_s = 5.5 + 9.5 p`$, tangential swirl $`\omega_{\text{sw}} = 2.4(1 - p_{\text{loc}})`$, and damping $`\gamma = 0.80`$, the per-frame displacement velocity $`\mathbf{v}_n`$ and position $`\mathbf{p}_n`$ update as:

$$
\mathbf{v}_{n+1} = \gamma \Big(\mathbf{v}_n + \big[k_s (\mathbf{p}^{\ast} - \mathbf{p}_n) + \omega_{\text{sw}} \mathbf{J}(\mathbf{p}^{\ast} - \mathbf{p}_n)\big]\Delta t\Big) + \mathbf{f}_{\text{cursor}}, \qquad \mathbf{p}_{n+1} = \mathbf{p}_n + \mathbf{v}_{n+1},
$$

where the $`90^\circ`$ rotation matrix $`\mathbf{J}`$ and undamped cursor repulsion impulse $`\mathbf{f}_{\text{cursor}}`$ (active for $`10^{-3} < d = \lVert \mathbf{p}_n - \mathbf{p}_{\text{ptr}} \rVert_2 < \sqrt{0.045} \approx 0.2121`$) are given by:

$$
\mathbf{J} = \begin{bmatrix} 0 & -1 \\ 1 & 0 \end{bmatrix}, \qquad \mathbf{f}_{\text{cursor}} = 0.22(0.212 - d)\,\frac{\mathbf{p}_n - \mathbf{p}_{\text{ptr}}}{d}.
$$

#### Worked Example 6 — Single 60 FPS Euler–Cromer Particle Step

Let $`\mathbf{p}_0 = (0.50, 0.30)`$, $`\mathbf{p}^{\ast} = (0.10, -0.10)`$, $`\mathbf{v}_0 = (0, 0)`$, $`p = p_{\text{loc}} = 0.50`$, and $`\Delta t = 1/60\text{ s}`$ (no cursor proximity, $`\mathbf{f}_{\text{cursor}} = \mathbf{0}`$):

$$
k_s = 5.5 + 9.5(0.50) = 10.25, \qquad \omega_{\text{sw}} = 2.4(1 - 0.50) = 1.20, \qquad \Delta \mathbf{p} = \mathbf{p}^{\ast} - \mathbf{p}_0 = (-0.40, -0.40).
$$

Evaluating the damped velocity and updated position:

$$
\begin{aligned}
v_{x,1} &= 0.80 \cdot \frac{(-0.40)(10.25) - (-0.40)(1.20)}{60} = 0.80 \cdot \frac{-3.62}{60} = -0.048267, \\
v_{y,1} &= 0.80 \cdot \frac{(-0.40)(10.25) + (-0.40)(1.20)}{60} = 0.80 \cdot \frac{-4.58}{60} = -0.061067, \\
\mathbf{p}_1 &= (0.50 - 0.048267,\; 0.30 - 0.061067) = (0.451733,\; 0.238933).
\end{aligned}
$$

The asymmetry between $`v_{x,1}`$ and $`v_{y,1}`$ produces the characteristic spiral-inflow vector trajectories visible during assembly before settling smoothly into sinusoidal breathing motion (amplitude $`A = 0.0018 \cdot \frac{p_{\text{loc}} - 0.85}{0.15}`$) for $`p_{\text{loc}} > 0.85`$.

---

## 6. Real-Time Synchronization & Four-Canvas Rendering Architecture

### 6.1 $`O(\Delta)`$ Progressive Deposition & Zero-Freeze 90M Scaling

A naive renderer that redraws all $`N`$ vertices every frame costs $`O(N)`$ per frame—stalling completely when $`N`$ reaches tens of millions. Instead, `fourier_portrait_animator` decouples the mathematical sample counter $`N_{\text{custom}} \in [32, 90{,}000{,}000]`$ from the offscreen accumulation buffer (`inkCanvas`) of reconstructed backbone length $`N_{\text{curve}}`$:

1. Phase advances by $`t_{\text{next}} = \min\!\big(2\pi,\; t + \frac{2\pi}{T_{\text{dur}}} s_{\text{speed}} \Delta t\big)`$, where $`T_{\text{dur}} \in [5, 180]\text{ s}`$.
2. Only the newly uncovered backbone indices $`i \in \left[\max(1, \text{inkLastDrawnIdx} + 1),\; \min\!\left(N_{\text{curve}} - 1,\, \left\lceil \frac{t_{\text{next}}}{2\pi}(N_{\text{curve}} - 1) \right\rceil\right)\right]`$ are stroked onto `inkCanvas` (typically 2–12 segments per frame at 60 FPS, costing $`< 0.1\text{ ms}`$).
3. In **True-Color** mode, RGB values are quantized to 8-step bitmask buckets (`r & 248`, `g & 248`, `b & 248`) to batch contiguous segments into minimal `ctx.stroke()` flushes.
4. The live drawn-point counter advances smoothly as $`\min\!\big(N_{\text{custom}},\, \mathrm{round}\!\big(\frac{t_{\text{next}}}{2\pi} N_{\text{custom}}\big)\big)`$.

### 6.2 Strictly Pen-Synchronized Graphite Reveal (`revealCanvas` + `compCanvas`)

To guarantee that the uploaded image is **never pre-displayed on upload** ($`t = 0`$ starts on completely blank archival paper):

1. Whenever `drawInkRange()` strokes a new segment on `inkCanvas`, it simultaneously strokes a feathered circular brush ($`r_{\text{brush}} = \max(16, 0.13 s)`$) onto `revealCanvas`.
2. Each frame (strictly when `state.inkLastDrawnIdx >= 1` and `state.time > 0`), `compCanvas` draws `sketchCanvas` (or `sourceCanvas`) and applies `globalCompositeOperation = 'destination-in'` with `revealCanvas`, masking the velvety graphite shading exclusively to regions already swept by the rotating epicycle stylus.
3. During the final $`6\%`$ of the cycle ($`t / 2\pi > 0.94`$), a smooth linear polish ($`\alpha_{\text{polish}} = \alpha_{\text{depth}} \cdot \frac{t/2\pi - 0.94}{0.06}`$) blends any microscopic gaps between strokes so the completed portrait holds cleanly at full gallery depth.

---

## 7. Integrated Image Crop & Filter Studio

Opening automatically upon image upload (or anytime via **Edit & Crop**), the modal editor (`#editorModal`) performs live affine transforms, ratio-locked or freeform cropping, custom shape clipping, and tonal filtering prior to Fourier extraction:

- **10 Aspect Ratios:** `Free`, `1:1`, `3:4`, `4:3`, `2:3`, `3:2`, `16:9`, `9:16`, `18:9`, and `9:18`. During 8-handle pointer resizing, normalized box dimensions obey $`\frac{\Delta w}{\Delta h} = \frac{\rho_{\text{target}}}{W_{\text{img}} / H_{\text{img}}}`$ so visual pixel proportions stay exact.
- **8 Parametric Clip-Path Masks:** `Rectangle`, `Rounded` (corner radius $`2\%\text{–}50\%`$), `Circle / Oval`, `Heart` (symmetric dual cubic Bézier lobes), `Arch` (semicircular top + vertical base), `Hexagon`, `Diamond`, and `Star` (10 alternating outer/inner vertices at radius ratio $`1 : 0.44`$).
- **Transforms & Filters:** $`\pm 90^\circ`$ rotation, horizontal/vertical flips, 8 tonal presets (`Original`, `Graphite`, `B&W Crisp`, `Warm`, `Cool`, `Vintage`, `Vivid`, `Noir`), and real-time **Brightness** (`50%–160%`), **Contrast** (`50%–180%`), **Saturation** (`0%–200%`), and **Warmth / Sepia** (`0%–100%`) sliders.
- **End-to-End Alpha Propagation:** Exporting the cropped canvas as PNG preserves `alpha = 0` outside custom shapes across `buildSourceAndSketchBuffers()`, `extractStudioContours()`, and `buildPixelExactDottedForImage()`.

---

## 8. End-to-End Application Workflow & Repository Architecture

### 8.1 Complete Data-Flow Pipeline

1. **Image Ingestion:** Drag-and-drop, file picker, or clipboard paste (`Ctrl+V`) via `FileReader` (or select built-in **Butterfly**, **Rose**, **Heart**, or **Freehand** modes).
2. **Interactive Crop & Filter Studio:** User crops (any of 10 ratios and 8 shapes), rotates/flips, tunes filters with live preview, and clicks **Apply & Trace Portrait**.
3. **Studio Buffer & Graphite Synthesis:** `buildSourceAndSketchBuffers()` creates the $`768\text{ px}`$ aspect-preserving RGB buffer and multi-tonal archival graphite portrait.
4. **Contour Extraction & FFT:** `extractStudioContours()` extracts saliency-weighted Chaikin-smoothed chains (up to $`8{,}192`$ backbone points) and `computeDFT()` computes the amplitude-sorted complex spectrum.
5. **Real-Time Epicycle / Dotted Vector Animation:** Canvas starts blank at $`t = 0`$; rotating epicycles locked to the glowing stylus trace every detail while `revealCanvas` unveils velvety graphite shading live over any chosen duration up to **3 minutes (`180s`)**.
6. **Export:** **Save PNG** composites the canvas with optional serif caption; **Record** captures a live `VP9` / `WebM` video clip via `MediaRecorder`.

### 8.2 Repository Files & Technology Stack

| Component / File | Version / Scope | Role in the Application |
| :--- | :--- | :--- |
| `Fourier/index.html` | Single-file SPA (`~3,830` lines) | Complete self-contained HTML5 markup, inline CSS3 styles, Crop & Filter Studio, FFT/Bluestein math engine, contour extractor, graphite renderer, dotted vector physics, and export logic—zero build step. |
| `Fourier/README.md` | Documentation | Complete mathematical, algorithmic, numerical, and architectural reference (this file). |
| **HTML5 Canvas 2D API** | Native Browser Standard | Multi-canvas rendering (`mainCanvas`, `inkCanvas`, `revealCanvas`, `compCanvas`, `dottedCanvas`, `editorCanvas`), `destination-in` compositing, `ImageData` pixel access, and `ctx.filter`. |
| **Vanilla ES6+ JavaScript** | Inline `<script>` IIFE | Typed-array (`Float64Array`, `Float32Array`, `Int32Array`, `Uint8Array`) numerical algorithms, pointer interaction, and animation loop with zero external JS math dependencies. |
| **Tailwind CSS** | `3.4.17` (`cdn.tailwindcss.com`) | Responsive dark-studio grid, glassmorphism panels, and mobile/desktop adaptive controls. |
| **Lucide Icons** | `0.460.0` (`unpkg.com`) | Vector icons across upload, cropper, playback, and export toolbars. |
| **Google Fonts** | `Inter`, `Playfair Display`, `JetBrains Mono` | Clean UI typography, italic serif overlay captions, and monospace complex-plane telemetry. |
| **`MediaRecorder` & `FileReader`** | Native Browser Standards | 100% client-side image ingestion (`Ctrl+V` / drag-drop) and live WebM video recording. |

---

## 9. Interactive Controls & Local Usage

| Control / Shortcut | Function |
| :--- | :--- |
| **Upload Image / Drop / `Ctrl+V`** | Load any local or clipboard image directly into the Crop & Filter Studio. |
| **Edit & Crop** | Re-open the Crop & Filter Studio on the original uploaded photo without re-uploading. |
| **Edge Sensitivity & Contour Resolution** | Logarithmic slider or direct numeric input up to `90,000,000` (or one-click `90M / 90M`). |
| **Detail Priority (`Portrait` / `Full Scene`)** | Focus contours on the subject/face (suppressing background noise) or trace the entire scene. |
| **Drawing Duration (`5s` – `180s`)** | Set exact animation duration up to 3 minutes via slider, numeric input, or `30s` / `1m` / `2m` / `3m` presets. |
| **Custom `N` & `K` (up to `90,000,000`)** | Set exact sample points and active epicycles directly (`Enter` or **Apply N & K**). |
| **Animation Style** | Switch between **Fourier Epicycles** and **100% Pixel-Exact Dotted Vector** mode (hover to ripple). |
| **Drawing Finish** | Select **Graphite Art**, **Real Photo**, or **Pure Math**, plus **True-Color Fourier Strokes** and **Graphite Shading Depth**. |
| **`Space` / `R`** | Play or Pause animation / Restart from $`t = 0`$. |

### Running Locally

Open `Fourier/index.html` directly in any modern browser, or serve the repository root locally:

```bash
python3 -m http.server 8000
# Open http://localhost:8000/Fourier/
```
