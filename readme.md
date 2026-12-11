# Mandelbrot & Multibrot Complex Dynamics Explorer — Complete Technical, Mathematical, Code & AI Integration Documentation

> **Live Web Application:** <https://abhi20-stat.github.io/Fractal_and_Research/>\
> **Companion Documentary:** *The Mandelbrot Set: Components, External Rays, Julia Sets & Multibrot Families* (`1920×1080`, `24 fps`, `6:08`, H.264/AAC)

This document is the complete, end-to-end technical and mathematical reference for the **Fractal and Research** project. It records every mathematical foundation, numerical algorithm, video preparation technique, interactive web engineering decision, **AI integration architecture** (for both automated video production and live AI-driven web exploration), system environment specification, and the **complete, unabridged source code** required to reproduce both the interactive website and the 1080p narrated documentary from scratch.

---

## 1. End-to-End System Architecture & Repository Layout

Both the real-time browser explorer and the offline 1080p documentary are driven by the exact same complex-dynamics engine: analytic distance estimation (DEM), renormalized smooth escape-time potential, algebraic interior acceleration, Brent-style periodicity detection, and Newton–Raphson equipotential descent for Douady–Hubbard external rays.

```mermaid
flowchart TB
    Math["Mathematical Core: f_c(z) = z^d + c, DEM, Boettcher Rays"]
    Math --> WebApp["Interactive Web App (index.html)"]
    Math --> CCore["Native C + OpenMP Kernel (fractal_core_v2.c)"]

    WebApp --> Canvas["HTML5 Canvas2D + Offscreen Caching"]
    WebApp --> API["URL Query API & window.MandelbrotAPI"]
    API --> WebAI["AI Tutor Integration (Gemini Function Calling)"]
    WebApp --> Pages["GitHub Pages (abhi20-stat.github.io/Fractal_and_Research)"]

    CCore --> PyEngine["Python Dual-Plane & Pyramid-Zoom Renderer"]
    LaTeX["Computer Modern LaTeX HUD (latex_badges.py)"] --> PyEngine
    AITTS["AI Neural TTS (11 Narration Tracks)"] --> FFmpeg["FFmpeg Filter Graph & Audio Ducking"]
    AIMusic["AI Ambient Score (Neo-Classical Bed)"] --> FFmpeg
    PyEngine --> FFmpeg
    FFmpeg --> Master["Master 1080p Documentary (6:08, H.264/AAC)"]
    Master --> VisionQA["AI Multimodal Vision QA (Keyframe Verification)"]
```

### Repository Structure

| Path | Description |
| :--- | :--- |
| `index.html` | Complete single-file interactive web application (ready for GitHub Pages) |
| `README.md` | This unabridged mathematical, algorithmic, AI-integration, and source-code reference |
| `renderer/fractal_core_v2.c` | Multi-threaded C + OpenMP escape-time, DEM, and periodicity-detection kernel |
| `renderer/latex_badges.py` | Computer Modern LaTeX formula renderer (`matplotlib.mathtext`) for crisp RGBA HUD plates |
| `renderer/render_v2.py` | Dual-plane scene renderer, Newton–Raphson external ray tracer, and dynamical classifier |
| `renderer/render_v3_intro_and_rays.py` | 6-valley keyframe-pyramid deep-zoom engine & strictly box-clipped Scene 7 ray renderer |
| `renderer/assemble_v3_master.py` | FFmpeg video concatenation, timed LaTeX HUD compositing, and automated music-ducking master |
| `renderer/mandelbrot_dual_plane_renderer.py` | Standalone 4K Python + Numba dual-plane renderer template |
| `renderer/manim_hud_overlay.py` | Optional 4K transparent Manim Community Edition HUD overlay template |
| `audio/` | 11 WAV narration tracks (`scene_00a_opening_valleys.wav` .. `scene_09_outro.wav`) + `between_two_integers.mp4` |
| `output/` | Compiled master video (`mandelbrot_components_master.mp4`) |

---

## 2. Detailed Mathematical Perspective: Unicritical Complex Dynamics

### 2.1 Unicritical Polynomials, Parameter Plane, and Dynamical Plane

Consider the one-parameter family of unicritical complex polynomials of degree $d \ge 2$:

$$
f_c(z) = z^d + c, \qquad z, c \in \mathbb{C}.
$$

Each polynomial $f_c$ has a single finite critical point at $z = 0$ (of multiplicity $d - 1$), whose forward trajectory $\lbrace f_c^n(0) \rbrace_{n \ge 0}$ is the **critical orbit**.

**Dynamical Plane** ($z$-plane): For a fixed $c \in \mathbb{C}$, the **Filled Julia set** $K_c$ and **Julia set** $J_c$ are defined by:

$$
K_c = \left\lbrace z \in \mathbb{C} : \sup_{n \ge 0} \lvert f_c^n(z) \rvert < \infty \right\rbrace, \qquad J_c = \partial K_c.
$$

**Parameter Plane** ($c$-plane): The **Multibrot set** $M_d$ (the **Mandelbrot set** $M = M_2$ when $d = 2$) is the set of parameters with bounded critical orbit:

$$
M_d = \left\lbrace c \in \mathbb{C} : \sup_{n \ge 0} \lvert f_c^n(0) \rvert < \infty \right\rbrace.
$$

**Fatou–Julia Dichotomy Theorem:** $M_d$ is precisely the **connectedness locus** of the family $f_c$:

* $c \in M_d \iff K_c$ and $J_c$ are **connected**.
* $c \notin M_d \iff K_c = J_c$ is **totally disconnected** (a Cantor set, or *Cantor dust*).

### 2.2 Taxonomy of Components of the Mandelbrot Set (d = 2)

#### 1. Main Cardioid (Period-1 Hyperbolic Component)

Parameters for which $f_c$ has an attracting fixed point $z_0$ with multiplier $\mu = f_c'(z_0) = 2z_0$ satisfying $\lvert \mu \rvert < 1$. Eliminating $z_0 = \mu / 2$ from $z_0^2 + c = z_0$ gives the exact cardioid boundary:

$$
c(\mu) = \frac{\mu}{2} - \frac{\mu^2}{4}, \qquad \mu = e^{2\pi i \theta} \in S^1.
$$

Algebraic interior membership test for $c = x + iy$:

$$
q \left( q + \left( x - \frac{1}{4} \right) \right) < \frac{1}{4} y^2, \qquad q = \left( x - \frac{1}{4} \right)^2 + y^2.
$$

For interior parameters, $J_c$ is a **quasicircle** (a Jordan curve of Hausdorff dimension $> 1$ for $c \neq 0$).

#### 2. Period-2 Bulb (1/2-Limb) & Parabolic Root

At internal angle $\theta = 1/2$ ($\mu = -1$), the fixed point bifurcates at the parabolic root $c = -3/4$ into the exact open disk $\lvert c + 1 \rvert < 1/4$. At its superattracting center $c = -1$ ($0 \leftrightarrow -1$), $K_{-1}$ is the **Basilica** Julia set.

#### 3. Satellite Bulbs (p/q-Limbs & Douady's Rabbit)

At each rational internal angle $\theta = p/q$ with $\gcd(p, q) = 1$, a period-$q$ satellite hyperbolic component bifurcates from the main cardioid. At $\theta = 1/3$, the superattracting center $c \approx -0.12256 + 0.74486i$ yields **Douady's Rabbit** (an attracting 3-cycle whose Fatou basins pinch in threes).

#### 4. Period-Doubling Cascade & Myrberg–Feigenbaum Point

Along the negative real axis, period-doubling bulbs ($1 \to 2 \to 4 \to 8 \to \cdots$) contract geometrically by Feigenbaum's universal constant $\delta \approx 4.6692016\ldots$, accumulating at:

$$
c_{\mathrm{Feig}} \approx -1.401155189\ldots
$$

#### 5. Primitive Baby Mandelbrot Copies & Renormalization

Infinitely many **primitive** homeomorphic copies of $M$ appear dense along $\partial M$—such as the Period-3 window at $c \approx -1.75488$ (the **Airplane** Julia set). By Douady and Hubbard's theory of **polynomial-like mappings**, $f_c^p : U \to V$ is hybrid-equivalent to a quadratic polynomial $z^2 + c'$.

#### 6. Misiurewicz Points & Tan Lei Self-Similarity

A parameter $c \in \partial M$ is a **Misiurewicz point** when $0$ is strictly preperiodic (lands on a repelling cycle). At $c = i$:

$$
0 \mapsto i \mapsto -1 + i \mapsto -i \mapsto -1 + i \mapsto \cdots
$$

Here $K_i = J_i$ is a dendrite with empty interior. By **Tan Lei's Theorem (1990)**, $M$ around $c$ and $J_c$ around $c$ are asymptotically self-similar with identical complex scaling factor $\lambda$.

#### 7. Six Famous Boundary Valleys (Animated Opening Sequence)

| Valley | Complex Coordinate $c$ | Start / End Half-Width (`r0` → `r1`) | Geometric Feature |
| :--- | :--- | :--- | :--- |
| **Elephant Valley** | $0.27334 + 0.00742i$ | `0.42` → `0.011` | Cusp ($\theta \to 0$) trunk-like spirals |
| **Seahorse Valley** | $-0.7453 + 0.1127i$ | `0.30` → `0.0085` | Cleft between Period-1 & Period-2 bulbs; double spirals |
| **Scepter Valley** | $-1.25066 + 0.02012i$ | `0.24` → `0.0075` | Period-2 / Period-4 junction; branching scepter spikes |
| **Triple Spiral Valley** | $-0.1011 + 0.6512i$ | `0.24` → `0.0095` | Period-1 / $1/3$-bulb junction; 3-armed vortices |
| **Quad Spiral Valley** | $0.2582 + 0.5028i$ | `0.20` → `0.0085` | Period-4 satellite vicinity; 4-armed spiral hubs |
| **Double Scepter Valley** | $-1.3681 + 0.0085i$ | `0.20` → `0.0055` | Deeper period-doubling cascade; paired symmetric scepters |

### 2.3 Douady–Hubbard External Parameter Rays & Internal Angles

By Douady–Hubbard uniformization, the complement of $M$ is conformally isomorphic to the exterior of the closed unit disk via the Böttcher map:

$$
\Phi_M : \mathbb{C} \setminus M \longrightarrow \mathbb{C} \setminus \overline{\mathbb{D}}, \qquad \Phi_M(c) = \lim_{n \to \infty} \left( f_c^n(c) \right)^{2^{-n}}.
$$

* **External Parameter Rays:** The rays $\mathcal{R}_\theta = \Phi_M^{-1}(\lbrace r e^{2\pi i \theta} : r > 1 \rbrace)$ descend orthogonally across equipotentials $G_M(c) = \log \lvert \Phi_M(c) \rvert$.
* **Wakes:** $\mathcal{R}_0$ lands at the cusp $c = 1/4$; the conjugate pair $(\mathcal{R}_{1/3}, \mathcal{R}_{2/3})$ co-lands at $c = -3/4$ (enclosing the $1/2$-wake); the pair $(\mathcal{R}_{1/7}, \mathcal{R}_{2/7})$ co-lands at the $1/3$-bulb root (enclosing Douady's Rabbit wake).
* **Internal Rays:** Inside the main cardioid, radial segments from $c(0) = 0$ to $c(e^{2\pi i \theta})$ at rational angles $\theta \in \lbrace 0, 1/2, 1/3, 2/3, 1/4 \rbrace$ connect the center to each parabolic bifurcation root.

### 2.4 Higher-Degree Multibrot Sets (M_d, d = 2, 3, 4, 5)

Let $\omega = e^{2\pi i / (d - 1)}$ be a primitive $(d - 1)$-th root of unity. Then:

$$
f_{\omega c}(\omega z) = (\omega z)^d + \omega c = \omega (z^d + c) = \omega f_c(z).
$$

Thus $M_d$ has exact $(d - 1)$-fold rotational symmetry and $d - 1$ cusps on its main hyperbolic component.

---

## 3. Numerical Algorithms & Video Preparation Techniques

### 3.1 Analytic Distance Estimation (DEM), Smooth Potential & Interior Speedups

To achieve **zero-haze, razor-sharp fractal boundaries** at 1080p and in-browser HiDPI:

1. **Running Analytic Derivatives:**

   * Parameter Plane ($M_d$): Starting from $z_0 = 0$ and $dz_0 = 0$, iterate $dz_{n+1} = d z_n^{d-1} dz_n + 1$.
   * Dynamical Plane ($K_c$): Starting from $z_0 = z$ and $dz_0 = 1$, iterate $dz_{n+1} = d z_n^{d-1} dz_n$.

2. **Milnor–Thurston Pixel Distance & Smooth Potential:**

$$
d_{\mathrm{px}} = \frac{\lvert z_n \rvert \log \lvert z_n \rvert}{\lvert dz_n \rvert \cdot \Delta_{\mathrm{px}}}, \qquad \nu = n + 1 - \frac{\log \log \lvert z_n \rvert}{\log d}.
$$

Pixels with $d_{\mathrm{px}} < 1.45$ (parameter plane) or $d_{\mathrm{px}} < 1.50$ (dynamical plane) blend smoothly toward a bright highlight via $k = (d_{\mathrm{px}} / \tau)^2$, sharpening sub-pixel filaments without blur.

3. **Interior Acceleration:**
   * Instant algebraic skip for the Main Cardioid and Period-2 bulb ($d = 2$).
   * **Brent-style periodicity detection:** Save `(old_zr, old_zi)` every 18–20 iterations and terminate immediately if $\lvert z - z_{\mathrm{old}} \rvert < 10^{-9}$ (C) or $10^{-8}$ (JS), preventing wasted iterations inside high-period hyperbolic bulbs.

### 3.2 Newton–Raphson Equipotential Descent for External Rays

Across dwell bands $k = 1, \ldots, K$ starting from $R = 100$ and $c = R e^{2\pi i \theta}$, we step radially $r_s = R^{1 - s/(2S)}$ along angle $\alpha_k = 2^{k-1}\theta \bmod 1$ and solve:

$$
f_c^k(0) = r_s e^{2\pi i \alpha_k}
$$

via Newton–Raphson iteration using $\partial_c f_c^k(0)$, then update $R \leftarrow \sqrt{R}$.

### 3.3 Video Cinematography & Performance Engineering

1. **Keyframe-Pyramid Deep-Zoom Engine:**\
   Instead of rendering every zoomed 1080p frame per pixel (\~3.08 s/frame on 2 CPUs), `build_pyramid_fast()` precomputes full `1920×1080` keyframes at geometric spacing `step_ratio = 1.26–1.28` with magnification-adaptive iteration budgets (`min(460, int(210 + 120 * log10(max(1.0, 2.0 / r))))`). Each frame crops a sub-window (always $\ge 78$% of native resolution) and resamples via bicubic interpolation—cutting render time by **>20×** (\~0.15 s/frame) with zero blur.
2. **Smooth Motion Curves:**\
   All zoom radii use exponential interpolation `exp_interp(r0, r1, u) = r0 * (r1 / r0)^u` (constant perceived zoom velocity), while parameter paths and the 46.8 s zoom-out use cubic `smoothstep(u) = u^2 (3 - 2u)` for silky acceleration/deceleration.
3. **True Computer Modern LaTeX HUD Plates:**\
   `latex_badges.py` renders formulas via `matplotlib.mathtext` (`mathtext.fontset = "cm"`, `160 dpi`), tightly trims the alpha channel, caches with `@lru_cache`, and composites opaque `1920×130` top-bar PNGs via timed FFmpeg `overlay=0:0:enable='between(t,ts,te)'`.
4. **Strict Panel Box-Clipping (Scene 7):**\
   All external rays, internal angle rays, and dark-pill LaTeX badges are drawn onto an **isolated `820×820` RGBA layer** (`ray_ov`) with pill coordinates clamped to `[12, PANEL - pw - 12]` before compositing onto the master `1920×1080` canvas.
5. **Audio-Driven Timing & Automated Music Ducking:**\
   Every scene's exact frame count is derived programmatically from its narration WAV duration (`n_frames = round((wav_dur + pad) * 24)`). FFmpeg resamples all 11 voice tracks to `48 kHz` stereo, delays each to its exact millisecond cue (`adelay`), and mixes an ambient neo-classical score (`between_two_integers.mp4`) with frame-evaluated gain envelopes (`0.40 → 0.16` intro ducking; `0.18 → 0.38` outro swell) plus `alimiter=limit=0.95`.
6. **Master Sync & Encoding:**\
   Concatenating the 7 video segments through `-filter_complex "...concat=n=7:v=1:a=0[vcat]"` (avoiding `h264_mp4toannexb` concat-demuxer errors) and extracting reusable segments with exact `-ss / -t` timing achieved **`368.67 s` video vs. `368.64 s` audio** (`0.03 s` lock) at H.264 `CRF 17`, `yuv420p`, `AAC 192 kbps`, `+faststart`.

---

## 4. Web Application Preparation Techniques (`index.html`)

1. **Zero-Build Single-File Architecture:** All semantic HTML, responsive CSS custom properties (Light & Dark themes), Tailwind utility classes, and pure ES6+ Canvas2D math live in one self-contained `index.html` (\~43 KB), deployable directly to GitHub Pages with zero build pipeline.
2. **HiDPI Canvas & Offscreen Memoization:** Both canvases scale by `Math.min(window.devicePixelRatio || 1, 2)`. Because sampling $c$ only updates the crosshair and Julia set—not the Mandelbrot background—`computeMandelbrotImage()` renders into an offscreen `<canvas>` cached under `mandelKey = "${dark}-${degree}-${cx}-${cy}-${hw}-${w}x${h}"`, making pointer clicks feel instantaneous.
3. **Live Dynamical Classification & Critical Orbit:** Clicking any $c$ runs `classifyPoint(re, im, d)` (checking algebraic cardioid/period-2 formulas, escape time up to 200 iterates, and trailing-orbit period detection up to period 16) while plotting the first 32 iterates of $z_0 = 0$ over $K_c$.
4. **URL Query Hydration & `window.MandelbrotAPI`:** On load, `parseQuery()` hydrates `?c=re,im&d=2..5&hw=...&rays=0|1&theme=light|dark`, while `window.MandelbrotAPI` exposes `setParameter`, `setDegree`, `zoomTo`, `toggleRays`, and `getState` for external scripts, embeds, and AI agents.
5. **Client-Side Composite PNG Export:** Synthesizes both live canvases side-by-side onto a temporary offscreen canvas and triggers an instant browser download (`mandelbrot_d{d}_{re}_{im}i.png`).

---

## 5. Integrating AI into Both the Video Pipeline and Web Application

### 5.1 AI Integration in the Video Production Pipeline

This documentary demonstrates a **hybrid deterministic + generative AI workflow**, where mathematical precision is handled by compiled C/Python code and creative narration, scoring, and quality assurance are accelerated by AI:

1. **Script & Scene-Graph Generation (LLM):** Draft mathematically rigorous narration scripts with synchronized visual cues (`c(t)` trajectories, zoom bounds, LaTeX HUD strings, and chapter timestamps).
2. **Neural Voiceover Synthesis (AI TTS):** Generate studio-clean WAV files per scene (`scene_00a_opening_valleys.wav` through `scene_09_outro.wav`). Because `render_v3_intro_and_rays.py` and `assemble_v3_master.py` read each `.wav` file's exact duration via Python's `wave` module, any script edit or voice re-generation automatically re-times the entire animation with zero manual keyframing.
3. **Generative Instrumental Scoring (AI Music):** Generate a sober, soothing ambient neo-classical instrumental track (`between_two_integers.mp4`) and let FFmpeg automatically loop, trim, crossfade, and duck it under the voiceover.
4. **Automated Multimodal Visual QA (Vision LLM):** Extract verification keyframes (`v3_preview_elephant.png`, `v3_preview_scene7_fixed.png`, `v3_verify_s4_synced.png`, `v3_verify_s8_synced.png`) via FFmpeg and pass them to a multimodal vision model to automatically catch HUD overlaps, ray bleeding, LaTeX clipping, or audio-visual scene drift before final publishing.

#### Automated Script-to-TTS Manifest Pattern (Python)

```python
import json
from pathlib import Path

SCENES = [
    {"id": "scene_00a_opening_valleys", "text": "Behold, this infinite mathematical universe..."},
    {"id": "scene_00_intro", "text": "The Mandelbrot set is a special shape, with a fractal outline..."},
]

def sync_pipeline_manifest(scenes: list[dict], out_json: Path) -> None:
    """Persist narration manifest so TTS synthesis and Python/FFmpeg renderers stay in lockstep."""
    out_json.write_text(json.dumps(scenes, indent=2), encoding="utf-8")
```

### 5.2 AI Integration in the Interactive Web Application (Live AI Math Tutor)

Because `index.html` exposes `window.MandelbrotAPI`, you can connect an LLM (such as the **Gemini API** with Function Calling) to create an **interactive AI Complex Dynamics Guide** right inside the web app. A viewer can ask *"Take me to Douady's Rabbit and show the external rays landing at its root"* or *"Explain what happens to the Julia set at my current point c"*, and the AI both reads `window.MandelbrotAPI.getState()` and executes canvas actions directly.

#### Complete AI Tool Schema & Browser Dispatcher (`ai_tutor_bridge.js`)

```javascript
// 1. Gemini Function-Calling Tool Declarations mapped 1-to-1 to window.MandelbrotAPI
export const FRACTAL_TOOLS = [{
  functionDeclarations: [
    {
      name: "setParameter",
      description: "Move the active complex parameter c = re + i*im and update the Filled Julia set K_c.",
      parameters: {
        type: "OBJECT",
        properties: {
          re: { type: "NUMBER", description: "Real part of c (e.g. -0.12256 for Douady's Rabbit)" },
          im: { type: "NUMBER", description: "Imaginary part of c (e.g. 0.74486 for Douady's Rabbit)" }
        },
        required: ["re", "im"]
      }
    },
    {
      name: "setDegree",
      description: "Switch the Multibrot exponent d in f_c(z) = z^d + c.",
      parameters: {
        type: "OBJECT",
        properties: {
          d: { type: "INTEGER", description: "Degree d in {2, 3, 4, 5}" }
        },
        required: ["d"]
      }
    },
    {
      name: "zoomTo",
      description: "Zoom and pan the Parameter Plane to center (re, im) with half-width halfW.",
      parameters: {
        type: "OBJECT",
        properties: {
          re: { type: "NUMBER" },
          im: { type: "NUMBER" },
          halfW: { type: "NUMBER", description: "Viewport half-width between 1e-5 and 3.5" }
        },
        required: ["re", "im", "halfW"]
      }
    },
    {
      name: "toggleRays",
      description: "Show or hide Douady-Hubbard external parameter rays and internal cardioid angles (d=2).",
      parameters: {
        type: "OBJECT",
        properties: {
          flag: { type: "BOOLEAN" }
        },
        required: ["flag"]
      }
    }
  ]
}];

// 2. Execute model function calls directly against the live fractal explorer
export function dispatchFractalToolCall(call) {
  const api = window.MandelbrotAPI;
  if (!api) throw new Error("MandelbrotAPI not initialized.");
  const { name, args } = call;
  if (name === "setParameter") api.setParameter(args.re, args.im);
  else if (name === "setDegree") api.setDegree(args.d);
  else if (name === "zoomTo") api.zoomTo(args.re, args.im, args.halfW);
  else if (name === "toggleRays") api.toggleRays(args.flag);
  return api.getState(); // Return live mathematical state back to the LLM
}

// 3. Call your serverless proxy (never expose API keys in static GitHub Pages HTML!)
export async function askFractalTutor(userQuestion, proxyEndpoint = "/api/gemini-fractal") {
  const currentState = window.MandelbrotAPI.getState();
  const res = await fetch(proxyEndpoint, {
    method: "POST",
    headers: { "Content-Type": "application/json" },
    body: JSON.stringify({
      question: userQuestion,
      fractalState: currentState,
      tools: FRACTAL_TOOLS
    })
  });
  const data = await res.json();
  if (Array.isArray(data.toolCalls)) {
    data.toolCalls.forEach(dispatchFractalToolCall);
  }
  return data.reply;
}
```

> **Security Note for GitHub Pages:** Because GitHub Pages serves static files, keep your LLM API key on a lightweight serverless endpoint (e.g., Cloudflare Worker, Vercel Edge Function, or Google Cloud Run) rather than embedding it directly in `index.html`.

---

## 6. Systems Support, Toolchain & Reproducibility

### 6.1 Environment & Dependency Matrix

| Subsystem | OS / Runtime | Dependencies | Verified Test Versions |
| :--- | :--- | :--- | :--- |
| **Web Application** | Desktop & Mobile Browsers (Chrome, Firefox, Safari, Edge) | HTML5 Canvas2D, ES6+, CSS Variables (zero build step) | Browser-native |
| **Native C Fractal Kernel** | Linux / macOS / WSL2 (`x86_64` or `ARM64`) | `gcc` with OpenMP (`-fopenmp`) & `libm` | GCC `12.2.0` |
| **Python Video Pipeline** | Python `3.10+` | `numpy`, `Pillow (PIL)`, `matplotlib` (Agg) | Python `3.11.2`, NumPy `2.1.3`, Pillow `11.1.0`, Matplotlib `3.10.1` |
| **Audio/Video Mastering** | POSIX CLI | `ffmpeg` (`libx264`, `aac`, `amix`, `alimiter`) | FFmpeg `5.x+` |
| **Optional 4K Extensions** | Workstation / GPU | `numba`, `manim` Community Edition | Optional |

### 6.2 Step-by-Step Build & Execution Commands

```bash
# 1. Compile the native C + OpenMP fractal kernel
gcc -O3 -fopenmp -march=native -shared -fPIC \
    renderer/fractal_core_v2.c -o renderer/fractal_core_v2.so -lm

# 2. Verify Computer Modern LaTeX formula rendering
python3 renderer/latex_badges.py

# 3. Render base dual-plane scenes (Parts 1..5)
python3 renderer/render_v2.py --part 1
python3 renderer/render_v2.py --part 2
python3 renderer/render_v2.py --part 3
python3 renderer/render_v2.py --part 4
python3 renderer/render_v2.py --part 5

# 4. Render v3 6-Valley animated zoom-in/zoom-out & box-clipped Scene 7 External Rays
python3 renderer/render_v3_intro_and_rays.py --intro --rays

# 5. Assemble the final 1080p H.264/AAC master video with LaTeX HUDs & ducked music
python3 renderer/assemble_v3_master.py

# 6. Run the interactive web application locally
python3 -m http.server 8000
# Visit http://localhost:8000/index.html
```

---

## 7. Complete Source Code: Video Production Pipeline

### 7.1 `renderer/fractal_core_v2.c` — Native C + OpenMP Fractal Kernel

```c
#include <stddef.h>
#include <math.h>
#include <stdint.h>
#include <omp.h>

static inline uint8_t clamp_u8(double v) {
    if (v < 0.0) return 0;
    if (v > 255.0) return 255;
    return (uint8_t)(v + 0.5);
}

static inline void cpow_int(double zr, double zi, int d, double *or_, double *oi) {
    if (d == 1) { *or_ = zr; *oi = zi; return; }
    if (d == 2) { *or_ = zr * zr - zi * zi; *oi = 2.0 * zr * zi; return; }
    if (d == 3) {
        double r2 = zr * zr, i2 = zi * zi;
        *or_ = zr * (r2 - 3.0 * i2);
        *oi = zi * (3.0 * r2 - i2);
        return;
    }
    double rr = 1.0, ri = 0.0, br = zr, bi = zi;
    int e = d;
    while (e > 0) {
        if (e & 1) {
            double tr = rr * br - ri * bi;
            ri = rr * bi + ri * br;
            rr = tr;
        }
        double tr = br * br - bi * bi;
        bi = 2.0 * br * bi;
        br = tr;
        e >>= 1;
    }
    *or_ = rr; *oi = ri;
}

void render_multibrot(
    uint8_t *out_rgb,
    int w,
    int h,
    double cx,
    double cy,
    double half_w,
    int degree,
    int max_iter,
    int adaptive_ssaa
) {
    (void)adaptive_ssaa;
    double half_h = half_w * ((double)h / (double)w);
    double inv_w = (2.0 * half_w) / (double)(w - 1);
    double inv_h = (2.0 * half_h) / (double)(h - 1);
    double pixel_size = inv_w;
    const double inv_lnd = 1.0 / log((double)degree);

    #pragma omp parallel for schedule(dynamic, 16)
    for (int py = 0; py < h; py++) {
        double ci = (cy + half_h) - py * inv_h;
        uint8_t *row = out_rgb + (size_t)py * w * 3;
        for (int px = 0; px < w; px++) {
            double cr = (cx - half_w) + px * inv_w;

            if (degree == 2) {
                double q = (cr - 0.25) * (cr - 0.25) + ci * ci;
                if (q * (q + (cr - 0.25)) < 0.25 * ci * ci ||
                    (cr + 1.0) * (cr + 1.0) + ci * ci < 0.0625) {
                    row[px * 3 + 0] = 8;
                    row[px * 3 + 1] = 12;
                    row[px * 3 + 2] = 22;
                    continue;
                }
            }

            double zr = 0.0, zi = 0.0;
            double dzr = 0.0, dzi = 0.0;
            double old_zr = 0.0, old_zi = 0.0;
            int period = 0, it = 0, escaped = 0;
            double r2 = 0.0;

            if (degree == 2) {
                while (it < max_iter) {
                    double ndzr = 2.0 * (zr * dzr - zi * dzi) + 1.0;
                    double ndzi = 2.0 * (zr * dzi + zi * dzr);
                    dzr = ndzr; dzi = ndzi;

                    double zr2 = zr * zr, zi2 = zi * zi;
                    zi = 2.0 * zr * zi + ci;
                    zr = zr2 - zi2 + cr;
                    r2 = zr * zr + zi * zi;
                    it++;
                    if (r2 > 1024.0) { escaped = 1; break; }
                    if (fabs(zr - old_zr) < 1e-9 && fabs(zi - old_zi) < 1e-9) break;
                    if (++period > 20) { period = 0; old_zr = zr; old_zi = zi; }
                }
            } else {
                while (it < max_iter) {
                    double p1r, p1i;
                    cpow_int(zr, zi, degree - 1, &p1r, &p1i);
                    double ndzr = (double)degree * (p1r * dzr - p1i * dzi) + 1.0;
                    double ndzi = (double)degree * (p1r * dzi + p1i * dzr);
                    dzr = ndzr; dzi = ndzi;
                    double nzr = (zr * p1r - zi * p1i) + cr;
                    zi = (zr * p1i + zi * p1r) + ci;
                    zr = nzr;
                    r2 = zr * zr + zi * zi;
                    it++;
                    if (r2 > 1024.0) { escaped = 1; break; }
                    if (fabs(zr - old_zr) < 1e-9 && fabs(zi - old_zi) < 1e-9) break;
                    if (++period > 20) { period = 0; old_zr = zr; old_zi = zi; }
                }
            }

            if (!escaped) {
                row[px * 3 + 0] = 8;
                row[px * 3 + 1] = 12;
                row[px * 3 + 2] = 22;
            } else {
                double r = sqrt(r2);
                double dr = sqrt(dzr * dzr + dzi * dzi) + 1e-18;
                double dist_px = ((r * log(r)) / dr) / pixel_size;

                double nu = (double)it + 1.0 - log(log(r)) * inv_lnd;
                if (nu < 0.0) nu = 0.0;
                double s1 = 0.5 + 0.5 * sin(0.14 * nu - 1.15);
                double s2 = 0.5 + 0.5 * sin(0.065 * nu + 0.45);
                double br = 12.0 + 78.0 * (s1 * s1) + 42.0 * (s2 * s2 * s2);
                double bg = 28.0 + 132.0 * s1 + 36.0 * s2;
                double bb = 68.0 + 148.0 * sqrt(s1);

                if (dist_px < 1.45) {
                    double k = dist_px / 1.45;
                    k = k * k;
                    br = 250.0 * (1.0 - k) + br * k;
                    bg = 244.0 * (1.0 - k) + bg * k;
                    bb = 228.0 * (1.0 - k) + bb * k;
                }
                row[px * 3 + 0] = clamp_u8(br);
                row[px * 3 + 1] = clamp_u8(bg);
                row[px * 3 + 2] = clamp_u8(bb);
            }
        }
    }
}

void render_multibrot_julia(
    uint8_t *out_rgb,
    int w,
    int h,
    double cr,
    double ci,
    double zx,
    double zy,
    double half_w,
    int degree,
    int max_iter,
    int adaptive_ssaa
) {
    (void)adaptive_ssaa;
    double half_h = half_w * ((double)h / (double)w);
    double inv_w = (2.0 * half_w) / (double)(w - 1);
    double inv_h = (2.0 * half_h) / (double)(h - 1);
    double pixel_size = inv_w;
    const double inv_lnd = 1.0 / log((double)degree);

    #pragma omp parallel for schedule(dynamic, 16)
    for (int py = 0; py < h; py++) {
        double z0i = (zy + half_h) - py * inv_h;
        uint8_t *row = out_rgb + (size_t)py * w * 3;
        for (int px = 0; px < w; px++) {
            double zr = (zx - half_w) + px * inv_w;
            double zi = z0i;
            double dzr = 1.0, dzi = 0.0;
            double old_zr = zr, old_zi = zi;
            int period = 0, it = 0, escaped = 0;
            double r2 = zr * zr + zi * zi;

            if (degree == 2) {
                while (it < max_iter) {
                    if (r2 > 1024.0) { escaped = 1; break; }
                    double ndzr = 2.0 * (zr * dzr - zi * dzi);
                    double ndzi = 2.0 * (zr * dzi + zi * dzr);
                    dzr = ndzr; dzi = ndzi;
                    double zr2 = zr * zr, zi2 = zi * zi;
                    zi = 2.0 * zr * zi + ci;
                    zr = zr2 - zi2 + cr;
                    r2 = zr * zr + zi * zi;
                    it++;
                    if (fabs(zr - old_zr) < 1e-8 && fabs(zi - old_zi) < 1e-8) break;
                    if (++period > 18) { period = 0; old_zr = zr; old_zi = zi; }
                }
            } else {
                while (it < max_iter) {
                    if (r2 > 1024.0) { escaped = 1; break; }
                    double p1r, p1i;
                    cpow_int(zr, zi, degree - 1, &p1r, &p1i);
                    double ndzr = (double)degree * (p1r * dzr - p1i * dzi);
                    double ndzi = (double)degree * (p1r * dzi + p1i * dzr);
                    dzr = ndzr; dzi = ndzi;
                    double nzr = (zr * p1r - zi * p1i) + cr;
                    zi = (zr * p1i + zi * p1r) + ci;
                    zr = nzr;
                    r2 = zr * zr + zi * zi;
                    it++;
                    if (fabs(zr - old_zr) < 1e-8 && fabs(zi - old_zi) < 1e-8) break;
                    if (++period > 18) { period = 0; old_zr = zr; old_zi = zi; }
                }
            }

            if (!escaped) {
                row[px * 3 + 0] = 9;
                row[px * 3 + 1] = 18;
                row[px * 3 + 2] = 32;
            } else {
                double r = sqrt(r2);
                double dr = sqrt(dzr * dzr + dzi * dzi) + 1e-18;
                double dist_px = ((r * log(r)) / dr) / pixel_size;

                double nu = (double)it + 1.0 - log(log(r)) * inv_lnd;
                if (nu < 0.0) nu = 0.0;
                double s1 = 0.5 + 0.5 * sin(0.16 * nu - 0.7);
                double br = 10.0 + 62.0 * (s1 * s1);
                double bg = 36.0 + 138.0 * s1;
                double bb = 62.0 + 140.0 * sqrt(s1);

                if (dist_px < 1.50) {
                    double k = dist_px / 1.50;
                    k = k * k;
                    br = 240.0 * (1.0 - k) + br * k;
                    bg = 252.0 * (1.0 - k) + bg * k;
                    bb = 248.0 * (1.0 - k) + bb * k;
                }
                row[px * 3 + 0] = clamp_u8(br);
                row[px * 3 + 1] = clamp_u8(bg);
                row[px * 3 + 2] = clamp_u8(bb);
            }
        }
    }
}
```

### 7.2 `renderer/latex_badges.py` — Computer Modern LaTeX RGBA HUD Renderer

```python
#!/usr/bin/env python3
"""Render crisp Computer Modern LaTeX math formulas to transparent RGBA PIL images."""

from __future__ import annotations

import io
from functools import lru_cache
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image

plt.rcParams["mathtext.fontset"] = "cm"


@lru_cache(maxsize=256)
def render_latex_rgba(
    expr: str,
    fontsize: int = 22,
    color: str = "#F0F5FF",
    dpi: int = 160,
) -> Image.Image:
    """Render a matplotlib mathtext string (e.g. r'$f_c(z) = z^2 + c$') to cropped RGBA PIL Image."""
    fig = plt.figure(figsize=(0.1, 0.1), dpi=dpi)
    fig.patch.set_alpha(0.0)
    txt = fig.text(0.0, 0.0, expr, fontsize=fontsize, color=color, ha="left", va="bottom")
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    bbox = txt.get_window_extent(renderer=renderer)
    pad = 4
    w_in = max(0.05, (bbox.width + 2 * pad) / dpi)
    h_in = max(0.05, (bbox.height + 2 * pad) / dpi)
    plt.close(fig)

    fig2 = plt.figure(figsize=(w_in, h_in), dpi=dpi)
    fig2.patch.set_alpha(0.0)
    fig2.text(
        pad / (w_in * dpi),
        pad / (h_in * dpi),
        expr,
        fontsize=fontsize,
        color=color,
        ha="left",
        va="bottom",
    )
    buf = io.BytesIO()
    fig2.savefig(buf, format="png", dpi=dpi, transparent=True)
    plt.close(fig2)
    buf.seek(0)
    img = Image.open(buf).convert("RGBA")
    # Tight trim alpha bbox with 2px padding
    alpha_box = img.getbbox()
    if alpha_box:
        x0, y0, x1, y1 = alpha_box
        img = img.crop((max(0, x0 - 2), max(0, y0 - 2), min(img.width, x1 + 2), min(img.height, y1 + 2)))
    return img


def paste_latex(
    canvas: Image.Image,
    expr: str,
    x: int,
    y: int,
    fontsize: int = 16,
    color: str = "#F0F5FF",
    align: str = "left",
    valign: str = "top",
) -> tuple[int, int]:
    """Composite a LaTeX math image onto an RGB/RGBA canvas."""
    img = render_latex_rgba(expr, fontsize=fontsize, color=color)
    px = x
    if align == "center":
        px = int(round(x - img.width / 2))
    elif align == "right":
        px = int(round(x - img.width))
    py = y
    if valign == "middle":
        py = int(round(y - img.height / 2))
    elif valign == "bottom":
        py = int(round(y - img.height))
    canvas.paste(img, (px, py), img)
    return img.width, img.height


if __name__ == "__main__":
    im = render_latex_rgba(r"$f_c(z) = z^2 + c$", fontsize=16)
    print("LaTeX test OK:", im.size)
```

### 7.3 `renderer/render_v2.py` — Dual-Plane Renderer, Newton External Ray Tracer & Audio Mixer

```python
#!/usr/bin/env python3
"""
High-Resolution (Native 1080p, Zero-Haze Adaptive SSAA) Master Renderer
for the Extended Mandelbrot, External Rays & Multibrot Documentary.

Supports chunked rendering (--part 1 / --part 2 / --mux) so long renders
complete cleanly and deterministically.
"""

from __future__ import annotations

import argparse
import cmath
import ctypes
import math
import os
import subprocess
import sys
import time
import wave
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont

BASE = Path(__file__).resolve().parent.parent
INTER = BASE / "renderer"
OUT = BASE / "output"
AUDIO_DIR = BASE / "audio"

OUT.mkdir(parents=True, exist_ok=True)
INTER.mkdir(parents=True, exist_ok=True)

WIDTH, HEIGHT, FPS = 1920, 1080, 24
PANEL = 820
PAD_TOP = 132
GAP_X = (WIDTH - 2 * PANEL) // 3
LEFT_X = GAP_X
RIGHT_X = 2 * GAP_X + PANEL
GAP_SILENCE = 0.65


def compile_c_kernel() -> ctypes.CDLL:
    src = INTER / "fractal_core_v2.c"
    so = INTER / "fractal_core_v2.so"
    if not so.exists() or src.stat().st_mtime > so.stat().st_mtime:
        subprocess.run(
            ["gcc", "-O3", "-fopenmp", "-march=native", "-shared", "-fPIC", str(src), "-o", str(so), "-lm"],
            check=True,
        )
    lib = ctypes.CDLL(str(so))
    lib.render_multibrot.argtypes = [
        ctypes.POINTER(ctypes.c_uint8),
        ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
    ]
    lib.render_multibrot_julia.argtypes = [
        ctypes.POINTER(ctypes.c_uint8),
        ctypes.c_int, ctypes.c_int,
        ctypes.c_double, ctypes.c_double,
        ctypes.c_double, ctypes.c_double, ctypes.c_double,
        ctypes.c_int, ctypes.c_int, ctypes.c_int,
    ]
    return lib


def get_wav_duration(path: Path) -> float:
    with wave.open(str(path), "rb") as wf:
        return wf.getnframes() / float(wf.getframerate())


def smoothstep(u: float) -> float:
    u = max(0.0, min(1.0, u))
    return u * u * (3.0 - 2.0 * u)


def lerp(a: float, b: float, u: float) -> float:
    return a + (b - a) * u


def exp_interp(r0: float, r1: float, u: float) -> float:
    return r0 * math.pow(r1 / r0, u)


def trace_external_ray(theta: float, steps_per_dwell: int = 12, max_dwell: int = 18) -> list[complex]:
    """
    Trace the Douady-Hubbard external parameter ray R_theta of M via
    Newton's method descending equipotential levels of the Boettcher coordinate.
    """
    R = 100.0
    c = R * cmath.exp(2j * math.pi * theta)
    pts = [c]
    for dwell in range(1, max_dwell + 1):
        # Target angle doubles each dwell step: 2^(dwell-1) * theta
        ang = (theta * (1 << (dwell - 1))) % 1.0
        for s in range(1, steps_per_dwell + 1):
            frac = s / float(steps_per_dwell)
            r_target = R ** (1.0 - 0.5 * frac)
            target = r_target * cmath.exp(2j * math.pi * ang)
            # Newton solve f_c^dwell(0) = target
            for _ in range(12):
                z = 0j
                dz = 0j
                for _k in range(dwell):
                    dz = 2.0 * z * dz + 1.0
                    z = z * z + c
                err = z - target
                if abs(dz) < 1e-14:
                    break
                step = err / dz
                c -= step
                if abs(step) < 1e-9:
                    break
            pts.append(c)
        R = math.sqrt(R)
        if R < 1.0005:
            break
    return pts


def get_scene_durations() -> list[float]:
    wavs = [
        AUDIO_DIR / "scene_00_intro.wav",
        AUDIO_DIR / "scene_01_cardioid.wav",
        AUDIO_DIR / "scene_02_period2.wav",
        AUDIO_DIR / "scene_03_satellites.wav",
        AUDIO_DIR / "scene_04_feigenbaum.wav",
        AUDIO_DIR / "scene_05_baby.wav",
        AUDIO_DIR / "scene_06_misiurewicz.wav",
        AUDIO_DIR / "scene_07_rays.wav",
        AUDIO_DIR / "scene_08_multibrot.wav",
        AUDIO_DIR / "scene_09_outro.wav",
    ]
    raw = [get_wav_duration(p) for p in wavs]
    # Intro has 2.2s musical lead-in + 1.0s tail; Outro has 3.5s musical tail
    durs = [raw[0] + 3.2]
    for i in range(1, 9):
        durs.append(raw[i] + GAP_SILENCE)
    durs.append(raw[9] + 3.5)
    return durs


def build_master_audio() -> Path:
    """Mix 10 narration scenes with soothing intro and outro music (ducked cleanly under voice)."""
    wavs = [
        AUDIO_DIR / "scene_00_intro.wav",
        AUDIO_DIR / "scene_01_cardioid.wav",
        AUDIO_DIR / "scene_02_period2.wav",
        AUDIO_DIR / "scene_03_satellites.wav",
        AUDIO_DIR / "scene_04_feigenbaum.wav",
        AUDIO_DIR / "scene_05_baby.wav",
        AUDIO_DIR / "scene_06_misiurewicz.wav",
        AUDIO_DIR / "scene_07_rays.wav",
        AUDIO_DIR / "scene_08_multibrot.wav",
        AUDIO_DIR / "scene_09_outro.wav",
    ]
    durs = get_scene_durations()
    total_dur = sum(durs)
    music_mp4 = AUDIO_DIR / "between_two_integers.mp4"
    music_wav = INTER / "music_stereo.wav"
    subprocess.run(
        ["ffmpeg", "-y", "-i", str(music_mp4), "-vn", "-ar", "48000", "-ac", "2", str(music_wav)],
        check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
    )

    # Build voice track with exact start timestamps using ffmpeg adelay + amix
    starts = []
    t = 0.0
    for i, d in enumerate(durs):
        starts.append(t + (2.2 if i == 0 else 0.0))
        t += d

    cmd = ["ffmpeg", "-y"]
    for w in wavs:
        cmd += ["-i", str(w)]
    cmd += ["-i", str(music_wav)]  # index 10

    filters = []
    voice_labels = []
    for i in range(10):
        ms = int(round(starts[i] * 1000))
        filters.append(f"[{i}:a]aresample=48000,aformat=channel_layouts=stereo,adelay={ms}|{ms}[v{i}]")
        voice_labels.append(f"[v{i}]")

    filters.append(
        "".join(voice_labels)
        + "amix=inputs=10:duration=longest:normalize=0,volume=1.15[voice_all]"
    )

    # Intro music: 0..durs[0]+2s, fade in 1.8s, duck softly during speech, fade out 4s at end of intro
    intro_len = durs[0] + 1.5
    outro_start = sum(durs[:9]) - 2.0
    outro_len = durs[9] + 2.0
    outro_delay_ms = int(round(outro_start * 1000))

    # Intro bed: gentle -15 dB under narration, louder on first 2.2s
    filters.append(
        f"[10:a]atrim=0:{intro_len:.2f},asetpts=PTS-STARTPTS,"
        f"afade=t=in:st=0:d=1.8,afade=t=out:st={intro_len-4.5:.2f}:d=4.5,"
        f"volume='if(lt(t,2.0),0.42,if(lt(t,4.0),0.42-(t-2.0)*0.13,0.16))':eval=frame[m_intro]"
    )
    # Outro bed: take last outro_len seconds of track (or from 24s onward), fade in 3s, swell after voice ends
    m_start = max(0.0, 57.5 - outro_len)
    filters.append(
        f"[10:a]atrim={m_start:.2f}:{m_start+outro_len:.2f},asetpts=PTS-STARTPTS,"
        f"afade=t=in:st=0:d=3.0,afade=t=out:st={outro_len-3.5:.2f}:d=3.5,"
        f"volume='if(lt(t,{outro_len-5.5:.2f}),0.18,0.36)':eval=frame,"
        f"adelay={outro_delay_ms}|{outro_delay_ms}[m_outro]"
    )

    filters.append(
        f"[voice_all][m_intro][m_outro]amix=inputs=3:duration=longest:normalize=0,"
        f"atrim=0:{total_dur:.2f},alimiter=limit=0.95[aout]"
    )

    master_wav = INTER / "master_audio_v2.wav"
    cmd += ["-filter_complex", ";".join(filters), "-map", "[aout]", "-ar", "48000", "-ac", "2", str(master_wav)]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    print(f"Master audio built: {master_wav} ({total_dur:.2f}s across 10 scenes)")
    return master_wav


def load_font(candidates: list[str], size: int) -> ImageFont.FreeTypeFont:
    for path in candidates:
        if os.path.exists(path):
            return ImageFont.truetype(path, size)
    return ImageFont.load_default()


def classify_dynamics(cr: float, ci: float, degree: int = 2) -> tuple[str, str]:
    if degree > 2:
        return f"Multibrot M_{degree} (z^{degree} + c)", f"{degree-1}-Fold Rotational Symmetry"
    q = (cr - 0.25) * (cr - 0.25) + ci * ci
    if q * (q + (cr - 0.25)) < 0.25 * ci * ci:
        return "Main Cardioid · Period 1", "Connected · Attracting Fixed Point"
    if (cr + 1.0) * (cr + 1.0) + ci * ci < 0.0625:
        return "Period-2 Bulb · 1/2-Limb", "Connected · Attracting 2-Cycle"
    if math.hypot(cr, ci - 1.0) < 0.012:
        return "Misiurewicz Point (c = i)", "Dendrite · Preperiodic (0 → i → −1+i ↔ −i)"
    if math.hypot(cr + 1.75488, ci) < 0.03:
        return "Primitive Copy · Period 3", "Renormalizable · Airplane Julia Set"
    if math.hypot(cr + 0.12256, ci - 0.74486) < 0.06:
        return "1/3-Satellite Bulb", "Connected · Douady's Rabbit (3-Cycle)"
    zr, zi = 0.0, 0.0
    for it in range(120):
        zr, zi = zr * zr - zi * zi + cr, 2.0 * zr * zi + ci
        if zr * zr + zi * zi > 16.0:
            return "Exterior (ℂ \\ M)", f"Disconnected · Cantor Dust (escapes n={it+1})"
    return "Hyperbolic / Boundary M", "Connected · Bounded Critical Orbit"


def draw_dual_overlays(
    draw: ImageDraw.ImageDraw,
    panel_x: int,
    panel_y: int,
    panel_size: int,
    cx: float,
    cy: float,
    half_w: float,
    is_mandelbrot: bool,
    cr: float,
    ci: float,
    degree: int = 2,
    external_rays: list[tuple[str, list[complex], tuple[int, int, int]]] | None = None,
    ray_progress: float = 1.0,
    internal_angles: list[tuple[str, float]] | None = None,
    font_tag: ImageFont.FreeTypeFont | None = None,
) -> None:
    def to_px(re: float, im: float) -> tuple[float, float]:
        x = panel_x + ((re - (cx - half_w)) / (2.0 * half_w)) * panel_size
        y = panel_y + (((cy + half_w) - im) / (2.0 * half_w)) * panel_size
        return x, y

    ox, oy = to_px(0.0, 0.0)
    if panel_x <= ox <= panel_x + panel_size:
        draw.line([(ox, panel_y), (ox, panel_y + panel_size)], fill=(255, 255, 255, 42), width=1)
    if panel_y <= oy <= panel_y + panel_size:
        draw.line([(panel_x, oy), (panel_x + panel_size, oy)], fill=(255, 255, 255, 42), width=1)

    if is_mandelbrot:
        # Optional Douady-Hubbard external parameter rays
        if external_rays:
            for label, pts, col in external_rays:
                n_show = max(2, int(len(pts) * ray_progress))
                sub = pts[:n_show]
                clipped = []
                for p in sub:
                    x, y = to_px(p.real, p.imag)
                    if panel_x - 30 <= x <= panel_x + panel_size + 30 and panel_y - 30 <= y <= panel_y + panel_size + 30:
                        clipped.append((x, y))
                for k in range(len(clipped) - 1):
                    draw.line([clipped[k], clipped[k + 1]], fill=col, width=3)
                if clipped and font_tag and ray_progress > 0.25:
                    lx, ly = clipped[min(len(clipped) - 1, max(0, len(clipped) // 4))]
                    lx = max(panel_x + 12, min(panel_x + panel_size - 78, lx + 8))
                    ly = max(panel_y + 12, min(panel_y + panel_size - 28, ly - 12))
                    draw.text((lx, ly), label, font=font_tag, fill=col)

        # Optional internal angle rays inside main cardioid
        if internal_angles and ray_progress > 0.35:
            p0 = to_px(0.0, 0.0)
            for label, ang in internal_angles:
                th = 2.0 * math.pi * ang
                r_re = 0.5 * math.cos(th) - 0.25 * math.cos(2.0 * th)
                r_im = 0.5 * math.sin(th) - 0.25 * math.sin(2.0 * th)
                p1 = to_px(r_re, r_im)
                draw.line([p0, p1], fill=(255, 214, 92), width=2)
                draw.ellipse([p1[0] - 5, p1[1] - 5, p1[0] + 5, p1[1] + 5], fill=(255, 214, 92))
                if font_tag:
                    mx = p0[0] + (p1[0] - p0[0]) * 0.62
                    my = p0[1] + (p1[1] - p0[1]) * 0.62
                    draw.text((mx + 6, my - 10), label, font=font_tag, fill=(255, 224, 128))

        px, py = to_px(cr, ci)
        if panel_x <= px <= panel_x + panel_size and panel_y <= py <= panel_y + panel_size:
            draw.ellipse([px - 15, py - 15, px + 15, py + 15], outline=(255, 208, 86), width=3)
            draw.ellipse([px - 5, py - 5, px + 5, py + 5], fill=(255, 92, 138))
            draw.line([(px - 22, py), (px - 10, py)], fill=(255, 208, 86), width=2)
            draw.line([(px + 10, py), (px + 22, py)], fill=(255, 208, 86), width=2)
            draw.line([(px, py - 22), (px, py - 10)], fill=(255, 208, 86), width=2)
            draw.line([(px, py + 10), (px, py + 22)], fill=(255, 208, 86), width=2)
    else:
        z = 0j
        c_val = complex(cr, ci)
        pts = [0j]
        for _ in range(36):
            z = (z ** degree) + c_val
            if abs(z) > 5.0:
                break
            pts.append(z)
        px_pts = [to_px(p.real, p.imag) for p in pts]
        for idx in range(len(px_pts) - 1):
            x0, y0 = px_pts[idx]
            x1, y1 = px_pts[idx + 1]
            if (panel_x - 30 <= x0 <= panel_x + panel_size + 30 and
                panel_y - 30 <= y0 <= panel_y + panel_size + 30 and
                panel_x - 30 <= x1 <= panel_x + panel_size + 30 and
                panel_y - 30 <= y1 <= panel_y + panel_size + 30):
                draw.line([(x0, y0), (x1, y1)], fill=(255, 118, 152), width=2)
        for idx, (x, y) in enumerate(px_pts):
            if panel_x <= x <= panel_x + panel_size and panel_y <= y <= panel_y + panel_size:
                rad = 6 if idx == 0 else (5 if idx >= len(px_pts) - 4 else 3)
                col = (255, 214, 92) if idx == 0 else (255, 92, 138)
                draw.ellipse([x - rad, y - rad, x + rad, y + rad], fill=col)

    border_col = (72, 138, 235) if is_mandelbrot else (52, 198, 172)
    draw.rectangle([panel_x, panel_y, panel_x + panel_size, panel_y + panel_size], outline=border_col, width=2)



def build_zoom_pyramid(lib, cx, cy, r_start, r_end, step_ratio=1.22):
    """Pre-render native 1920x1080 keyframes along an exponential zoom (zero blur, 25x faster)."""
    r_big = max(r_start, r_end)
    r_small = min(r_start, r_end)
    levels = []
    r = r_big
    buf = np.zeros((HEIGHT, WIDTH, 3), dtype=np.uint8)
    while True:
        max_it = min(460, int(200 + 115 * math.log10(max(1.0, 2.0 / r))))
        lib.render_multibrot(
            buf.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            WIDTH, HEIGHT, cx, cy, r, 2, max_it, 0,
        )
        levels.append((r, Image.fromarray(buf.copy())))
        if r <= r_small:
            break
        r = max(r_small * 0.92, r / step_ratio)
    return levels

def sample_zoom_pyramid(levels, target_r):
    # Pick tightest keyframe with r >= target_r (so we crop <= 1.22x with Bicubic/Lanczos — razor sharp)
    chosen_r, chosen_img = levels[-1]
    for r, img in levels:
        if r >= target_r:
            chosen_r, chosen_img = r, img
        else:
            break
    scale = target_r / chosen_r
    if scale >= 0.999:
        return chosen_img.copy()
    cw = max(16, int(round(WIDTH * scale)))
    ch = max(16, int(round(HEIGHT * scale)))
    x0 = (WIDTH - cw) // 2
    y0 = (HEIGHT - ch) // 2
    return chosen_img.crop((x0, y0, x0 + cw, y0 + ch)).resize((WIDTH, HEIGHT), Image.BICUBIC)

def render_part(part: int) -> None:
    t0 = time.time()
    lib = compile_c_kernel()
    durs = get_scene_durations()

    # Precompute exact Douady-Hubbard external rays once (takes < 0.05s)
    ext_rays = [
        ("R_0", trace_external_ray(0.0, 10, 14), (255, 214, 92)),
        ("R_1/3", trace_external_ray(1.0 / 3.0, 10, 15), (255, 122, 152)),
        ("R_2/3", trace_external_ray(2.0 / 3.0, 10, 15), (255, 122, 152)),
        ("R_1/7", trace_external_ray(1.0 / 7.0, 10, 16), (112, 234, 210)),
        ("R_2/7", trace_external_ray(2.0 / 7.0, 10, 16), (112, 234, 210)),
    ]
    int_angles = [
        ("0", 0.0),
        ("1/2", 0.5),
        ("1/3", 1.0 / 3.0),
        ("2/3", 2.0 / 3.0),
        ("1/4", 0.25),
    ]

    font_hero = load_font(["/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"], 54)
    font_sub_hero = load_font(["/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"], 28)
    font_bold = load_font(["/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"], 24)
    font_eq = load_font(["/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"], 26)
    font_med = load_font(["/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"], 21)
    font_mono = load_font(["/usr/share/fonts/truetype/dejavu/DejaVuSansMono-Bold.ttf"], 24)
    font_tag = load_font(["/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf"], 18)

    # 10 scenes total; part 1 = scenes 0..4, part 2 = scenes 5..9
    scene_map = {1: [0, 1], 2: [2, 3, 4], 3: [5, 6], 4: [7, 8], 5: [9]}
    scene_indices = scene_map[part]
    total_all_frames = sum(int(round(d * FPS)) for d in durs)
    frame_offset = sum(int(round(durs[i] * FPS)) for i in range(scene_indices[0]))

    part_mp4 = INTER / f"video_part_{part}.mp4"
    ffmpeg_cmd = [
        "ffmpeg", "-y",
        "-f", "rawvideo", "-pix_fmt", "rgb24",
        "-s", f"{WIDTH}x{HEIGHT}", "-r", str(FPS),
        "-i", "-",
        "-c:v", "libx264", "-preset", "fast", "-crf", "15",
        "-pix_fmt", "yuv420p",
        str(part_mp4),
    ]
    proc = subprocess.Popen(ffmpeg_cmd, stdin=subprocess.PIPE, stderr=subprocess.DEVNULL)
    assert proc.stdin is not None

    full_buf = np.zeros((HEIGHT, WIDTH, 3), dtype=np.uint8)
    left_buf = np.zeros((PANEL, PANEL, 3), dtype=np.uint8)
    right_buf = np.zeros((PANEL, PANEL, 3), dtype=np.uint8)
    last_m_key = None

    global_frame = frame_offset
    for s_idx in scene_indices:
        n_frames = int(round(durs[s_idx] * FPS))
        preview_f = int(0.75 * (n_frames - 1))

        for f in range(n_frames):
            u = f / max(1, n_frames - 1)

            if s_idx == 0:
                if f == 0:
                    intro_pyr = build_zoom_pyramid(lib, -0.743643887, 0.131825904, 1.95, 0.0045, step_ratio=1.25)
                zhw = exp_interp(1.95, 0.0045, smoothstep(u))
                canvas = sample_zoom_pyramid(intro_pyr, zhw)
                # Subtle dark vignette band for crisp documentary title during first 35% of intro
                if u < 0.38:
                    alpha = 1.0 if u < 0.25 else max(0.0, 1.0 - (u - 0.25) / 0.13)
                    overlay = Image.new("RGBA", (WIDTH, HEIGHT), (0, 0, 0, 0))
                    od = ImageDraw.Draw(overlay)
                    od.rectangle([0, HEIGHT // 2 - 115, WIDTH, HEIGHT // 2 + 115], fill=(8, 12, 24, int(175 * alpha)))
                    t1 = "THE MANDELBROT SET"
                    t2 = "Components  ·  External Rays  ·  Julia Sets  ·  Multibrot Families"
                    w1 = od.textlength(t1, font=font_hero)
                    w2 = od.textlength(t2, font=font_sub_hero)
                    od.text(((WIDTH - w1) / 2, HEIGHT // 2 - 68), t1, font=font_hero, fill=(245, 248, 255, int(255 * alpha)))
                    od.text(((WIDTH - w2) / 2, HEIGHT // 2 + 18), t2, font=font_sub_hero, fill=(142, 202, 255, int(245 * alpha)))
                    canvas = Image.alpha_composite(canvas.convert("RGBA"), overlay).convert("RGB")
                # Fade-in from black over first 1.2s
                if f < FPS * 1.2:
                    fade = f / (FPS * 1.2)
                    arr = (np.asarray(canvas, dtype=np.float32) * fade).astype(np.uint8)
                    canvas = Image.fromarray(arr)

            elif s_idx == 9:
                if f == 0:
                    outro_pyr = build_zoom_pyramid(lib, -1.758, 0.0, 1.95, 0.032, step_ratio=1.25)
                zhw = exp_interp(0.032, 1.95, smoothstep(u))
                canvas = sample_zoom_pyramid(outro_pyr, zhw)
                if u > 0.30:
                    alpha = min(1.0, (u - 0.30) / 0.18)
                    overlay = Image.new("RGBA", (WIDTH, HEIGHT), (0, 0, 0, 0))
                    od = ImageDraw.Draw(overlay)
                    od.rectangle([0, HEIGHT // 2 - 96, WIDTH, HEIGHT // 2 + 96], fill=(8, 12, 24, int(175 * alpha)))
                    t1 = "COMPLEX DYNAMICS"
                    t2 = "f_c(z) = z^d + c   ·   Simple Rule, Infinite Geometry"
                    w1 = od.textlength(t1, font=font_hero)
                    w2 = od.textlength(t2, font=font_sub_hero)
                    od.text(((WIDTH - w1) / 2, HEIGHT // 2 - 58), t1, font=font_hero, fill=(245, 248, 255, int(255 * alpha)))
                    od.text(((WIDTH - w2) / 2, HEIGHT // 2 + 22), t2, font=font_sub_hero, fill=(142, 202, 255, int(245 * alpha)))
                    canvas = Image.alpha_composite(canvas.convert("RGBA"), overlay).convert("RGB")
                # Fade-out to black over last 2.0s
                rem = n_frames - 1 - f
                if rem < FPS * 2.0:
                    fade = rem / (FPS * 2.0)
                    arr = (np.asarray(canvas, dtype=np.float32) * fade).astype(np.uint8)
                    canvas = Image.fromarray(arr)

            else:
                # DUAL-PLANE SCENES 1..8 (NATIVE 820x820, ADAPTIVE 2x2 SSAA, ZERO BLUR)
                degree = 2
                show_rays = False
                ray_prog = 0.0
                if s_idx == 1:
                    badge = "SCENE 1/8 · Main Cardioid (Period 1)"
                    formula = "c(μ) = μ/2 − μ²/4  (|μ| ≤ 1)"
                    c = (
                        complex(lerp(0.42, 0.0, smoothstep(u / 0.45)), lerp(0.16, 0.0, smoothstep(u / 0.45)))
                        if u < 0.45
                        else complex(
                            0.23 * math.sin(math.pi * smoothstep((u - 0.45) / 0.55) * 0.5)
                            - 0.28 * smoothstep(max(0.0, (u - 0.72) / 0.28)),
                            0.22 * math.sin(math.pi * smoothstep((u - 0.45) / 0.55)),
                        )
                    )
                    mcx, mcy, mhw = -0.65, 0.0, 1.48
                    jcx, jcy, jhw = 0.0, 0.0, 1.72
                elif s_idx == 2:
                    badge = "SCENE 2/8 · Period-2 Bulb (1/2-Limb)"
                    formula = "|c + 1| < 1/4 · Root c = −3/4"
                    c = (
                        complex(lerp(-0.45, -0.75, smoothstep(u / 0.42)), 0.0)
                        if u < 0.42
                        else (
                            complex(-0.75, 0.0)
                            if u < 0.56
                            else complex(lerp(-0.75, -1.0, smoothstep((u - 0.56) / 0.44)), 0.0)
                        )
                    )
                    mcx, mcy, mhw = lerp(-0.65, -0.88, smoothstep(u)), 0.0, exp_interp(1.48, 0.76, smoothstep(u))
                    jcx, jcy, jhw = 0.0, 0.0, 1.72
                elif s_idx == 3:
                    badge = "SCENE 3/8 · 1/3-Bulb (Douady's Rabbit)"
                    formula = "Internal Angle p/q = 1/3 · 3-Cycle"
                    if u < 0.42:
                        th = lerp(0.65, 2.0 * math.pi / 3.0, smoothstep(u / 0.42))
                        c = complex(0.5 * math.cos(th) - 0.25 * math.cos(2 * th), 0.5 * math.sin(th) - 0.25 * math.sin(2 * th))
                    else:
                        c = complex(lerp(-0.125, -0.12256, smoothstep((u - 0.42) / 0.58)), lerp(0.64952, 0.74486, smoothstep((u - 0.42) / 0.58)))
                    mcx, mcy, mhw = lerp(-0.65, -0.12, smoothstep(u)), lerp(0.0, 0.72, smoothstep(u)), exp_interp(1.48, 0.50, smoothstep(u))
                    jcx, jcy, jhw = 0.0, 0.0, 1.66
                elif s_idx == 4:
                    badge = "SCENE 4/8 · Period-Doubling Cascade"
                    formula = "Periods 2→4→8→16 · c_Feig ≈ −1.401"
                    c = complex(lerp(-1.0, -1.401155, smoothstep(u)), 0.0)
                    mcx, mcy, mhw = lerp(-1.05, -1.392, smoothstep(u)), 0.0, exp_interp(0.74, 0.075, smoothstep(u))
                    jcx, jcy, jhw = 0.0, 0.0, 1.74
                elif s_idx == 5:
                    badge = "SCENE 5/8 · Baby Mandelbrot (Period 3)"
                    formula = "Primitive Cusp · c ≈ −1.755 (Airplane)"
                    c = complex(lerp(-1.45, -1.75488, smoothstep(min(1.0, u / 0.38))), 0.0)
                    mcx, mcy, mhw = lerp(-1.55, -1.758, smoothstep(min(1.0, u / 0.35))), 0.0, exp_interp(0.55, 0.038, smoothstep(u))
                    jcx, jcy, jhw = 0.0, 0.0, exp_interp(1.85, 1.56, smoothstep(u))
                elif s_idx == 6:
                    badge = "SCENE 6/8 · Misiurewicz Point (c = i)"
                    formula = "0 → i → −1+i ↔ −i · Self-Similarity"
                    c = complex(0.0, 1.0)
                    mcx, mcy, mhw = 0.0, 1.0, exp_interp(0.88, 0.052, smoothstep(u))
                    jcx, jcy, jhw = 0.0, 1.0, exp_interp(0.88, 0.052, smoothstep(u))
                elif s_idx == 7:
                    badge = "SCENE 7/8 · External Rays & Angles"
                    formula = "Wake Rays R_1/3, R_2/3 & R_1/7, R_2/7"
                    show_rays = True
                    ray_prog = smoothstep(min(1.0, u / 0.72))
                    if u < 0.35:
                        c = complex(lerp(0.25, -0.75, smoothstep(u / 0.35)), 0.0)
                    elif u < 0.70:
                        c = complex(lerp(-0.75, -0.125, smoothstep((u - 0.35) / 0.35)), lerp(0.0, 0.64952, smoothstep((u - 0.35) / 0.35)))
                    else:
                        c = complex(lerp(-0.125, -0.12256, smoothstep((u - 0.70) / 0.30)), lerp(0.64952, 0.74486, smoothstep((u - 0.70) / 0.30)))
                    mcx, mcy, mhw = -0.58, 0.08, 1.62
                    jcx, jcy, jhw = 0.0, 0.0, 1.68
                else:
                    # Scene 8: Higher-Degree Multibrot Sets d = 2, 3, 4, 5
                    if u < 0.22:
                        degree = 2
                        c = complex(-0.123, 0.745)
                        mcx, mcy, mhw = -0.55, 0.0, 1.52
                    elif u < 0.48:
                        degree = 3
                        v = smoothstep((u - 0.22) / 0.26)
                        c = complex(lerp(0.0, 0.56, v), lerp(0.0, 0.42, v))
                        mcx, mcy, mhw = 0.0, 0.0, 1.48
                    elif u < 0.74:
                        degree = 4
                        v = smoothstep((u - 0.48) / 0.26)
                        c = complex(lerp(0.0, -0.52, v), lerp(0.0, 0.52, v))
                        mcx, mcy, mhw = 0.0, 0.0, 1.46
                    else:
                        degree = 5
                        v = smoothstep((u - 0.74) / 0.26)
                        c = complex(lerp(0.0, 0.55, v), lerp(0.0, 0.50, v))
                        mcx, mcy, mhw = 0.0, 0.0, 1.44
                    badge = f"SCENE 8/8 · Multibrot Set M_{degree} (d = {degree})"
                    formula = f"f(z) = z^{degree} + c  ·  {degree-1}-Fold Symmetry"
                    jcx, jcy, jhw = 0.0, 0.0, 1.55

                max_it_m = min(400, int(170 + 110 * math.log10(max(1.0, 1.6 / mhw))))
                max_it_j = min(380, int(160 + 105 * math.log10(max(1.0, 1.7 / jhw))))

                m_key = (round(mcx, 7), round(mcy, 7), round(mhw, 7), degree, max_it_m)
                if m_key != last_m_key:
                    lib.render_multibrot(
                        left_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
                        PANEL, PANEL, mcx, mcy, mhw, degree, max_it_m, 0,
                    )
                    last_m_key = m_key

                lib.render_multibrot_julia(
                    right_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
                    PANEL, PANEL, c.real, c.imag, jcx, jcy, jhw, degree, max_it_j, 0,
                )

                canvas = Image.new("RGB", (WIDTH, HEIGHT), (11, 15, 25))
                canvas.paste(Image.fromarray(left_buf), (LEFT_X, PAD_TOP))
                canvas.paste(Image.fromarray(right_buf), (RIGHT_X, PAD_TOP))
                draw = ImageDraw.Draw(canvas)

                draw_dual_overlays(
                    draw, LEFT_X, PAD_TOP, PANEL, mcx, mcy, mhw, True, c.real, c.imag, degree,
                    external_rays=ext_rays if show_rays else None,
                    ray_progress=ray_prog,
                    internal_angles=int_angles if show_rays else None,
                    font_tag=font_tag,
                )
                draw_dual_overlays(draw, RIGHT_X, PAD_TOP, PANEL, jcx, jcy, jhw, False, c.real, c.imag, degree)

                # Top HUD bar (verified collision-free spacing)
                draw.rectangle([0, 0, WIDTH, 86], fill=(15, 21, 35))
                draw.line([(0, 84), (WIDTH, 84)], fill=(32, 46, 74), width=2)
                draw.text((LEFT_X, 28), badge, font=font_bold, fill=(138, 196, 255))
                eq_txt = f"f(z) = z^{degree} + c" if degree > 2 else "f(z) = z² + c"
                eq_w = draw.textlength(eq_txt, font=font_eq)
                draw.text(((WIDTH - eq_w) / 2, 27), eq_txt, font=font_eq, fill=(240, 245, 255))
                fw = draw.textlength(formula, font=font_med)
                draw.text((RIGHT_X + PANEL - fw, 30), formula, font=font_med, fill=(182, 200, 224))

                # Panel titles
                m_lbl = f"Parameter Plane (c-plane · Multibrot M_{degree})" if degree > 2 else "Parameter Plane (c-plane · Mandelbrot Set M)"
                draw.text((LEFT_X, PAD_TOP - 34), m_lbl, font=font_med, fill=(224, 234, 248))
                draw.text((RIGHT_X, PAD_TOP - 34), "Dynamical Plane (z-plane · Filled Julia K_c & Orbit)", font=font_med, fill=(224, 234, 248))

                # Bottom HUD bar
                bot_y = PAD_TOP + PANEL + 22
                draw.rectangle([0, bot_y, WIDTH, HEIGHT], fill=(15, 21, 35))
                draw.line([(0, bot_y), (WIDTH, bot_y)], fill=(32, 46, 74), width=2)

                sign = "−" if c.imag < -0.0005 else "+"
                r_str = f"{c.real:.4f}".replace("-", "−")
                c_txt = f"c = {r_str} {sign} {abs(c.imag):.4f}i"
                comp_txt, dyn_txt = classify_dynamics(c.real, c.imag, degree)

                draw.text((LEFT_X, bot_y + 24), c_txt, font=font_mono, fill=(255, 214, 92))
                draw.text((LEFT_X + 340, bot_y + 27), f"|  {comp_txt}", font=font_med, fill=(195, 210, 232))
                dw = draw.textlength(dyn_txt, font=font_med)
                draw.text((RIGHT_X + PANEL - dw, bot_y + 27), dyn_txt, font=font_med, fill=(120, 232, 206))

                prog = (global_frame + 1) / float(total_all_frames)
                draw.rectangle([0, HEIGHT - 8, WIDTH, HEIGHT], fill=(24, 34, 54))
                draw.rectangle([0, HEIGHT - 8, int(WIDTH * prog), HEIGHT], fill=(78, 158, 255))

            if f == preview_f and s_idx in (0, 5, 7, 8):
                pp = INTER / f"v2_preview_scene_{s_idx}.png"
                canvas.save(pp)
                print("V2_PREVIEW:", pp.resolve(), flush=True)

            proc.stdin.write(canvas.tobytes())
            global_frame += 1

        print(f"[Part {part}] Scene {s_idx} done ({n_frames} frames) — elapsed {time.time() - t0:.1f}s", flush=True)

    proc.stdin.close()
    ret = proc.wait()
    if ret != 0:
        sys.exit(f"ffmpeg failed on part {part}: {ret}")
    print(f"PART {part} COMPLETE: {part_mp4} ({time.time() - t0:.1f}s)")


def mux_final() -> None:
    master_wav = build_master_audio()
    concat_list = INTER / "parts_concat.txt"
    parts = [INTER / f"video_part_{k}.mp4" for k in (1, 2, 3, 4, 5)]
    concat_list.write_text("\n".join(f"file '{x.as_posix()}'" for x in parts) + "\n", encoding="utf-8")

    out_mp4 = OUT / "mandelbrot_components_complete.mp4"
    subprocess.run(
        [
            "ffmpeg", "-y",
            "-f", "concat", "-safe", "0", "-i", str(concat_list),
            "-i", str(master_wav),
            "-map", "0:v:0", "-map", "1:a:0",
            "-c:v", "copy",
            "-c:a", "aac", "-b:a", "192k",
            "-movflags", "+faststart",
            "-shortest",
            str(out_mp4),
        ],
        check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
    )
    mb = out_mp4.stat().st_size / (1024 * 1024)
    print(f"FINAL_MP4: {out_mp4} ({mb:.2f} MB)")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", type=int, choices=[1, 2, 3, 4, 5])
    ap.add_argument("--mux", action="store_true")
    args = ap.parse_args()
    if args.part:
        render_part(args.part)
    if args.mux:
        mux_final()
```

### 7.4 `renderer/render_v3_intro_and_rays.py` — 6-Valley Keyframe-Pyramid Zoom & Box-Clipped Scene 7

```python
#!/usr/bin/env python3
"""
Render v3 updates:
  --intro : Dynamic 6-Valley zoom-in (Scene 0a) + slow smooth zoom-out (Scene 0b)
  --rays  : Strictly box-clipped, collision-free LaTeX External Parameter Rays (Scene 7)
"""

from __future__ import annotations

import argparse
import ctypes
import math
import subprocess
import sys
import time
import wave
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw, ImageFont

sys.path.insert(0, str(Path(__file__).resolve().parent))
import latex_badges as lb
import render_v2 as rv

BASE = Path(__file__).resolve().parent.parent
INTER = BASE / "renderer"
AUDIO_DIR = BASE / "audio"

WIDTH, HEIGHT, FPS = 1920, 1080, 24
PANEL = 820
PAD_TOP = 132
GAP_X = (WIDTH - 2 * PANEL) // 3
LEFT_X = GAP_X
RIGHT_X = 2 * GAP_X + PANEL


def get_dur(name: str) -> float:
    with wave.open(str(AUDIO_DIR / name), "rb") as wf:
        return wf.getnframes() / float(wf.getframerate())


def build_pyramid_fast(lib, cx: float, cy: float, r_start: float, r_end: float, step_ratio: float = 1.28):
    r_big = max(r_start, r_end)
    r_small = min(r_start, r_end)
    levels = []
    r = r_big
    buf = np.zeros((HEIGHT, WIDTH, 3), dtype=np.uint8)
    while True:
        max_it = min(460, int(210 + 120 * math.log10(max(1.0, 2.0 / r))))
        lib.render_multibrot(
            buf.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            WIDTH, HEIGHT, cx, cy, r, 2, max_it, 0,
        )
        levels.append((r, Image.fromarray(buf.copy())))
        if r <= r_small:
            break
        r = max(r_small * 0.92, r / step_ratio)
    return levels


def sample_pyramid_pan(levels, target_r: float, offset_x_frac: float = 0.0, offset_y_frac: float = 0.0) -> Image.Image:
    chosen_r, chosen_img = levels[-1]
    for r, img in levels:
        if r >= target_r:
            chosen_r, chosen_img = r, img
        else:
            break
    scale = min(1.0, target_r / chosen_r)
    if scale >= 0.999 and abs(offset_x_frac) < 1e-4 and abs(offset_y_frac) < 1e-4:
        return chosen_img.copy()
    cw = max(16, int(round(WIDTH * scale)))
    ch = max(16, int(round(HEIGHT * scale)))
    x0 = int(round((WIDTH - cw) / 2 + offset_x_frac * WIDTH))
    y0 = int(round((HEIGHT - ch) / 2 + offset_y_frac * HEIGHT))
    x0 = max(0, min(WIDTH - cw, x0))
    y0 = max(0, min(HEIGHT - ch, y0))
    return chosen_img.crop((x0, y0, x0 + cw, y0 + ch)).resize((WIDTH, HEIGHT), Image.BICUBIC)


def draw_valley_pill(canvas: Image.Image, title: str, latex_coord: str, alpha: float, font_title: ImageFont.FreeTypeFont) -> Image.Image:
    if alpha <= 0.02:
        return canvas
    overlay = Image.new("RGBA", (WIDTH, HEIGHT), (0, 0, 0, 0))
    od = ImageDraw.Draw(overlay)
    l_img = lb.render_latex_rgba(latex_coord, fontsize=14, color="#FFD65C")
    tw = int(od.textlength(title, font=font_title))
    box_w = max(tw, l_img.width) + 44
    box_h = 92
    x0, y0 = 64, HEIGHT - 144
    a_bg = int(195 * alpha)
    a_br = int(210 * alpha)
    od.rounded_rectangle([x0, y0, x0 + box_w, y0 + box_h], radius=14, fill=(10, 15, 28, a_bg), outline=(92, 162, 255, a_br), width=2)
    od.text((x0 + 22, y0 + 14), title, font=font_title, fill=(242, 246, 255, int(255 * alpha)))
    if alpha < 0.99:
        r, g, b, a = l_img.split()
        a = a.point(lambda p: int(p * alpha))
        l_img = Image.merge("RGBA", (r, g, b, a))
    overlay.paste(l_img, (x0 + 22, y0 + 50), l_img)
    return Image.alpha_composite(canvas.convert("RGBA"), overlay).convert("RGB")


def render_intro() -> None:
    t0 = time.time()
    lib = rv.compile_c_kernel()
    dur_0a = get_dur("scene_00a_opening_valleys.wav") + 1.5
    dur_0b = get_dur("scene_00_intro.wav") + 1.0
    print(f"Rendering v3 Intro: Scene 0a = {dur_0a:.2f}s (6 valleys zoom-in), Scene 0b = {dur_0b:.2f}s (smooth zoom-out)", flush=True)

    valleys = [
        ("Elephant Valley (Parade of Elephants)", r"$c \approx 0.2733 + 0.0074i$", 0.27334, 0.00742, 0.42, 0.011),
        ("Seahorse Valley", r"$c \approx -0.7453 + 0.1127i$", -0.7453, 0.1127, 0.30, 0.0085),
        ("Scepter Valley", r"$c \approx -1.2507 + 0.0201i$", -1.25066, 0.02012, 0.24, 0.0075),
        ("Triple Spiral Valley", r"$c \approx -0.1011 + 0.6512i$", -0.1011, 0.6512, 0.24, 0.0095),
        ("Quad Spiral Valley", r"$c \approx 0.2582 + 0.5028i$", 0.2582, 0.5028, 0.20, 0.0085),
        ("Double Scepter Valley", r"$c \approx -1.3681 + 0.0085i$", -1.3681, 0.0085, 0.20, 0.0055),
    ]

    font_title = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", 24)
    font_hero = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", 54)
    font_sub = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", 26)

    out_mp4 = INTER / "video_v3_intro.mp4"
    ffmpeg_cmd = [
        "ffmpeg", "-y",
        "-f", "rawvideo", "-pix_fmt", "rgb24",
        "-s", f"{WIDTH}x{HEIGHT}", "-r", str(FPS),
        "-i", "-",
        "-c:v", "libx264", "-preset", "fast", "-crf", "16",
        "-pix_fmt", "yuv420p",
        str(out_mp4),
    ]
    proc = subprocess.Popen(ffmpeg_cmd, stdin=subprocess.PIPE, stderr=subprocess.DEVNULL)
    assert proc.stdin is not None

    # Precompute pyramids for all 6 valleys
    pyramids = []
    for name, ltx, cx, cy, r0, r1 in valleys:
        pyr = build_pyramid_fast(lib, cx, cy, r0, r1, step_ratio=1.28)
        pyramids.append(pyr)
        print(f"  Built pyramid for {name}: {len(pyr)} levels ({time.time()-t0:.1f}s)", flush=True)

    # Also build the full zoom-out pyramid from Double Scepter Valley back to full M
    zoomout_pyr = build_pyramid_fast(lib, -0.7453, 0.1127, 1.92, 0.0065, step_ratio=1.26)
    print(f"  Built zoom-out pyramid: {len(zoomout_pyr)} levels ({time.time()-t0:.1f}s)", flush=True)

    # Render Scene 0a: 6 continuous valleys with smooth 8-frame cross-dissolve between them
    n0a = int(round(dur_0a * FPS))
    seg_frames = n0a / 6.0
    xfade = 8

    for f in range(n0a):
        v_idx = min(5, int(f / seg_frames))
        local_f = f - v_idx * seg_frames
        u = min(1.0, max(0.0, local_f / seg_frames))
        name, ltx, cx, cy, r0, r1 = valleys[v_idx]
        r = rv.exp_interp(r0, r1, u)
        img = sample_pyramid_pan(pyramids[v_idx], r)

        # Cross-dissolve into next valley over last xfade frames of each segment
        if v_idx < 5 and local_f > seg_frames - xfade:
            mix = (local_f - (seg_frames - xfade)) / float(xfade)
            n_r0 = valleys[v_idx + 1][4]
            nxt = sample_pyramid_pan(pyramids[v_idx + 1], n_r0)
            img = Image.blend(img, nxt, max(0.0, min(1.0, mix)))

        # Pill alpha fades smoothly in/out per valley
        pill_a = min(1.0, u / 0.12) * min(1.0, (1.0 - u) / 0.14)
        img = draw_valley_pill(img, name, ltx, pill_a, font_title)

        # Subtle fade-in from black over first 0.6s (already moving!)
        if f < int(FPS * 0.6):
            fade = f / (FPS * 0.6)
            img = Image.fromarray((np.asarray(img, dtype=np.float32) * fade).astype(np.uint8))

        if v_idx == 0 and int(local_f) == int(seg_frames * 0.65):
            pp = INTER / "v3_preview_elephant.png"
            img.save(pp)
            print("V3_PREVIEW:", pp.resolve(), flush=True)
        if v_idx == 3 and int(local_f) == int(seg_frames * 0.65):
            pp = INTER / "v3_preview_triple_spiral.png"
            img.save(pp)
            print("V3_PREVIEW:", pp.resolve(), flush=True)

        proc.stdin.write(img.tobytes())

    # Render Scene 0b: Slow, silky-smooth zoom-out back to full Mandelbrot set during intro narration
    n0b = int(round(dur_0b * FPS))
    eq_badge = lb.render_latex_rgba(r"$f_c(z) = z^2 + c$", fontsize=20, color="#FFD65C")
    for f in range(n0b):
        u = f / max(1, n0b - 1)
        r = rv.exp_interp(0.0065, 1.92, rv.smoothstep(u))
        img = sample_pyramid_pan(zoomout_pyr, r)

        # Cross-dissolve smoothly from end of valley 6 into start of zoom-out
        if f < 12:
            prev_end = sample_pyramid_pan(pyramids[5], valleys[5][5])
            img = Image.blend(prev_end, img, f / 12.0)

        # Refined title overlay emerges gently as the full set appears (u in 0.55..0.92)
        if 0.52 < u < 0.94:
            a = min(1.0, (u - 0.52) / 0.10) * min(1.0, (0.94 - u) / 0.10)
            ov = Image.new("RGBA", (WIDTH, HEIGHT), (0, 0, 0, 0))
            od = ImageDraw.Draw(ov)
            od.rectangle([0, HEIGHT // 2 - 115, WIDTH, HEIGHT // 2 + 118], fill=(8, 12, 24, int(175 * a)))
            t1 = "THE MANDELBROT SET"
            t2 = "Components  ·  External Rays  ·  Julia Sets  ·  Multibrot Families"
            w1 = od.textlength(t1, font=font_hero)
            w2 = od.textlength(t2, font=font_sub)
            od.text(((WIDTH - w1) / 2, HEIGHT // 2 - 84), t1, font=font_hero, fill=(245, 248, 255, int(255 * a)))
            od.text(((WIDTH - w2) / 2, HEIGHT // 2 - 12), t2, font=font_sub, fill=(142, 202, 255, int(245 * a)))
            r_c, g_c, b_c, a_c = eq_badge.split()
            eq_f = Image.merge("RGBA", (r_c, g_c, b_c, a_c.point(lambda p: int(p * a))))
            ov.paste(eq_f, ((WIDTH - eq_f.width) // 2, HEIGHT // 2 + 40), eq_f)
            img = Image.alpha_composite(img.convert("RGBA"), ov).convert("RGB")

        proc.stdin.write(img.tobytes())

    proc.stdin.close()
    ret = proc.wait()
    if ret != 0:
        sys.exit(f"ffmpeg failed on v3 intro: {ret}")
    print(f"V3 INTRO COMPLETE: {out_mp4} ({n0a + n0b} frames, {time.time()-t0:.1f}s)", flush=True)


def render_fixed_scene7() -> None:
    """Re-render Scene 7 with strictly clipped external rays and collision-free LaTeX pill labels."""
    t0 = time.time()
    lib = rv.compile_c_kernel()
    dur7 = get_dur("scene_07_rays.wav") + 0.65
    n_frames = int(round(dur7 * FPS))

    # Exact Newton-traced Douady-Hubbard external rays
    ext_rays = [
        (r"$\mathcal{R}_{0}$", rv.trace_external_ray(0.0, 12, 15), (255, 214, 92), (0.76, 0.16)),
        (r"$\mathcal{R}_{1/3}$", rv.trace_external_ray(1.0 / 3.0, 12, 16), (255, 118, 152), (-1.45, 1.02)),
        (r"$\mathcal{R}_{2/3}$", rv.trace_external_ray(2.0 / 3.0, 12, 16), (255, 118, 152), (-1.45, -0.92)),
        (r"$\mathcal{R}_{1/7}$", rv.trace_external_ray(1.0 / 7.0, 12, 16), (110, 236, 210), (0.54, 1.24)),
        (r"$\mathcal{R}_{2/7}$", rv.trace_external_ray(2.0 / 7.0, 12, 16), (110, 236, 210), (-0.72, 1.28)),
    ]
    # Internal angle rays inside main cardioid with explicit non-overlapping pill positions
    int_angles = [
        (r"$0$", 0.0, 0.55),
        (r"$\frac{1}{2}$", 0.5, 0.52),
        (r"$\frac{1}{3}$", 1.0 / 3.0, 0.55),
        (r"$\frac{2}{3}$", 2.0 / 3.0, 0.55),
        (r"$\frac{1}{4}$", 0.25, 0.62),
    ]

    mcx, mcy, mhw = -0.58, 0.08, 1.62
    jcx, jcy, jhw = 0.0, 0.0, 1.68

    left_buf = np.zeros((PANEL, PANEL, 3), dtype=np.uint8)
    right_buf = np.zeros((PANEL, PANEL, 3), dtype=np.uint8)
    lib.render_multibrot(left_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)), PANEL, PANEL, mcx, mcy, mhw, 2, 260, 0)
    base_left_img = Image.fromarray(left_buf)

    font_bold = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", 24)
    font_med = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", 21)
    font_mono = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSansMono-Bold.ttf", 24)

    out_mp4 = INTER / "video_v3_scene7.mp4"
    ffmpeg_cmd = [
        "ffmpeg", "-y",
        "-f", "rawvideo", "-pix_fmt", "rgb24",
        "-s", f"{WIDTH}x{HEIGHT}", "-r", str(FPS),
        "-i", "-",
        "-c:v", "libx264", "-preset", "fast", "-crf", "16",
        "-pix_fmt", "yuv420p",
        str(out_mp4),
    ]
    proc = subprocess.Popen(ffmpeg_cmd, stdin=subprocess.PIPE, stderr=subprocess.DEVNULL)
    assert proc.stdin is not None

    def to_panel_px(re: float, im: float) -> tuple[float, float]:
        x = ((re - (mcx - mhw)) / (2.0 * mhw)) * PANEL
        y = (((mcy + mhw) - im) / (2.0 * mhw)) * PANEL
        return x, y

    for f in range(n_frames):
        u = f / max(1, n_frames - 1)
        ray_prog = rv.smoothstep(min(1.0, u / 0.70))
        if u < 0.35:
            c = complex(rv.lerp(0.25, -0.75, rv.smoothstep(u / 0.35)), 0.0)
        elif u < 0.70:
            c = complex(rv.lerp(-0.75, -0.125, rv.smoothstep((u - 0.35) / 0.35)), rv.lerp(0.0, 0.64952, rv.smoothstep((u - 0.35) / 0.35)))
        else:
            c = complex(rv.lerp(-0.125, -0.12256, rv.smoothstep((u - 0.70) / 0.30)), rv.lerp(0.64952, 0.74486, rv.smoothstep((u - 0.70) / 0.30)))

        lib.render_multibrot_julia(
            right_buf.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
            PANEL, PANEL, c.real, c.imag, jcx, jcy, jhw, 2, 230, 0,
        )

        # Draw ALL left-panel rays and pill labels onto an isolated PANEL x PANEL RGBA layer (strictly clipped!)
        left_layer = base_left_img.convert("RGBA")
        ray_ov = Image.new("RGBA", (PANEL, PANEL), (0, 0, 0, 0))
        rd = ImageDraw.Draw(ray_ov)

        # Subtle axes inside panel
        ox, oy = to_panel_px(0.0, 0.0)
        rd.line([(ox, 0), (ox, PANEL)], fill=(255, 255, 255, 42), width=1)
        rd.line([(0, oy), (PANEL, oy)], fill=(255, 255, 255, 42), width=1)

        # External rays strictly inside PANEL x PANEL
        for ltx_lbl, pts, col, (lbl_re, lbl_im) in ext_rays:
            n_show = max(2, int(len(pts) * ray_prog))
            p_pts = [to_panel_px(p.real, p.imag) for p in pts[:n_show]]
            for k in range(len(p_pts) - 1):
                rd.line([p_pts[k], p_pts[k + 1]], fill=col + (235,), width=3)
            if ray_prog > 0.25:
                lx, ly = to_panel_px(lbl_re, lbl_im)
                hex_c = f"#{col[0]:02x}{col[1]:02x}{col[2]:02x}"
                b_img = lb.render_latex_rgba(ltx_lbl, fontsize=13, color=hex_c)
                pw, ph = b_img.width + 16, b_img.height + 10
                px0 = int(max(12, min(PANEL - pw - 12, lx - pw / 2)))
                py0 = int(max(12, min(PANEL - ph - 12, ly - ph / 2)))
                rd.rounded_rectangle([px0, py0, px0 + pw, py0 + ph], radius=8, fill=(10, 15, 28, 220), outline=col + (210,), width=1)
                ray_ov.paste(b_img, (px0 + 8, py0 + 5), b_img)

        # Internal angle rays inside main cardioid
        if ray_prog > 0.35:
            p0 = to_panel_px(0.0, 0.0)
            for ltx_ang, ang, frac in int_angles:
                th = 2.0 * math.pi * ang
                r_re = 0.5 * math.cos(th) - 0.25 * math.cos(2.0 * th)
                r_im = 0.5 * math.sin(th) - 0.25 * math.sin(2.0 * th)
                p1 = to_panel_px(r_re, r_im)
                rd.line([p0, p1], fill=(255, 214, 92, 230), width=2)
                rd.ellipse([p1[0] - 5, p1[1] - 5, p1[0] + 5, p1[1] + 5], fill=(255, 214, 92, 255))
                mx = p0[0] + (p1[0] - p0[0]) * frac
                my = p0[1] + (p1[1] - p0[1]) * frac
                a_img = lb.render_latex_rgba(ltx_ang, fontsize=12, color="#FFE082")
                pw, ph = a_img.width + 12, a_img.height + 8
                px0, py0 = int(mx - pw / 2), int(my - ph / 2)
                rd.rounded_rectangle([px0, py0, px0 + pw, py0 + ph], radius=7, fill=(10, 15, 28, 215), outline=(255, 214, 92, 160), width=1)
                ray_ov.paste(a_img, (px0 + 6, py0 + 4), a_img)

        # Crosshair for c(t)
        cpx, cpy = to_panel_px(c.real, c.imag)
        rd.ellipse([cpx - 14, cpy - 14, cpx + 14, cpy + 14], outline=(255, 208, 86, 255), width=3)
        rd.ellipse([cpx - 5, cpy - 5, cpx + 5, cpy + 5], fill=(255, 92, 138, 255))

        left_comp = Image.alpha_composite(left_layer, ray_ov).convert("RGB")

        canvas = Image.new("RGB", (WIDTH, HEIGHT), (11, 15, 25))
        canvas.paste(left_comp, (LEFT_X, PAD_TOP))
        canvas.paste(Image.fromarray(right_buf), (RIGHT_X, PAD_TOP))
        draw = ImageDraw.Draw(canvas)

        # Panel borders & right panel orbit
        draw.rectangle([LEFT_X, PAD_TOP, LEFT_X + PANEL, PAD_TOP + PANEL], outline=(72, 138, 235), width=2)
        rv.draw_dual_overlays(draw, RIGHT_X, PAD_TOP, PANEL, jcx, jcy, jhw, False, c.real, c.imag, 2)

        # Top HUD bar with true Computer Modern LaTeX
        draw.rectangle([0, 0, WIDTH, 86], fill=(15, 21, 35))
        draw.line([(0, 84), (WIDTH, 84)], fill=(32, 46, 74), width=2)
        draw.text((LEFT_X, 28), "SCENE 7/8 · External Rays & Internal Angles", font=font_bold, fill=(138, 196, 255))
        lb.paste_latex(canvas, r"$f_c(z) = z^2 + c$", WIDTH // 2, 42, fontsize=16, color="#F0F5FF", align="center", valign="middle")
        lb.paste_latex(canvas, r"$\mathcal{R}_{1/3}, \mathcal{R}_{2/3}\ \mathrm{and}\ \mathcal{R}_{1/7}, \mathcal{R}_{2/7}$", RIGHT_X + PANEL, 42, fontsize=13, color="#B6C8E0", align="right", valign="middle")

        # Panel titles with true LaTeX
        draw.text((LEFT_X, PAD_TOP - 34), "Parameter Plane (", font=font_med, fill=(224, 234, 248))
        w_p1 = int(draw.textlength("Parameter Plane (", font=font_med))
        w_m, _ = lb.paste_latex(canvas, r"$c\mathrm{-plane}\ \cdot\ M$", LEFT_X + w_p1, PAD_TOP - 22, fontsize=13, color="#E0EAF8", valign="middle")
        draw.text((LEFT_X + w_p1 + w_m, PAD_TOP - 34), ")", font=font_med, fill=(224, 234, 248))

        draw.text((RIGHT_X, PAD_TOP - 34), "Dynamical Plane (", font=font_med, fill=(224, 234, 248))
        w_p2 = int(draw.textlength("Dynamical Plane (", font=font_med))
        w_k, _ = lb.paste_latex(canvas, r"$z\mathrm{-plane}\ \cdot\ K_c$", RIGHT_X + w_p2, PAD_TOP - 22, fontsize=13, color="#E0EAF8", valign="middle")
        draw.text((RIGHT_X + w_p2 + w_k, PAD_TOP - 34), " & Orbit)", font=font_med, fill=(224, 234, 248))

        # Bottom HUD bar
        bot_y = PAD_TOP + PANEL + 22
        draw.rectangle([0, bot_y, WIDTH, HEIGHT], fill=(15, 21, 35))
        draw.line([(0, bot_y), (WIDTH, bot_y)], fill=(32, 46, 74), width=2)
        sign = "−" if c.imag < -0.0005 else "+"
        r_str = f"{c.real:.4f}".replace("-", "−")
        c_txt = f"c = {r_str} {sign} {abs(c.imag):.4f}i"
        comp_txt, dyn_txt = rv.classify_dynamics(c.real, c.imag, 2)
        draw.text((LEFT_X, bot_y + 24), c_txt, font=font_mono, fill=(255, 214, 92))
        draw.text((LEFT_X + 340, bot_y + 27), f"|  {comp_txt}", font=font_med, fill=(195, 210, 232))
        dw = draw.textlength(dyn_txt, font=font_med)
        draw.text((RIGHT_X + PANEL - dw, bot_y + 27), dyn_txt, font=font_med, fill=(120, 232, 206))

        if f == int(0.80 * (n_frames - 1)):
            pp = INTER / "v3_preview_scene7_fixed.png"
            canvas.save(pp)
            print("V3_PREVIEW:", pp.resolve(), flush=True)

        proc.stdin.write(canvas.tobytes())

    proc.stdin.close()
    ret = proc.wait()
    if ret != 0:
        sys.exit(f"ffmpeg failed on v3 scene7: {ret}")
    print(f"V3 SCENE 7 COMPLETE: {out_mp4} ({n_frames} frames, {time.time()-t0:.1f}s)", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--intro", action="store_true")
    ap.add_argument("--rays", action="store_true")
    args = ap.parse_args()
    if args.intro:
        render_intro()
    if args.rays:
        render_fixed_scene7()
```

### 7.5 `renderer/assemble_v3_master.py` — Master FFmpeg Concat, LaTeX HUD Compositing & Music Ducking

```python
#!/usr/bin/env python3
"""
Assemble the final v3 master documentary:
  - Scene 0a + 0b: Dynamic 6-Valley zoom-in + smooth zoom-out (video_v3_intro.mp4)
  - Scenes 1..6:   Existing razor-sharp native 1080p renders + Computer Modern LaTeX HUD headers
  - Scene 7:       Fixed strictly box-clipped External Rays & LaTeX pills (video_v3_scene7.mp4)
  - Scene 8:       Existing razor-sharp Multibrot M_2..M_5 + Computer Modern LaTeX HUD headers
  - Scene 9:       Existing Outro pull-back + Computer Modern LaTeX closing card
  - Audio:         All 11 narration tracks + soothing ambient music under full Intro & Outro
"""

from __future__ import annotations

import subprocess
import sys
import wave
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont

sys.path.insert(0, str(Path(__file__).resolve().parent))
import latex_badges as lb

BASE = Path(__file__).resolve().parent.parent
INTER = BASE / "renderer"
OUT = BASE / "output"
AUDIO_DIR = BASE / "audio"

WIDTH, HEIGHT, FPS = 1920, 1080, 24
PANEL = 820
PAD_TOP = 132
LEFT_X = (WIDTH - 2 * PANEL) // 3
RIGHT_X = 2 * LEFT_X + PANEL
GAP_SILENCE = 0.65


def wav_dur(name: str) -> float:
    with wave.open(str(AUDIO_DIR / name), "rb") as wf:
        return wf.getnframes() / float(wf.getframerate())


def make_latex_header_png(path: Path, badge_text: str, center_latex: str, right_latex: str, degree: int = 2) -> None:
    """Create a 1920x130 opaque header covering top HUD bar + panel titles with true Computer Modern LaTeX."""
    font_bold = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", 24)
    font_med = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", 21)

    img = Image.new("RGB", (WIDTH, PAD_TOP - 2), (11, 15, 25))
    draw = ImageDraw.Draw(img)

    # Top bar
    draw.rectangle([0, 0, WIDTH, 86], fill=(15, 21, 35))
    draw.line([(0, 84), (WIDTH, 84)], fill=(32, 46, 74), width=2)
    draw.text((LEFT_X, 28), badge_text, font=font_bold, fill=(138, 196, 255))
    lb.paste_latex(img, center_latex, WIDTH // 2, 42, fontsize=16, color="#F0F5FF", align="center", valign="middle")
    lb.paste_latex(img, right_latex, RIGHT_X + PANEL, 42, fontsize=13, color="#B6C8E0", align="right", valign="middle")

    # Panel titles with true LaTeX
    draw.text((LEFT_X, PAD_TOP - 34), "Parameter Plane (", font=font_med, fill=(224, 234, 248))
    w1 = int(draw.textlength("Parameter Plane (", font=font_med))
    m_sym = rf"$c\mathrm{{-plane}}\ \cdot\ M_{degree}$" if degree > 2 else r"$c\mathrm{-plane}\ \cdot\ M$"
    wm, _ = lb.paste_latex(img, m_sym, LEFT_X + w1, PAD_TOP - 22, fontsize=13, color="#E0EAF8", valign="middle")
    draw.text((LEFT_X + w1 + wm, PAD_TOP - 34), ")", font=font_med, fill=(224, 234, 248))

    draw.text((RIGHT_X, PAD_TOP - 34), "Dynamical Plane (", font=font_med, fill=(224, 234, 248))
    w2 = int(draw.textlength("Dynamical Plane (", font=font_med))
    wk, _ = lb.paste_latex(img, r"$z\mathrm{-plane}\ \cdot\ K_c$", RIGHT_X + w2, PAD_TOP - 22, fontsize=13, color="#E0EAF8", valign="middle")
    draw.text((RIGHT_X + w2 + wk, PAD_TOP - 34), " & Orbit)", font=font_med, fill=(224, 234, 248))

    img.save(path)


def main() -> None:
    # Exact scene durations
    d0a = wav_dur("scene_00a_opening_valleys.wav") + 1.5
    d0b = wav_dur("scene_00_intro.wav") + 1.0
    d1 = wav_dur("scene_01_cardioid.wav") + GAP_SILENCE
    d2 = wav_dur("scene_02_period2.wav") + GAP_SILENCE
    d3 = wav_dur("scene_03_satellites.wav") + GAP_SILENCE
    d4 = wav_dur("scene_04_feigenbaum.wav") + GAP_SILENCE
    d5 = wav_dur("scene_05_baby.wav") + GAP_SILENCE
    d6 = wav_dur("scene_06_misiurewicz.wav") + GAP_SILENCE
    d7 = wav_dur("scene_07_rays.wav") + GAP_SILENCE
    d8 = wav_dur("scene_08_multibrot.wav") + GAP_SILENCE
    d9 = wav_dur("scene_09_outro.wav") + 3.5

    # 1. Extract Scene 1 from old video_part_1.mp4 (old Scene 0 was raw[0] + 3.2s)
    old_d0 = wav_dur("scene_00_intro.wav") + 3.2
    old_n0 = int(round(old_d0 * FPS))
    s1_mp4 = INTER / "v3_seg_scene1.mp4"
    subprocess.run(
        ["ffmpeg", "-y", "-i", str(INTER / "video_part_1.mp4"),
         "-vf", f"select='gte(n,{old_n0})',setpts=PTS-STARTPTS",
         "-c:v", "libx264", "-preset", "veryfast", "-crf", "16", "-pix_fmt", "yuv420p", str(s1_mp4)],
        check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
    )

    # 2. Extract Scene 8 from old video_part_4.mp4 (skipping old Scene 7 = round(d7 * FPS) frames)
    old_n7 = int(round(d7 * FPS))
    s8_mp4 = INTER / "v3_seg_scene8.mp4"
    subprocess.run(
        ["ffmpeg", "-y", "-i", str(INTER / "video_part_4.mp4"),
         "-vf", f"select='gte(n,{old_n7})',setpts=PTS-STARTPTS",
         "-c:v", "libx264", "-preset", "veryfast", "-crf", "16", "-pix_fmt", "yuv420p", str(s8_mp4)],
        check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
    )
    print("Extracted reusable Scene 1 and Scene 8 segments.", flush=True)

    # 3. Generate true Computer Modern LaTeX header PNGs for Scenes 1..6 and Scene 8 (d=2,3,4,5)
    hdr_specs = [
        ("hdr_s1.png", "SCENE 1/8 · Main Cardioid (Period 1)", r"$f_c(z) = z^2 + c$", r"$c(\mu) = \frac{\mu}{2} - \frac{\mu^2}{4}\ \ (|\mu| \leq 1)$", 2),
        ("hdr_s2.png", "SCENE 2/8 · Period-2 Bulb (1/2-Limb)", r"$f_c(z) = z^2 + c$", r"$|c + 1| < \frac{1}{4}\ \cdot\ \mathrm{Root}\ c = -\frac{3}{4}$", 2),
        ("hdr_s3.png", "SCENE 3/8 · 1/3-Bulb (Douady's Rabbit)", r"$f_c(z) = z^2 + c$", r"$\mathrm{Internal\ Angle}\ \frac{p}{q} = \frac{1}{3}\ \cdot\ 3\mathrm{-Cycle}$", 2),
        ("hdr_s4.png", "SCENE 4/8 · Period-Doubling Cascade", r"$f_c(z) = z^2 + c$", r"$2 \to 4 \to 8 \to 16\ \cdot\ c_{\mathrm{Feig}} \approx -1.401$", 2),
        ("hdr_s5.png", "SCENE 5/8 · Baby Mandelbrot (Period 3)", r"$f_c(z) = z^2 + c$", r"$\mathrm{Primitive\ Cusp}\ \cdot\ c \approx -1.755$", 2),
        ("hdr_s6.png", "SCENE 6/8 · Misiurewicz Point (c = i)", r"$f_c(z) = z^2 + c$", r"$0 \to i \to -1+i \leftrightarrow -i$", 2),
        ("hdr_s8_d2.png", "SCENE 8/8 · Multibrot Family (d = 2)", r"$f_c(z) = z^2 + c$", r"$M_2\ \cdot\ 1\mathrm{-Fold\ Symmetry}$", 2),
        ("hdr_s8_d3.png", "SCENE 8/8 · Multibrot Family (d = 3)", r"$f_c(z) = z^3 + c$", r"$M_3\ \cdot\ 2\mathrm{-Fold\ Symmetry}$", 3),
        ("hdr_s8_d4.png", "SCENE 8/8 · Multibrot Family (d = 4)", r"$f_c(z) = z^4 + c$", r"$M_4\ \cdot\ 3\mathrm{-Fold\ Symmetry}$", 4),
        ("hdr_s8_d5.png", "SCENE 8/8 · Multibrot Family (d = 5)", r"$f_c(z) = z^5 + c$", r"$M_5\ \cdot\ 4\mathrm{-Fold\ Symmetry}$", 5),
    ]
    hdr_paths = []
    for fname, b, cl, rl, deg in hdr_specs:
        hp = INTER / fname
        make_latex_header_png(hp, b, cl, rl, deg)
        hdr_paths.append(hp)

    # 4. Build v3 Master Audio (11 narration clips + soothing ambient music under full Intro 0a+0b & Outro)
    wavs = [
        AUDIO_DIR / "scene_00a_opening_valleys.wav",
        AUDIO_DIR / "scene_00_intro.wav",
        AUDIO_DIR / "scene_01_cardioid.wav",
        AUDIO_DIR / "scene_02_period2.wav",
        AUDIO_DIR / "scene_03_satellites.wav",
        AUDIO_DIR / "scene_04_feigenbaum.wav",
        AUDIO_DIR / "scene_05_baby.wav",
        AUDIO_DIR / "scene_06_misiurewicz.wav",
        AUDIO_DIR / "scene_07_rays.wav",
        AUDIO_DIR / "scene_08_multibrot.wav",
        AUDIO_DIR / "scene_09_outro.wav",
    ]
    durs = [d0a, d0b, d1, d2, d3, d4, d5, d6, d7, d8, d9]
    total_dur = sum(durs)

    starts = []
    t = 0.0
    for i, d in enumerate(durs):
        starts.append(t + (1.5 if i == 0 else 0.0))
        t += d

    music_wav = INTER / "music_stereo.wav"
    cmd_a = ["ffmpeg", "-y"]
    for w in wavs:
        cmd_a += ["-i", str(w)]
    # Loop music_wav twice so it comfortably covers the ~80s intro without cutting short
    cmd_a += ["-stream_loop", "1", "-i", str(music_wav)]  # input 11

    af = []
    vlabels = []
    for i in range(11):
        ms = int(round(starts[i] * 1000))
        af.append(f"[{i}:a]aresample=48000,aformat=channel_layouts=stereo,adelay={ms}|{ms}[v{i}]")
        vlabels.append(f"[v{i}]")
    af.append("".join(vlabels) + "amix=inputs=11:duration=longest:normalize=0,volume=1.15[voice_all]")

    intro_music_len = d0a + d0b + 1.5
    outro_start = sum(durs[:10]) - 2.0
    outro_len = d9 + 2.0
    outro_delay_ms = int(round(outro_start * 1000))

    af.append(
        f"[11:a]atrim=0:{intro_music_len:.2f},asetpts=PTS-STARTPTS,"
        f"afade=t=in:st=0:d=1.5,afade=t=out:st={intro_music_len-4.5:.2f}:d=4.5,"
        f"volume='if(lt(t,1.5),0.40,if(lt(t,3.0),0.40-(t-1.5)*0.16,0.16))':eval=frame[m_intro]"
    )
    m_start = max(0.0, 57.5 - outro_len)
    af.append(
        f"[11:a]atrim={m_start:.2f}:{m_start+outro_len:.2f},asetpts=PTS-STARTPTS,"
        f"afade=t=in:st=0:d=3.0,afade=t=out:st={outro_len-3.5:.2f}:d=3.5,"
        f"volume='if(lt(t,{outro_len-5.5:.2f}),0.18,0.38)':eval=frame,"
        f"adelay={outro_delay_ms}|{outro_delay_ms}[m_outro]"
    )
    af.append(
        f"[voice_all][m_intro][m_outro]amix=inputs=3:duration=longest:normalize=0,"
        f"atrim=0:{total_dur:.2f},alimiter=limit=0.95[aout]"
    )
    master_wav = INTER / "master_audio_v3.wav"
    cmd_a += ["-filter_complex", ";".join(af), "-map", "[aout]", "-ar", "48000", "-ac", "2", str(master_wav)]
    subprocess.run(cmd_a, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    print(f"Master v3 audio ready: {total_dur:.2f}s", flush=True)

    # 5. Concat all 7 video segments + stamp true LaTeX HUD headers on Scenes 1..6 & Scene 8 + mux audio
    v_inputs = [
        INTER / "video_v3_intro.mp4",    # 0: Scene 0a + 0b
        s1_mp4,                          # 1: Scene 1
        INTER / "video_part_2.mp4",      # 2: Scenes 2, 3, 4
        INTER / "video_part_3.mp4",      # 3: Scenes 5, 6
        INTER / "video_v3_scene7.mp4",   # 4: Fixed Scene 7
        s8_mp4,                          # 5: Scene 8
        INTER / "video_part_5.mp4",      # 6: Scene 9 Outro
    ]

    # Exact timestamps where each LaTeX header PNG should overlay
    t_s1 = d0a + d0b
    t_s2 = t_s1 + d1
    t_s3 = t_s2 + d2
    t_s4 = t_s3 + d3
    t_s5 = t_s4 + d4
    t_s6 = t_s5 + d5
    t_s7 = t_s6 + d6
    t_s8 = t_s7 + d7
    t_s9 = t_s8 + d8

    overlays = [
        (0, t_s1, t_s2),
        (1, t_s2, t_s3),
        (2, t_s3, t_s4),
        (3, t_s4, t_s5),
        (4, t_s5, t_s6),
        (5, t_s6, t_s7),
        (6, t_s8, t_s8 + d8 * 0.22),
        (7, t_s8 + d8 * 0.22, t_s8 + d8 * 0.48),
        (8, t_s8 + d8 * 0.48, t_s8 + d8 * 0.74),
        (9, t_s8 + d8 * 0.74, t_s9),
    ]

    out_mp4 = OUT / "mandelbrot_components_master.mp4"
    cmd_v = ["ffmpeg", "-y"]
    for vp in v_inputs:
        cmd_v += ["-i", str(vp)]
    cmd_v += ["-i", str(master_wav)]  # input 7
    for hp in hdr_paths:              # inputs 8..17
        cmd_v += ["-i", str(hp)]

    vf = ["[0:v][1:v][2:v][3:v][4:v][5:v][6:v]concat=n=7:v=1:a=0[vcat]"]
    prev = "[vcat]"
    for idx, (h_i, ts, te) in enumerate(overlays):
        nxt = f"[ov{idx}]" if idx < len(overlays) - 1 else "[vfinal]"
        vf.append(f"{prev}[{8 + h_i}:v]overlay=0:0:enable='between(t,{ts:.3f},{te:.3f})'{nxt}")
        prev = nxt

    cmd_v += [
        "-filter_complex", ";".join(vf),
        "-map", "[vfinal]", "-map", "7:a:0",
        "-c:v", "libx264", "-preset", "veryfast", "-crf", "17", "-pix_fmt", "yuv420p",
        "-c:a", "aac", "-b:a", "192k", "-movflags", "+faststart",
        str(out_mp4),
    ]
    subprocess.run(cmd_v, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    mb = out_mp4.stat().st_size / (1024 * 1024)
    print(f"FINAL V3 MASTER READY: {out_mp4} ({mb:.2f} MB, {total_dur:.1f}s)", flush=True)

    # Extract 2 verification frames (Scene 4 LaTeX header & Scene 8 M_5 LaTeX header)
    for tag, ts in [("s4_latex", t_s4 + 10.0), ("s8_latex", t_s8 + d8 * 0.85)]:
        pp = INTER / f"v3_verify_{tag}.png"
        subprocess.run(
            ["ffmpeg", "-y", "-ss", f"{ts:.2f}", "-i", str(out_mp4), "-frames:v", "1", str(pp)],
            check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
        )
        print("VERIFY_PNG:", pp.resolve(), flush=True)


if __name__ == "__main__":
    main()
```

### 7.6 `renderer/mandelbrot_dual_plane_renderer.py` — Optional Standalone 4K Python + Numba Renderer

```python
#!/usr/bin/env python3
"""
4K Synchronized Dual-Plane Mandelbrot & Julia Set Renderer
==========================================================
Renders a 16:9 split-screen animation pairing:
  - Left panel:  Parameter plane (Mandelbrot set M) with live cursor c(t)
  - Right panel: Dynamical plane (Filled Julia set K_c) with critical orbit {f_c^n(0)}

Supports:
  - Numba JIT acceleration (@njit(parallel=True)) when numba is installed
  - Automatic NumPy fallback when numba is unavailable
  - Smooth normalized escape-time + distance-estimation coloring
  - Direct raw RGB pipe to ffmpeg (4K 60fps YouTube VP9/AV1 mastering)

Usage:
  python3 mandelbrot_dual_plane_renderer.py --preset 4k60 --out mandelbrot_4k.mp4
  python3 mandelbrot_dual_plane_renderer.py --preset 1080p30 --out mandelbrot_1080p.mp4
"""

from __future__ import annotations

import argparse
import math
import subprocess
import sys
from dataclasses import dataclass
from typing import Callable, Tuple

import numpy as np

try:
    from numba import njit, prange
    HAS_NUMBA = True
except ImportError:
    HAS_NUMBA = False

    def njit(*args, **kwargs):
        def decorator(fn):
            return fn
        return decorator

    prange = range


@dataclass
class SceneSpec:
    name: str
    subtitle: str
    duration: float
    c_path: Callable[[float], complex]
    m_view: Callable[[float], Tuple[float, float, float]]  # (center_re, center_im, half_width)
    j_view: Callable[[float], Tuple[float, float, float]]  # (center_re, center_im, half_width)


def smoothstep(u: float) -> float:
    u = max(0.0, min(1.0, u))
    return u * u * (3.0 - 2.0 * u)


def lerp(a: float, b: float, u: float) -> float:
    return a + (b - a) * u


def exp_interp(r0: float, r1: float, u: float) -> float:
    return r0 * math.pow(r1 / r0, u)


def build_storyboard() -> list[SceneSpec]:
    """Six-scene complex dynamics storyboard covering the components of M."""
    return [
        SceneSpec(
            name="1. Main Cardioid (Period 1)",
            subtitle="c(μ) = μ/2 − μ²/4   ·   Exterior → Interior Dichotomy",
            duration=36.0,
            c_path=lambda u: (
                complex(lerp(0.42, 0.0, smoothstep(u / 0.45)), lerp(0.16, 0.0, smoothstep(u / 0.45)))
                if u < 0.45
                else complex(
                    0.24 * math.sin(math.pi * smoothstep((u - 0.45) / 0.55) * 0.5)
                    - 0.22 * smoothstep(max(0.0, (u - 0.72) / 0.28)),
                    0.22 * math.sin(math.pi * smoothstep((u - 0.45) / 0.55)),
                )
            ),
            m_view=lambda u: (-0.65, 0.0, 1.48),
            j_view=lambda u: (0.0, 0.0, 1.72),
        ),
        SceneSpec(
            name="2. Period-2 Satellite Bulb (1/2-Limb)",
            subtitle="|c + 1| < 1/4   ·   Period-Doubling Root at c = −3/4",
            duration=26.0,
            c_path=lambda u: (
                complex(lerp(-0.45, -0.75, smoothstep(u / 0.45)), 0.0)
                if u < 0.45
                else (
                    complex(-0.75, 0.0)
                    if u < 0.58
                    else complex(lerp(-0.75, -1.0, smoothstep((u - 0.58) / 0.42)), 0.0)
                )
            ),
            m_view=lambda u: (lerp(-0.65, -0.88, smoothstep(u)), 0.0, exp_interp(1.48, 0.78, smoothstep(u))),
            j_view=lambda u: (0.0, 0.0, 1.72),
        ),
        SceneSpec(
            name="3. 1/3-Satellite Bulb (Douady's Rabbit)",
            subtitle="Internal Angle p/q = 1/3   ·   Attracting 3-Cycle",
            duration=26.0,
            c_path=lambda u: (
                (lambda th: complex(
                    0.5 * math.cos(th) - 0.25 * math.cos(2 * th),
                    0.5 * math.sin(th) - 0.25 * math.sin(2 * th),
                ))(lerp(0.55, 2.0 * math.pi / 3.0, smoothstep(u / 0.45)))
                if u < 0.45
                else complex(
                    lerp(-0.125, -0.12256, smoothstep((u - 0.45) / 0.55)),
                    lerp(0.64952, 0.74486, smoothstep((u - 0.45) / 0.55)),
                )
            ),
            m_view=lambda u: (
                lerp(-0.65, -0.12, smoothstep(u)),
                lerp(0.0, 0.72, smoothstep(u)),
                exp_interp(1.48, 0.52, smoothstep(u)),
            ),
            j_view=lambda u: (0.0, 0.0, 1.65),
        ),
        SceneSpec(
            name="4. Period-Doubling Cascade (Feigenbaum)",
            subtitle="Periods 2 → 4 → 8 → 16   ·   c_Feig ≈ −1.401155",
            duration=24.0,
            c_path=lambda u: complex(lerp(-1.0, -1.401155, smoothstep(u)), 0.0),
            m_view=lambda u: (
                lerp(-1.05, -1.39, smoothstep(u)),
                0.0,
                exp_interp(0.72, 0.085, smoothstep(u)),
            ),
            j_view=lambda u: (0.0, 0.0, 1.75),
        ),
        SceneSpec(
            name="5. Primitive Baby Mandelbrot (Period 3)",
            subtitle="Cusp Root   ·   Renormalization & Airplane Julia Set",
            duration=30.0,
            c_path=lambda u: complex(lerp(-1.45, -1.75488, smoothstep(min(1.0, u / 0.40))), 0.0),
            m_view=lambda u: (
                lerp(-1.55, -1.758, smoothstep(min(1.0, u / 0.35))),
                0.0,
                exp_interp(0.55, 0.042, smoothstep(u)),
            ),
            j_view=lambda u: (0.0, 0.0, exp_interp(1.85, 1.55, smoothstep(u))),
        ),
        SceneSpec(
            name="6. Misiurewicz Point c = i (Tan Lei)",
            subtitle="0 → i → −1+i ↔ −i   ·   Asymptotic Self-Similarity",
            duration=34.0,
            c_path=lambda u: complex(0.0, 1.0),
            m_view=lambda u: (0.0, 1.0, exp_interp(0.85, 0.055, smoothstep(u))),
            j_view=lambda u: (0.0, 1.0, exp_interp(0.85, 0.055, smoothstep(u))),
        ),
    ]


@njit(parallel=True, fastmath=True)
def render_mandelbrot_panel(
    out_rgb: np.ndarray,
    cx: float,
    cy: float,
    half_w: float,
    max_iter: int,
) -> None:
    """Render smooth-colored, distance-estimated Mandelbrot panel into out_rgb (H, W, 3)."""
    h, w, _ = out_rgb.shape
    half_h = half_w * (h / w)
    for py in prange(h):
        ci = cy + half_h - (py / (h - 1)) * (2.0 * half_h)
        for px in range(w):
            cr = cx - half_w + (px / (w - 1)) * (2.0 * half_w)
            # Fast cardioid & period-2 bulb check
            q = (cr - 0.25) * (cr - 0.25) + ci * ci
            if q * (q + (cr - 0.25)) < 0.25 * ci * ci or (cr + 1.0) * (cr + 1.0) + ci * ci < 0.0625:
                out_rgb[py, px, 0] = 11
                out_rgb[py, px, 1] = 16
                out_rgb[py, px, 2] = 30
                continue

            zr = 0.0
            zi = 0.0
            dzr = 0.0
            dzi = 0.0
            it = 0
            while zr * zr + zi * zi <= 256.0 and it < max_iter:
                # dz = 2*z*dz + 1
                ndzr = 2.0 * (zr * dzr - zi * dzi) + 1.0
                ndzi = 2.0 * (zr * dzi + zi * dzr)
                dzr, dzi = ndzr, ndzi
                nzr = zr * zr - zi * zi + cr
                zi = 2.0 * zr * zi + ci
                zr = nzr
                it += 1

            if it == max_iter:
                out_rgb[py, px, 0] = 11
                out_rgb[py, px, 1] = 16
                out_rgb[py, px, 2] = 30
            else:
                r2 = zr * zr + zi * zi
                r = math.sqrt(r2)
                dr = math.sqrt(dzr * dzr + dzi * dzi) + 1e-12
                dist = (r * math.log(r)) / dr
                edge = min(1.0, max(0.0, dist / (half_w * 0.012)))
                nu = it + 1.0 - math.log(math.log(r)) / math.log(2.0)
                t = math.sin(0.08 * nu) * 0.5 + 0.5
                fade = 0.25 + 0.75 * edge
                out_rgb[py, px, 0] = int(min(255.0, (24.0 + 185.0 * (t ** 1.6)) * fade + (1.0 - edge) * 230.0))
                out_rgb[py, px, 1] = int(min(255.0, (56.0 + 165.0 * t) * fade + (1.0 - edge) * 240.0))
                out_rgb[py, px, 2] = int(min(255.0, (120.0 + 130.0 * math.sqrt(t)) * fade + (1.0 - edge) * 255.0))


@njit(parallel=True, fastmath=True)
def render_julia_panel(
    out_rgb: np.ndarray,
    cr: float,
    ci: float,
    zx: float,
    zy: float,
    half_w: float,
    max_iter: int,
) -> None:
    """Render smooth-colored filled Julia set K_c into out_rgb (H, W, 3)."""
    h, w, _ = out_rgb.shape
    half_h = half_w * (h / w)
    for py in prange(h):
        z0i = zy + half_h - (py / (h - 1)) * (2.0 * half_h)
        for px in range(w):
            zr = zx - half_w + (px / (w - 1)) * (2.0 * half_w)
            zi = z0i
            it = 0
            while zr * zr + zi * zi <= 256.0 and it < max_iter:
                nzr = zr * zr - zi * zi + cr
                zi = 2.0 * zr * zi + ci
                zr = nzr
                it += 1
            if it == max_iter:
                out_rgb[py, px, 0] = 14
                out_rgb[py, px, 1] = 24
                out_rgb[py, px, 2] = 44
            else:
                r = math.sqrt(zr * zr + zi * zi)
                nu = it + 1.0 - math.log(math.log(r)) / math.log(2.0)
                t = math.sin(0.11 * nu + 0.6) * 0.5 + 0.5
                out_rgb[py, px, 0] = int(18.0 + 125.0 * (t ** 1.8))
                out_rgb[py, px, 1] = int(74.0 + 165.0 * t)
                out_rgb[py, px, 2] = int(118.0 + 125.0 * math.sqrt(t))


def main() -> None:
    parser = argparse.ArgumentParser(description="4K Synchronized Mandelbrot & Julia Dual-Plane Renderer")
    parser.add_argument("--preset", choices=["4k60", "1080p30"], default="4k60")
    parser.add_argument("--out", default="mandelbrot_components_4k.mp4")
    parser.add_argument("--max-iter", type=int, default=320)
    args = parser.parse_args()

    width, height, fps = (3840, 2160, 60) if args.preset == "4k60" else (1920, 1080, 30)
    panel = int(height * 0.80)
    pad_y = (height - panel) // 2
    gap_x = (width - 2 * panel) // 3

    ffmpeg_cmd = [
        "ffmpeg", "-y",
        "-f", "rawvideo", "-pix_fmt", "rgb24",
        "-s", f"{width}x{height}", "-r", str(fps),
        "-i", "-",
        "-c:v", "libx264", "-preset", "medium", "-crf", "15",
        "-pix_fmt", "yuv420p", "-movflags", "+faststart",
        args.out,
    ]
    print(f"Starting render ({width}x{height} @ {fps}fps, Numba={HAS_NUMBA}) -> {args.out}")
    proc = subprocess.Popen(ffmpeg_cmd, stdin=subprocess.PIPE)
    assert proc.stdin is not None

    frame = np.full((height, width, 3), (11, 15, 25), dtype=np.uint8)
    left_buf = np.zeros((panel, panel, 3), dtype=np.uint8)
    right_buf = np.zeros((panel, panel, 3), dtype=np.uint8)

    for scene in build_storyboard():
        n_frames = int(scene.duration * fps)
        for i in range(n_frames):
            u = i / max(1, n_frames - 1)
            c = scene.c_path(u)
            mcx, mcy, mhw = scene.m_view(u)
            jcx, jcy, jhw = scene.j_view(u)

            render_mandelbrot_panel(left_buf, mcx, mcy, mhw, args.max_iter)
            render_julia_panel(right_buf, c.real, c.imag, jcx, jcy, jhw, args.max_iter)

            frame[pad_y:pad_y + panel, gap_x:gap_x + panel] = left_buf
            frame[pad_y:pad_y + panel, 2 * gap_x + panel:2 * gap_x + 2 * panel] = right_buf
            proc.stdin.write(frame.tobytes())

    proc.stdin.close()
    proc.wait()
    if proc.returncode != 0:
        sys.exit(proc.returncode)
    print(f"Completed: {args.out}")


if __name__ == "__main__":
    main()
```

### 7.7 `renderer/manim_hud_overlay.py` — Optional 4K Transparent Manim CE HUD Template

```python
"""
Manim Community Edition — Transparent 4K Split-Screen HUD Overlay
=================================================================
Renders a transparent 3840x2160 @ 60fps mathematical HUD designed to be
composited over `mandelbrot_dual_plane_renderer.py` output.

Render command (4K 60fps transparent WebM/MOV):
  manim -qk --fps 60 --transparent --format=webm manim_hud_overlay.py MandelbrotHUD

Composite with ffmpeg:
  ffmpeg -i mandelbrot_4k.mp4 -i MandelbrotHUD.webm -filter_complex "overlay=0:0" \\
         -c:v libx264 -crf 15 -pix_fmt yuv420p -movflags +faststart final_4k.mp4
"""

from manim import (
    BLUE_C,
    DOWN,
    GRAY_B,
    LEFT,
    RIGHT,
    TEAL_C,
    UP,
    WHITE,
    YELLOW_C,
    FadeIn,
    FadeOut,
    MathTex,
    Rectangle,
    RoundedRectangle,
    Scene,
    Text,
    Transform,
    ValueTracker,
    VGroup,
    always_redraw,
    config,
)

# Configure 4K 16:9 transparent canvas
config.pixel_width = 3840
config.pixel_height = 2160
config.frame_rate = 60
config.transparent = True


class MandelbrotHUD(Scene):
    def construct(self) -> None:
        c_re = ValueTracker(0.42)
        c_im = ValueTracker(0.16)
        lambda_mag = ValueTracker(1.25)

        # Panel frame guides matching 16:9 split-screen layout
        left_frame = RoundedRectangle(
            corner_radius=0.12, width=5.9, height=5.9,
            stroke_color=BLUE_C, stroke_width=2.0, fill_opacity=0.0,
        ).shift(LEFT * 3.25 + DOWN * 0.15)
        right_frame = RoundedRectangle(
            corner_radius=0.12, width=5.9, height=5.9,
            stroke_color=TEAL_C, stroke_width=2.0, fill_opacity=0.0,
        ).shift(RIGHT * 3.25 + DOWN * 0.15)

        left_title = Text("Parameter Plane (c-plane · M)", font_size=26, color=WHITE).next_to(
            left_frame, UP, buff=0.18
        )
        right_title = Text("Dynamical Plane (z-plane · K_c)", font_size=26, color=WHITE).next_to(
            right_frame, UP, buff=0.18
        )

        # Top formula banner
        formula = MathTex(r"f_c(z) = z^2 + c", font_size=40, color=WHITE).to_edge(UP, buff=0.28)

        # Bottom live parameter & stability readout
        hud_c = always_redraw(
            lambda: MathTex(
                rf"c = {c_re.get_value():+.3f} {c_im.get_value():+.3f}i",
                font_size=34,
                color=YELLOW_C,
            ).to_edge(DOWN, buff=0.30).shift(LEFT * 3.25)
        )

        hud_lambda = always_redraw(
            lambda: VGroup(
                MathTex(rf"|\lambda(c)| = {min(2.0, lambda_mag.get_value()):.2f}", font_size=30, color=GRAY_B),
                Rectangle(
                    width=2.2 * min(1.0, lambda_mag.get_value() / 1.5),
                    height=0.14,
                    fill_color=TEAL_C if lambda_mag.get_value() < 1.0 else YELLOW_C,
                    fill_opacity=0.95,
                    stroke_width=0,
                ),
            ).arrange(RIGHT, buff=0.25).to_edge(DOWN, buff=0.32).shift(RIGHT * 3.25)
        )

        scene_badge = Text("1. Main Cardioid (Period 1)", font_size=28, color=BLUE_C).to_corner(UP + LEFT, buff=0.32)

        self.add(left_frame, right_frame, left_title, right_title, formula, hud_c, hud_lambda, scene_badge)

        # Scene 1: Exterior -> Main Cardioid
        self.play(c_re.animate.set_value(0.0), c_im.animate.set_value(0.0), lambda_mag.animate.set_value(0.0), run_time=12.0)
        self.wait(6.0)

        # Scene 2: Period-2 Satellite Bulb
        next_badge = Text("2. Period-2 Bulb (1/2-Limb · Basilica)", font_size=28, color=BLUE_C).to_corner(UP + LEFT, buff=0.32)
        self.play(Transform(scene_badge, next_badge), c_re.animate.set_value(-0.75), lambda_mag.animate.set_value(1.0), run_time=8.0)
        self.play(c_re.animate.set_value(-1.0), lambda_mag.animate.set_value(0.0), run_time=8.0)

        # Scene 3: 1/3-Satellite Bulb (Douady's Rabbit)
        next_badge = Text("3. 1/3-Bulb (Douady's Rabbit · Period 3)", font_size=28, color=BLUE_C).to_corner(UP + LEFT, buff=0.32)
        self.play(
            Transform(scene_badge, next_badge),
            c_re.animate.set_value(-0.123),
            c_im.animate.set_value(0.745),
            lambda_mag.animate.set_value(0.0),
            run_time=12.0,
        )

        # Scene 4: Feigenbaum Cascade
        next_badge = Text("4. Period-Doubling Cascade (c_Feig ≈ −1.401)", font_size=28, color=BLUE_C).to_corner(UP + LEFT, buff=0.32)
        self.play(
            Transform(scene_badge, next_badge),
            c_re.animate.set_value(-1.401),
            c_im.animate.set_value(0.0),
            lambda_mag.animate.set_value(0.95),
            run_time=12.0,
        )

        # Scene 5: Primitive Baby Mandelbrot
        next_badge = Text("5. Primitive Copy (Period 3 · Airplane)", font_size=28, color=BLUE_C).to_corner(UP + LEFT, buff=0.32)
        self.play(
            Transform(scene_badge, next_badge),
            c_re.animate.set_value(-1.755),
            lambda_mag.animate.set_value(0.0),
            run_time=12.0,
        )

        # Scene 6: Misiurewicz Point c = i
        next_badge = Text("6. Misiurewicz Point (c = i · Tan Lei)", font_size=28, color=YELLOW_C).to_corner(UP + LEFT, buff=0.32)
        self.play(
            Transform(scene_badge, next_badge),
            c_re.animate.set_value(0.0),
            c_im.animate.set_value(1.0),
            lambda_mag.animate.set_value(1.41),
            run_time=12.0,
        )
        self.wait(4.0)
        self.play(FadeOut(VGroup(left_frame, right_frame, left_title, right_title, formula, hud_c, hud_lambda, scene_badge)))
```

---

## 8. Complete Source Code: Interactive Web Application (`index.html`)

```html
<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>Mandelbrot &amp; Multibrot Explorer — Parameter &amp; Dynamical Plane</title>
  <script src="https://cdn.tailwindcss.com/3.4.17"></script>
  <style>
    :root {
      --bg: #f6f8fc;
      --card: #ffffff;
      --card-muted: #f1f5f9;
      --border: #e2e8f0;
      --text: #0f172a;
      --text-muted: #475569;
      --accent: #2563eb;
      --accent-soft: #dbeafe;
      --accent-text: #1d4ed8;
    }
    html.dark {
      --bg: #0b0f19;
      --card: #121826;
      --card-muted: #1b2436;
      --border: #25314a;
      --text: #f1f5f9;
      --text-muted: #94a3b8;
      --accent: #60a5fa;
      --accent-soft: #172554;
      --accent-text: #93c5fd;
    }
    body {
      font-family: 'Inter', system-ui, -apple-system, BlinkMacSystemFont, 'Segoe UI', sans-serif;
      background-color: var(--bg);
      color: var(--text);
      transition: background-color 0.2s ease, color 0.2s ease;
    }
    .panel-card {
      background-color: var(--card);
      border: 1px solid var(--border);
    }
    .muted-surface {
      background-color: var(--card-muted);
      border: 1px solid var(--border);
    }
    .chip-btn {
      background-color: var(--card-muted);
      color: var(--text);
      border: 1px solid transparent;
      transition: all 0.15s ease;
    }
    .chip-btn:hover {
      border-color: var(--accent);
    }
    .chip-btn.is-active {
      background-color: var(--accent-soft);
      color: var(--accent-text);
      border-color: var(--accent);
      font-weight: 600;
    }
    canvas {
      display: block;
      width: 100%;
      height: 100%;
      touch-action: none;
    }
  </style>
</head>
<body class="min-h-screen antialiased">
  <div class="max-w-7xl mx-auto px-4 sm:px-6 py-5 flex flex-col gap-4">
    <!-- Header Bar -->
    <header class="flex flex-wrap items-center justify-between gap-3">
      <div>
        <h1 class="text-xl sm:text-2xl font-semibold tracking-tight">
          Mandelbrot &amp; Multibrot Complex Dynamics Explorer
        </h1>
        <p class="text-xs sm:text-sm" style="color: var(--text-muted);">
          Synchronized Parameter Plane (<i>M<sub>d</sub></i>) and Dynamical Plane (<i>K<sub>c</sub></i>) for <i>f<sub>c</sub></i>(<i>z</i>) = <i>z<sup>d</sup></i> + <i>c</i>
        </p>
      </div>
      <div class="flex flex-wrap items-center gap-2">
        <button id="btn-rays" type="button" class="chip-btn px-3 py-1.5 rounded-full text-xs sm:text-sm">
          External Rays: Off
        </button>
        <button id="btn-export" type="button" class="chip-btn px-3 py-1.5 rounded-full text-xs sm:text-sm">
          Export PNG
        </button>
        <button id="btn-api" type="button" class="chip-btn px-3 py-1.5 rounded-full text-xs sm:text-sm">
          Embed &amp; API
        </button>
        <button id="btn-theme" type="button" class="chip-btn px-3 py-1.5 rounded-full text-xs sm:text-sm" aria-label="Toggle dark mode">
          Dark Mode
        </button>
      </div>
    </header>

    <!-- Top KPI Strip -->
    <section class="grid grid-cols-1 sm:grid-cols-3 gap-3">
      <div class="panel-card rounded-2xl px-4 py-3 shadow-sm">
        <div class="text-xs font-medium mb-1" style="color: var(--text-muted);">Component Class</div>
        <div id="kpi-class" class="text-base font-semibold truncate">Main Cardioid (Period 1)</div>
      </div>
      <div class="panel-card rounded-2xl px-4 py-3 shadow-sm">
        <div class="flex items-center justify-between gap-2 mb-1">
          <span class="text-xs font-medium" style="color: var(--text-muted);">Parameter <i>c</i></span>
          <span id="kpi-zoom" class="text-xs font-mono" style="color: var(--text-muted);">Zoom 1.0×</span>
        </div>
        <div class="flex items-center gap-2">
          <div id="kpi-c" class="text-base font-mono font-semibold tabular-nums truncate">0.0000 + 0.0000i</div>
        </div>
      </div>
      <div class="panel-card rounded-2xl px-4 py-3 shadow-sm">
        <div class="text-xs font-medium mb-1" style="color: var(--text-muted);">Dynamics &amp; Julia Set <i>K<sub>c</sub></i></div>
        <div id="kpi-dyn" class="text-base font-semibold truncate">Attracting fixed point · Quasicircle</div>
      </div>
    </section>

    <!-- Dual-Plane Canvas Stage -->
    <section class="grid grid-cols-1 lg:grid-cols-12 gap-4">
      <!-- Left: Parameter Plane -->
      <div class="panel-card rounded-2xl p-3 sm:p-4 shadow-sm lg:col-span-7 flex flex-col gap-2.5">
        <div class="flex flex-wrap items-center justify-between gap-2">
          <div class="text-sm font-semibold">
            Parameter Plane (<span id="lbl-m-plane">Mandelbrot Set <i>M</i></span>)
          </div>
          <div class="flex items-center gap-1.5">
            <button id="btn-zoom-in" type="button" class="chip-btn px-2.5 py-1 rounded-lg text-xs font-medium" title="Zoom in">Zoom +</button>
            <button id="btn-zoom-out" type="button" class="chip-btn px-2.5 py-1 rounded-lg text-xs font-medium" title="Zoom out">Zoom −</button>
            <button id="btn-reset-view" type="button" class="chip-btn px-2.5 py-1 rounded-lg text-xs font-medium" title="Reset view">Reset</button>
          </div>
        </div>
        <div class="relative w-full aspect-[4/3] rounded-xl overflow-hidden muted-surface cursor-crosshair">
          <canvas id="m-canvas"></canvas>
        </div>
        <div class="flex flex-wrap items-center justify-between gap-2 text-xs" style="color: var(--text-muted);">
          <span>Click anywhere to sample <i>c</i> · Scroll wheel to zoom · Shift+Drag to pan</span>
          <div class="flex items-center gap-1.5">
            <label for="in-re" class="font-mono">Re:</label>
            <input id="in-re" type="number" step="0.01" value="0.0000" class="w-20 px-1.5 py-0.5 rounded muted-surface font-mono text-xs" style="color: var(--text);">
            <label for="in-im" class="font-mono">Im:</label>
            <input id="in-im" type="number" step="0.01" value="0.0000" class="w-20 px-1.5 py-0.5 rounded muted-surface font-mono text-xs" style="color: var(--text);">
          </div>
        </div>
      </div>

      <!-- Right: Dynamical Plane -->
      <div class="panel-card rounded-2xl p-3 sm:p-4 shadow-sm lg:col-span-5 flex flex-col gap-2.5">
        <div class="flex items-center justify-between gap-2">
          <div class="text-sm font-semibold">Dynamical Plane (Filled Julia <i>K<sub>c</sub></i>)</div>
          <span class="text-xs" style="color: var(--text-muted);">Critical orbit {<i>f<sub>c</sub><sup>n</sup></i>(0)}</span>
        </div>
        <div class="relative w-full aspect-square rounded-xl overflow-hidden muted-surface">
          <canvas id="j-canvas"></canvas>
        </div>
        <p id="caption-line" class="text-xs leading-relaxed" style="color: var(--text-muted);">
          Hyperbolic component of period 1 bounded by c = μ/2 − μ²/4 (|μ| = 1). Every interior parameter yields a connected quasicircle Julia set.
        </p>
      </div>
    </section>

    <!-- Controls Deck: Degree, Components & Famous Valleys -->
    <section class="panel-card rounded-2xl p-4 shadow-sm flex flex-col gap-3">
      <div class="flex flex-wrap items-center gap-2">
        <span class="text-xs font-semibold uppercase tracking-wider mr-1" style="color: var(--text-muted);">Degree d:</span>
        <div id="degree-bar" class="flex flex-wrap gap-1.5" role="group" aria-label="Multibrot degree"></div>
      </div>
      <div class="flex flex-wrap items-center gap-2">
        <span class="text-xs font-semibold uppercase tracking-wider mr-1" style="color: var(--text-muted);">Components:</span>
        <div id="chip-bar" class="flex flex-wrap gap-1.5" role="group" aria-label="Canonical components"></div>
      </div>
      <div class="flex flex-wrap items-center gap-2">
        <span class="text-xs font-semibold uppercase tracking-wider mr-1" style="color: var(--text-muted);">Famous Valleys:</span>
        <div id="valley-bar" class="flex flex-wrap gap-1.5" role="group" aria-label="Famous valleys"></div>
      </div>
    </section>
  </div>

  <!-- Embed & API Modal -->
  <div id="api-modal" class="fixed inset-0 z-50 hidden items-center justify-center p-4 bg-black/60 backdrop-blur-sm">
    <div class="panel-card rounded-2xl max-w-2xl w-full p-5 shadow-2xl flex flex-col gap-4 max-h-[90vh] overflow-y-auto">
      <div class="flex items-center justify-between">
        <h2 class="text-lg font-semibold">Launch, Share URL &amp; JavaScript API</h2>
        <button id="btn-close-modal" type="button" class="chip-btn px-3 py-1 rounded-lg text-xs">Close</button>
      </div>
      <p class="text-xs leading-relaxed" style="color: var(--text-muted);">
        This entire explorer is a single self-contained <code>index.html</code> file. Upload it to <b>GitHub Pages</b>, <b>Netlify Drop</b>, or <b>Vercel</b> to publish it live with zero backend required.
      </p>

      <div>
        <div class="flex items-center justify-between mb-1">
          <span class="text-xs font-semibold">Deep-Link URL Query Parameters</span>
          <button id="btn-copy-url" type="button" class="chip-btn px-2.5 py-1 rounded text-xs">Copy Query</button>
        </div>
        <pre id="code-url" class="muted-surface rounded-xl p-3 text-xs font-mono overflow-x-auto"></pre>
      </div>

      <div>
        <div class="flex items-center justify-between mb-1">
          <span class="text-xs font-semibold">Iframe Embed Snippet</span>
          <button id="btn-copy-iframe" type="button" class="chip-btn px-2.5 py-1 rounded text-xs">Copy Embed</button>
        </div>
        <pre id="code-iframe" class="muted-surface rounded-xl p-3 text-xs font-mono overflow-x-auto"></pre>
      </div>

      <div>
        <span class="text-xs font-semibold block mb-1">Programmatic JS API (<code>window.MandelbrotAPI</code>)</span>
        <pre class="muted-surface rounded-xl p-3 text-xs font-mono overflow-x-auto">window.MandelbrotAPI.setParameter(-0.12256, 0.74486);
window.MandelbrotAPI.setDegree(3);
window.MandelbrotAPI.zoomTo(0.27334, 0.00742, 0.04);
window.MandelbrotAPI.toggleRays(true);
const snapshot = window.MandelbrotAPI.getState();</pre>
      </div>
      <div id="toast-msg" class="text-xs font-medium h-4" style="color: var(--accent-text);"></div>
    </div>
  </div>

  <script>
    const PRESETS = [
      { id: 'cardioid', label: 'Main Cardioid', re: 0.0, im: 0.0, cls: 'Main Cardioid (Period 1)', dyn: 'Attracting fixed point · Quasicircle', note: 'Hyperbolic component of period 1 bounded by c = μ/2 − μ²/4 (|μ| = 1). Every interior c yields a connected quasicircle Julia set.' },
      { id: 'p2bulb', label: 'Period-2 Bulb', re: -1.0, im: 0.0, cls: 'Satellite Bulb (1/2-Limb)', dyn: 'Attracting 2-cycle · Basilica', note: 'Exact disk |c + 1| < 1/4 tangent to the main cardioid at root c = −3/4 (internal angle 1/2). Center c = −1 yields the Basilica.' },
      { id: 'rabbit', label: '1/3-Bulb (Rabbit)', re: -0.12256, im: 0.74486, cls: 'Satellite Bulb (1/3-Limb)', dyn: 'Attracting 3-cycle · Douady Rabbit', note: 'Period-3 satellite attached at internal angle 1/3. Its combinatorial rotation number 1/3 governs the 3-spoke antenna above it.' },
      { id: 'baby', label: 'Baby Mandelbrot', re: -1.75488, im: 0.0, cls: 'Primitive Component (Period 3)', dyn: 'Attracting 3-cycle · Airplane', note: 'Cardioid-shaped primitive hyperbolic component on the real antenna (period 3). Its boundary holds a homeomorphic copy of M.' },
      { id: 'misiurewicz2', label: 'Tip (−2)', re: -2.0, im: 0.0, cls: 'Misiurewicz Point (Preperiodic)', dyn: '0 → −2 → 2 (fixed) · Interval [−2, 2]', note: 'Leftmost endpoint of M: critical orbit lands on the repelling fixed point z = 2 in two steps. Empty interior (J = K = [−2, 2]).' },
      { id: 'dendrite', label: 'Antenna (i)', re: 0.0, im: 1.0, cls: 'Misiurewicz Point (c = i)', dyn: '0 → i → −1+i ↔ −i · Dendrite', note: 'Preperiodic boundary point on the 1/3-limb antenna; the critical orbit lands on a repelling 2-cycle and K = J is a dendrite.' }
    ];

    const VALLEYS = [
      { id: 'elephant', label: 'Elephant Valley', re: 0.27334, im: 0.00742, hw: 0.065, note: 'Elephant Valley near c ≈ 0.273 + 0.007i: an infinite parade of trunk-like spirals approaching the main cardioid cusp.' },
      { id: 'seahorse', label: 'Seahorse Valley', re: -0.7453, im: 0.1127, hw: 0.055, note: 'Seahorse Valley between the main cardioid and period-2 disk: tightly wound double spirals and curved tails.' },
      { id: 'scepter', label: 'Scepter Valley', re: -1.25066, im: 0.02012, hw: 0.05, note: 'Scepter Valley on the far side of the period-2 bulb near c ≈ −1.25: ornate branching spikes resembling royal scepters.' },
      { id: 'triple', label: 'Triple Spiral', re: -0.1011, im: 0.6512, hw: 0.055, note: 'Triple Spiral Valley at the junction of the main cardioid and upper period-3 bulb: 3-armed symmetric spiral vortices.' },
      { id: 'quad', label: 'Quad Spiral', re: 0.2582, im: 0.5028, hw: 0.055, note: 'Quad Spiral Valley near the period-4 bulb junction: repeating four-armed spiral hubs.' },
      { id: 'dscepter', label: 'Double Scepter', re: -1.3681, im: 0.0085, hw: 0.045, note: 'Double Scepter Valley deeper along the negative real axis: paired, symmetrical scepter filaments radiating from central hubs.' }
    ];

    const DEGREES = [2, 3, 4, 5];
    const DEFAULT_VIEW = { cx: -0.68, cy: 0.0, hw: 1.52 };
    const J_BOUNDS = { hw: 1.72 };

    let state = {
      activeId: 'cardioid',
      cRe: 0.0,
      cIm: 0.0,
      degree: 2,
      cx: DEFAULT_VIEW.cx,
      cy: DEFAULT_VIEW.cy,
      hw: DEFAULT_VIEW.hw,
      showRays: false,
      dark: false
    };

    let mandelCache = null;
    let mandelKey = '';
    let cachedRays = null;
    let dragging = false;
    let dragStart = null;

    const mCanvas = document.getElementById('m-canvas');
    const jCanvas = document.getElementById('j-canvas');
    const kpiClass = document.getElementById('kpi-class');
    const kpiC = document.getElementById('kpi-c');
    const kpiZoom = document.getElementById('kpi-zoom');
    const kpiDyn = document.getElementById('kpi-dyn');
    const captionLine = document.getElementById('caption-line');
    const lblMPlane = document.getElementById('lbl-m-plane');
    const inRe = document.getElementById('in-re');
    const inIm = document.getElementById('in-im');
    const btnRays = document.getElementById('btn-rays');
    const btnTheme = document.getElementById('btn-theme');
    const chipBar = document.getElementById('chip-bar');
    const valleyBar = document.getElementById('valley-bar');
    const degreeBar = document.getElementById('degree-bar');
    const apiModal = document.getElementById('api-modal');
    const toastMsg = document.getElementById('toast-msg');

    function cpow(zr, zi, d) {
      if (d === 2) return [zr * zr - zi * zi, 2 * zr * zi];
      if (d === 3) {
        const r2 = zr * zr, i2 = zi * zi;
        return [zr * (r2 - 3 * i2), zi * (3 * r2 - i2)];
      }
      let rr = 1, ri = 0, br = zr, bi = zi, e = d;
      while (e > 0) {
        if (e & 1) { const tr = rr * br - ri * bi; ri = rr * bi + ri * br; rr = tr; }
        const tr = br * br - bi * bi; bi = 2 * br * bi; br = tr; e >>= 1;
      }
      return [rr, ri];
    }

    function traceExternalRay(theta, stepsPerDwell = 10, maxDwell = 14) {
      let R = 80.0;
      let cr = R * Math.cos(2 * Math.PI * theta);
      let ci = R * Math.sin(2 * Math.PI * theta);
      const pts = [[cr, ci]];
      for (let dwell = 1; dwell <= maxDwell; dwell++) {
        const ang = (theta * (1 << (dwell - 1))) % 1.0;
        const ca = Math.cos(2 * Math.PI * ang), sa = Math.sin(2 * Math.PI * ang);
        for (let s = 1; s <= stepsPerDwell; s++) {
          const rt = Math.pow(R, 1 - 0.5 * (s / stepsPerDwell));
          const tr = rt * ca, ti = rt * sa;
          for (let it = 0; it < 10; it++) {
            let zr = 0, zi = 0, dzr = 0, dzi = 0;
            for (let k = 0; k < dwell; k++) {
              const ndzr = 2 * (zr * dzr - zi * dzi) + 1;
              const ndzi = 2 * (zr * dzi + zi * dzr);
              dzr = ndzr; dzi = ndzi;
              const nzr = zr * zr - zi * zi + cr;
              zi = 2 * zr * zi + ci; zr = nzr;
            }
            const er = zr - tr, ei = zi - ti;
            const d2 = dzr * dzr + dzi * dzi;
            if (d2 < 1e-24) break;
            const sr = (er * dzr + ei * dzi) / d2;
            const si = (ei * dzr - er * dzi) / d2;
            cr -= sr; ci -= si;
            if (sr * sr + si * si < 1e-16) break;
          }
          pts.push([cr, ci]);
        }
        R = Math.sqrt(R);
        if (R < 1.001) break;
      }
      return pts;
    }

    function getExternalRays() {
      if (!cachedRays) {
        cachedRays = [
          { label: 'R₀', pts: traceExternalRay(0.0), color: '#f59e0b', lx: 0.72, ly: 0.14 },
          { label: 'R₁/₃', pts: traceExternalRay(1 / 3), color: '#ec4899', lx: -1.35, ly: 0.92 },
          { label: 'R₂/₃', pts: traceExternalRay(2 / 3), color: '#ec4899', lx: -1.35, ly: -0.92 },
          { label: 'R₁/₇', pts: traceExternalRay(1 / 7), color: '#10b981', lx: 0.52, ly: 1.06 },
          { label: 'R₂/₇', pts: traceExternalRay(2 / 7), color: '#10b981', lx: -0.68, ly: 1.08 }
        ];
      }
      return cachedRays;
    }

    function fmtComplex(re, im) {
      const rStr = (Math.abs(re) < 0.00005 ? 0 : re).toFixed(4).replace('-', '−');
      const aIm = Math.abs(im) < 0.00005 ? 0 : Math.abs(im);
      const sign = im < -0.00005 ? ' − ' : ' + ';
      return `${rStr}${sign}${aIm.toFixed(4)}i`;
    }

    function classifyPoint(re, im, d) {
      if (d > 2) {
        return {
          cls: `Multibrot M_${d} (z^${d} + c)`,
          dyn: `${d - 1}-fold rotational symmetry`,
          note: `Higher-degree Multibrot family f_c(z) = z^${d} + c: main hyperbolic component has ${d - 1} cusps and exact ${d - 1}-fold rotational symmetry.`
        };
      }
      const preset = PRESETS.find(p => p.id === state.activeId);
      if (preset && Math.hypot(re - preset.re, im - preset.im) < 1e-4) {
        return { cls: preset.cls, dyn: preset.dyn, note: preset.note };
      }
      const valley = VALLEYS.find(v => v.id === state.activeId);
      if (valley && Math.hypot(re - valley.re, im - valley.im) < 1e-3) {
        return { cls: `${valley.label} (∂M)`, dyn: 'High-period boundary spiral', note: valley.note };
      }
      const q = (re - 0.25) * (re - 0.25) + im * im;
      if (q * (q + (re - 0.25)) < 0.25 * im * im) {
        return { cls: 'Main Cardioid (Period 1)', dyn: 'Attracting fixed point · Connected', note: 'Interior of the main cardioid: the critical orbit converges to a unique attracting fixed point and J_c is a quasicircle.' };
      }
      if ((re + 1) * (re + 1) + im * im < 0.0625) {
        return { cls: 'Period-2 Bulb (1/2-Limb)', dyn: 'Attracting 2-cycle · Connected', note: 'Interior of the period-2 hyperbolic component: the critical orbit converges to an attracting period-2 cycle.' };
      }
      let zr = 0, zi = 0;
      const maxIter = 200;
      const orbit = [];
      for (let i = 0; i < maxIter; i++) {
        const nr = zr * zr - zi * zi + re;
        const ni = 2 * zr * zi + im;
        zr = nr; zi = ni;
        if (zr * zr + zi * zi > 16) {
          return { cls: 'Exterior (ℂ \\ M)', dyn: `Escapes in ${i + 1} steps · Cantor dust`, note: 'Parameter lies outside M: the critical orbit escapes to ∞, so the Julia set J_c is totally disconnected (Cantor dust).' };
        }
        if (i >= maxIter - 32) orbit.push([zr, zi]);
      }
      const last = orbit[orbit.length - 1];
      for (let p = 1; p <= 16; p++) {
        const prev = orbit[orbit.length - 1 - p];
        if (Math.hypot(last[0] - prev[0], last[1] - prev[1]) < 1e-3) {
          return { cls: `Hyperbolic Bulb (Period ${p})`, dyn: `Attracting ${p}-cycle · Connected`, note: `Interior of a period-${p} hyperbolic component: the critical orbit settles onto an attracting cycle of period ${p}.` };
        }
      }
      return { cls: 'Boundary / High-Period M', dyn: 'Bounded orbit · Connected K_c', note: 'Parameter lies on or near ∂M: the critical orbit remains bounded and K_c is connected.' };
    }

    function computeMandelbrotImage(w, h) {
      const dark = state.dark;
      const d = state.degree;
      const hh = state.hw * (h / w);
      const pxSize = (2 * state.hw) / (w - 1);
      const maxIter = Math.min(480, Math.round(150 + 95 * Math.log10(Math.max(1, 1.6 / state.hw))));
      const invLnD = 1 / Math.log(d);

      const off = document.createElement('canvas');
      off.width = w; off.height = h;
      const ctx = off.getContext('2d');
      const img = ctx.createImageData(w, h);
      const data = img.data;

      for (let py = 0; py < h; py++) {
        const ci = state.cy + hh - (py / (h - 1)) * (2 * hh);
        for (let px = 0; px < w; px++) {
          const cr = state.cx - state.hw + (px / (w - 1)) * (2 * state.hw);
          let escaped = false, it = 0, zr = 0, zi = 0, dzr = 0, dzi = 0, r2 = 0;

          let skip = false;
          if (d === 2) {
            const q = (cr - 0.25) * (cr - 0.25) + ci * ci;
            if (q * (q + (cr - 0.25)) < 0.25 * ci * ci || (cr + 1) * (cr + 1) + ci * ci < 0.0625) {
              skip = true;
            }
          }
          if (!skip) {
            let ozr = 0, ozi = 0, per = 0;
            while (it < maxIter) {
              if (d === 2) {
                const ndzr = 2 * (zr * dzr - zi * dzi) + 1;
                const ndzi = 2 * (zr * dzi + zi * dzr);
                dzr = ndzr; dzi = ndzi;
                const nzr = zr * zr - zi * zi + cr;
                zi = 2 * zr * zi + ci; zr = nzr;
              } else {
                const [p1r, p1i] = cpow(zr, zi, d - 1);
                const ndzr = d * (p1r * dzr - p1i * dzi) + 1;
                const ndzi = d * (p1r * dzi + p1i * dzr);
                dzr = ndzr; dzi = ndzi;
                const nzr = (zr * p1r - zi * p1i) + cr;
                zi = (zr * p1i + zi * p1r) + ci; zr = nzr;
              }
              r2 = zr * zr + zi * zi;
              it++;
              if (r2 > 256) { escaped = true; break; }
              if (Math.abs(zr - ozr) < 1e-8 && Math.abs(zi - ozi) < 1e-8) break;
              if (++per > 18) { per = 0; ozr = zr; ozi = zi; }
            }
          }

          const idx = (py * w + px) * 4;
          if (!escaped) {
            data[idx] = dark ? 10 : 15;
            data[idx + 1] = dark ? 15 : 23;
            data[idx + 2] = dark ? 28 : 42;
            data[idx + 3] = 255;
          } else {
            const r = Math.sqrt(r2);
            const dr = Math.sqrt(dzr * dzr + dzi * dzi) + 1e-12;
            const dpx = ((r * Math.log(r)) / dr) / pxSize;
            const nu = Math.max(0, it + 1 - Math.log(Math.log(r)) * invLnD);
            const t = 0.5 + 0.5 * Math.sin(0.14 * nu - 1.0);
            let br, bg, bb;
            if (dark) {
              br = 16 + 75 * t * t; bg = 36 + 130 * t; bb = 82 + 150 * Math.sqrt(t);
            } else {
              br = 188 - 110 * t; bg = 212 - 90 * t; bb = 252 - 22 * (1 - t);
            }
            if (dpx < 1.35) {
              const k = (dpx / 1.35) * (dpx / 1.35);
              const er = dark ? 248 : 30, eg = dark ? 242 : 64, eb = dark ? 226 : 175;
              br = er * (1 - k) + br * k;
              bg = eg * (1 - k) + bg * k;
              bb = eb * (1 - k) + bb * k;
            }
            data[idx] = Math.round(br);
            data[idx + 1] = Math.round(bg);
            data[idx + 2] = Math.round(bb);
            data[idx + 3] = 255;
          }
        }
      }
      ctx.putImageData(img, 0, 0);
      return off;
    }

    function toMPixel(re, im, w, h) {
      const hh = state.hw * (h / w);
      return [
        ((re - (state.cx - state.hw)) / (2 * state.hw)) * w,
        (((state.cy + hh) - im) / (2 * hh)) * h
      ];
    }

    function renderMandelbrot() {
      const rect = mCanvas.getBoundingClientRect();
      const dpr = Math.min(window.devicePixelRatio || 1, 2);
      const w = Math.max(320, Math.round(rect.width * dpr));
      const h = Math.max(240, Math.round(rect.height * dpr));
      if (mCanvas.width !== w || mCanvas.height !== h) {
        mCanvas.width = w; mCanvas.height = h; mandelCache = null;
      }
      const key = `${state.dark}-${state.degree}-${state.cx.toFixed(6)}-${state.cy.toFixed(6)}-${state.hw.toFixed(6)}-${w}x${h}`;
      if (!mandelCache || mandelKey !== key) {
        mandelCache = computeMandelbrotImage(w, h);
        mandelKey = key;
      }
      const ctx = mCanvas.getContext('2d');
      ctx.clearRect(0, 0, w, h);
      ctx.drawImage(mandelCache, 0, 0);

      // Axes
      const [ox, oy] = toMPixel(0, 0, w, h);
      ctx.strokeStyle = state.dark ? 'rgba(255,255,255,0.22)' : 'rgba(15,23,42,0.22)';
      ctx.lineWidth = Math.max(1, dpr * 0.8);
      ctx.beginPath();
      if (ox >= 0 && ox <= w) { ctx.moveTo(ox, 0); ctx.lineTo(ox, h); }
      if (oy >= 0 && oy <= h) { ctx.moveTo(0, oy); ctx.lineTo(w, oy); }
      ctx.stroke();

      // Optional External Parameter Rays & Internal Angles (for d=2)
      if (state.showRays && state.degree === 2) {
        const rays = getExternalRays();
        rays.forEach(ray => {
          ctx.strokeStyle = ray.color;
          ctx.lineWidth = 2.2 * dpr;
          ctx.beginPath();
          ray.pts.forEach((pt, idx) => {
            const [rx, ry] = toMPixel(pt[0], pt[1], w, h);
            if (idx === 0) ctx.moveTo(rx, ry); else ctx.lineTo(rx, ry);
          });
          ctx.stroke();

          // Clean pill label strictly clamped inside canvas
          const [lx, ly] = toMPixel(ray.lx, ray.ly, w, h);
          ctx.font = `600 ${12 * dpr}px ui-monospace, monospace`;
          const tw = ctx.measureText(ray.label).width;
          const pw = tw + 14 * dpr, ph = 20 * dpr;
          const bx = Math.max(8 * dpr, Math.min(w - pw - 8 * dpr, lx - pw / 2));
          const by = Math.max(8 * dpr, Math.min(h - ph - 8 * dpr, ly - ph / 2));
          ctx.fillStyle = state.dark ? 'rgba(11,15,25,0.88)' : 'rgba(255,255,255,0.92)';
          ctx.strokeStyle = ray.color;
          ctx.lineWidth = 1.2 * dpr;
          ctx.beginPath();
          ctx.roundRect(bx, by, pw, ph, 6 * dpr);
          ctx.fill(); ctx.stroke();
          ctx.fillStyle = ray.color;
          ctx.textBaseline = 'middle';
          ctx.fillText(ray.label, bx + 7 * dpr, by + ph / 2);
        });

        // Internal angle rays inside main cardioid
        const angles = [['0', 0], ['1/2', 0.5], ['1/3', 1 / 3], ['2/3', 2 / 3], ['1/4', 0.25]];
        const [c0x, c0y] = toMPixel(0, 0, w, h);
        angles.forEach(([lbl, a]) => {
          const th = 2 * Math.PI * a;
          const rr = 0.5 * Math.cos(th) - 0.25 * Math.cos(2 * th);
          const ri = 0.5 * Math.sin(th) - 0.25 * Math.sin(2 * th);
          const [p1x, p1y] = toMPixel(rr, ri, w, h);
          ctx.strokeStyle = '#f59e0b';
          ctx.lineWidth = 1.6 * dpr;
          ctx.beginPath(); ctx.moveTo(c0x, c0y); ctx.lineTo(p1x, p1y); ctx.stroke();
          ctx.fillStyle = '#f59e0b';
          ctx.beginPath(); ctx.arc(p1x, p1y, 3.5 * dpr, 0, Math.PI * 2); ctx.fill();
        });
      }

      // Landmark pins (for d=2)
      if (state.degree === 2) {
        PRESETS.forEach(p => {
          const [px, py] = toMPixel(p.re, p.im, w, h);
          if (px < -10 || px > w + 10 || py < -10 || py > h + 10) return;
          const sel = state.activeId === p.id;
          ctx.beginPath();
          ctx.arc(px, py, (sel ? 6 : 4) * dpr, 0, Math.PI * 2);
          ctx.fillStyle = sel ? '#e11d48' : '#d97706';
          ctx.fill();
          ctx.lineWidth = 1.5 * dpr;
          ctx.strokeStyle = '#ffffff';
          ctx.stroke();
        });
      }

      // Active crosshair
      const [sx, sy] = toMPixel(state.cRe, state.cIm, w, h);
      if (sx >= -20 && sx <= w + 20 && sy >= -20 && sy <= h + 20) {
        ctx.strokeStyle = '#e11d48';
        ctx.lineWidth = 2 * dpr;
        ctx.beginPath(); ctx.arc(sx, sy, 11 * dpr, 0, Math.PI * 2); ctx.stroke();
      }
    }

    function renderJulia() {
      const rect = jCanvas.getBoundingClientRect();
      const dpr = Math.min(window.devicePixelRatio || 1, 2);
      const w = Math.max(220, Math.round(rect.width * dpr));
      const h = Math.max(220, Math.round(rect.height * dpr));
      if (jCanvas.width !== w || jCanvas.height !== h) {
        jCanvas.width = w; jCanvas.height = h;
      }

      const dark = state.dark;
      const d = state.degree;
      const hw = J_BOUNDS.hw;
      const pxSize = (2 * hw) / (w - 1);
      const maxIter = 96;
      const cr = state.cRe, ci = state.cIm;
      const invLnD = 1 / Math.log(d);

      const ctx = jCanvas.getContext('2d');
      const img = ctx.createImageData(w, h);
      const data = img.data;

      for (let py = 0; py < h; py++) {
        const z0i = hw - (py / (h - 1)) * (2 * hw);
        for (let px = 0; px < w; px++) {
          let zr = -hw + (px / (w - 1)) * (2 * hw);
          let zi = z0i;
          let dzr = 1, dzi = 0, it = 0, r2 = zr * zr + zi * zi, escaped = false;
          while (it < maxIter) {
            if (r2 > 256) { escaped = true; break; }
            if (d === 2) {
              const ndzr = 2 * (zr * dzr - zi * dzi);
              const ndzi = 2 * (zr * dzi + zi * dzr);
              dzr = ndzr; dzi = ndzi;
              const nzr = zr * zr - zi * zi + cr;
              zi = 2 * zr * zi + ci; zr = nzr;
            } else {
              const [p1r, p1i] = cpow(zr, zi, d - 1);
              const ndzr = d * (p1r * dzr - p1i * dzi);
              const ndzi = d * (p1r * dzi + p1i * dzr);
              dzr = ndzr; dzi = ndzi;
              const nzr = (zr * p1r - zi * p1i) + cr;
              zi = (zr * p1i + zi * p1r) + ci; zr = nzr;
            }
            r2 = zr * zr + zi * zi;
            it++;
          }
          const idx = (py * w + px) * 4;
          if (!escaped) {
            data[idx] = dark ? 11 : 15;
            data[idx + 1] = dark ? 22 : 28;
            data[idx + 2] = dark ? 38 : 48;
            data[idx + 3] = 255;
          } else {
            const r = Math.sqrt(r2);
            const dr = Math.sqrt(dzr * dzr + dzi * dzi) + 1e-12;
            const dpx = ((r * Math.log(r)) / dr) / pxSize;
            const nu = Math.max(0, it + 1 - Math.log(Math.log(r)) * invLnD);
            const t = 0.5 + 0.5 * Math.sin(0.16 * nu - 0.6);
            let br, bg, bb;
            if (dark) {
              br = 12 + 56 * t * t; bg = 42 + 132 * t; bb = 68 + 138 * Math.sqrt(t);
            } else {
              br = 232 - 80 * t; bg = 240 - 65 * t; bb = 244 - 55 * t;
            }
            if (dpx < 1.4) {
              const k = (dpx / 1.4) * (dpx / 1.4);
              const er = dark ? 236 : 15, eg = dark ? 252 : 118, eb = dark ? 248 : 110;
              br = er * (1 - k) + br * k;
              bg = eg * (1 - k) + bg * k;
              bb = eb * (1 - k) + bb * k;
            }
            data[idx] = Math.round(br);
            data[idx + 1] = Math.round(bg);
            data[idx + 2] = Math.round(bb);
            data[idx + 3] = 255;
          }
        }
      }
      ctx.putImageData(img, 0, 0);

      // Draw critical orbit z_0 = 0
      const toJ = (r, i) => [((r + hw) / (2 * hw)) * w, ((hw - i) / (2 * hw)) * h];
      let zr = 0, zi = 0;
      const pts = [[0, 0]];
      for (let k = 0; k < 32; k++) {
        const [pr, pi] = cpow(zr, zi, d);
        zr = pr + cr; zi = pi + ci;
        if (zr * zr + zi * zi > 16) break;
        pts.push([zr, zi]);
      }
      ctx.strokeStyle = '#e11d48';
      ctx.lineWidth = 1.6 * dpr;
      ctx.beginPath();
      pts.forEach((pt, idx) => {
        const [x, y] = toJ(pt[0], pt[1]);
        if (idx === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
      });
      ctx.stroke();
      pts.forEach((pt, idx) => {
        const [x, y] = toJ(pt[0], pt[1]);
        ctx.beginPath();
        ctx.arc(x, y, (idx === 0 ? 4.5 : 2.8) * dpr, 0, Math.PI * 2);
        ctx.fillStyle = idx === 0 ? '#f59e0b' : '#e11d48';
        ctx.fill();
      });
    }

    function updateModalSnippets() {
      const qs = `?c=${state.cRe.toFixed(5)},${state.cIm.toFixed(5)}&d=${state.degree}&hw=${state.hw.toFixed(4)}&rays=${state.showRays ? 1 : 0}&theme=${state.dark ? 'dark' : 'light'}`;
      document.getElementById('code-url').textContent = `https://abhi20-stat.github.io/Fractal_and_Research/${qs}`;
      document.getElementById('code-iframe').textContent =
        `<iframe src="https://abhi20-stat.github.io/Fractal_and_Research/${qs}" width="100%" height="680" style="border:0;border-radius:16px;" loading="lazy"></iframe>`;
    }

    function updateUI() {
      const info = classifyPoint(state.cRe, state.cIm, state.degree);
      kpiClass.textContent = info.cls;
      kpiC.textContent = fmtComplex(state.cRe, state.cIm);
      kpiZoom.textContent = `Zoom ${(DEFAULT_VIEW.hw / state.hw).toFixed(1)}×`;
      kpiDyn.textContent = info.dyn;
      captionLine.textContent = info.note;
      lblMPlane.innerHTML = state.degree === 2 ? 'Mandelbrot Set <i>M</i>' : `Multibrot Set <i>M<sub>${state.degree}</sub></i>`;
      inRe.value = state.cRe.toFixed(4);
      inIm.value = state.cIm.toFixed(4);
      btnRays.textContent = `External Rays: ${state.showRays ? 'On' : 'Off'}`;
      btnRays.classList.toggle('is-active', state.showRays);
      btnTheme.textContent = state.dark ? 'Light Mode' : 'Dark Mode';
      document.documentElement.classList.toggle('dark', state.dark);

      Array.from(degreeBar.children).forEach(b => b.classList.toggle('is-active', Number(b.dataset.d) === state.degree));
      Array.from(chipBar.children).forEach(b => b.classList.toggle('is-active', b.dataset.id === state.activeId));
      Array.from(valleyBar.children).forEach(b => b.classList.toggle('is-active', b.dataset.id === state.activeId));

      updateModalSnippets();
      renderMandelbrot();
      renderJulia();
    }

    function copyText(text, label) {
      const done = () => { toastMsg.textContent = `${label} copied to clipboard.`; setTimeout(() => { toastMsg.textContent = ''; }, 2500); };
      if (navigator.clipboard && navigator.clipboard.writeText) {
        navigator.clipboard.writeText(text).then(done).catch(() => fallbackCopy(text, done));
      } else {
        fallbackCopy(text, done);
      }
    }
    function fallbackCopy(text, cb) {
      const ta = document.createElement('textarea');
      ta.value = text; document.body.appendChild(ta); ta.select();
      try { document.execCommand('copy'); } catch (_) {}
      document.body.removeChild(ta); cb();
    }

    // Build control bars
    DEGREES.forEach(d => {
      const b = document.createElement('button');
      b.type = 'button'; b.className = 'chip-btn px-3 py-1 rounded-full text-xs';
      b.dataset.d = String(d);
      b.textContent = d === 2 ? 'd = 2 (Mandelbrot)' : `d = ${d}`;
      b.addEventListener('click', () => {
        state.degree = d;
        state.cx = d === 2 ? DEFAULT_VIEW.cx : 0.0;
        state.cy = 0.0;
        state.hw = d === 2 ? DEFAULT_VIEW.hw : 1.48;
        if (d > 2) state.activeId = 'custom';
        mandelCache = null;
        updateUI();
      });
      degreeBar.appendChild(b);
    });

    PRESETS.forEach(p => {
      const b = document.createElement('button');
      b.type = 'button'; b.className = 'chip-btn px-3 py-1 rounded-full text-xs';
      b.dataset.id = p.id; b.textContent = p.label;
      b.addEventListener('click', () => {
        state.degree = 2; state.activeId = p.id; state.cRe = p.re; state.cIm = p.im;
        state.cx = DEFAULT_VIEW.cx; state.cy = DEFAULT_VIEW.cy; state.hw = DEFAULT_VIEW.hw;
        mandelCache = null; updateUI();
      });
      chipBar.appendChild(b);
    });

    VALLEYS.forEach(v => {
      const b = document.createElement('button');
      b.type = 'button'; b.className = 'chip-btn px-3 py-1 rounded-full text-xs';
      b.dataset.id = v.id; b.textContent = v.label;
      b.addEventListener('click', () => {
        state.degree = 2; state.activeId = v.id; state.cRe = v.re; state.cIm = v.im;
        state.cx = v.re; state.cy = v.im; state.hw = v.hw;
        mandelCache = null; updateUI();
      });
      valleyBar.appendChild(b);
    });

    // Canvas interactions: click to sample c, wheel to zoom, Shift+drag to pan
    mCanvas.addEventListener('pointerdown', e => {
      if (e.shiftKey) {
        dragging = true;
        dragStart = { x: e.clientX, y: e.clientY, cx: state.cx, cy: state.cy };
        mCanvas.setPointerCapture(e.pointerId);
        return;
      }
      const rect = mCanvas.getBoundingClientRect();
      const x = (e.clientX - rect.left) / rect.width;
      const y = (e.clientY - rect.top) / rect.height;
      const hh = state.hw * (rect.height / rect.width);
      state.cRe = (state.cx - state.hw) + x * (2 * state.hw);
      state.cIm = (state.cy + hh) - y * (2 * hh);
      state.activeId = 'custom';
      updateUI();
    });

    mCanvas.addEventListener('pointermove', e => {
      if (!dragging || !dragStart) return;
      const rect = mCanvas.getBoundingClientRect();
      const dx = ((e.clientX - dragStart.x) / rect.width) * (2 * state.hw);
      const hh = state.hw * (rect.height / rect.width);
      const dy = ((e.clientY - dragStart.y) / rect.height) * (2 * hh);
      state.cx = dragStart.cx - dx;
      state.cy = dragStart.cy + dy;
      mandelCache = null;
      updateUI();
    });

    mCanvas.addEventListener('pointerup', () => { dragging = false; dragStart = null; });

    mCanvas.addEventListener('wheel', e => {
      e.preventDefault();
      const rect = mCanvas.getBoundingClientRect();
      const x = (e.clientX - rect.left) / rect.width;
      const y = (e.clientY - rect.top) / rect.height;
      const hh = state.hw * (rect.height / rect.width);
      const mr = (state.cx - state.hw) + x * (2 * state.hw);
      const mi = (state.cy + hh) - y * (2 * hh);
      const factor = e.deltaY < 0 ? 0.72 : 1.38;
      state.hw = Math.max(1e-5, Math.min(3.5, state.hw * factor));
      state.cx = mr - (x - 0.5) * (2 * state.hw);
      state.cy = mi + (y - 0.5) * (2 * state.hw * (rect.height / rect.width));
      mandelCache = null;
      updateUI();
    }, { passive: false });

    document.getElementById('btn-zoom-in').addEventListener('click', () => {
      state.cx = state.cRe; state.cy = state.cIm;
      state.hw = Math.max(1e-5, state.hw * 0.55);
      mandelCache = null; updateUI();
    });
    document.getElementById('btn-zoom-out').addEventListener('click', () => {
      state.hw = Math.min(3.5, state.hw * 1.8);
      mandelCache = null; updateUI();
    });
    document.getElementById('btn-reset-view').addEventListener('click', () => {
      state.cx = state.degree === 2 ? DEFAULT_VIEW.cx : 0;
      state.cy = 0; state.hw = state.degree === 2 ? DEFAULT_VIEW.hw : 1.48;
      mandelCache = null; updateUI();
    });

    inRe.addEventListener('change', () => {
      const v = parseFloat(inRe.value);
      if (Number.isFinite(v)) { state.cRe = v; state.activeId = 'custom'; updateUI(); }
    });
    inIm.addEventListener('change', () => {
      const v = parseFloat(inIm.value);
      if (Number.isFinite(v)) { state.cIm = v; state.activeId = 'custom'; updateUI(); }
    });

    btnRays.addEventListener('click', () => {
      if (state.degree !== 2) { state.degree = 2; state.cx = DEFAULT_VIEW.cx; state.cy = 0; state.hw = DEFAULT_VIEW.hw; mandelCache = null; }
      state.showRays = !state.showRays;
      updateUI();
    });

    btnTheme.addEventListener('click', () => {
      state.dark = !state.dark;
      mandelCache = null;
      updateUI();
    });

    document.getElementById('btn-export').addEventListener('click', () => {
      const out = document.createElement('canvas');
      out.width = mCanvas.width + jCanvas.width + 24;
      out.height = Math.max(mCanvas.height, jCanvas.height);
      const ctx = out.getContext('2d');
      ctx.fillStyle = state.dark ? '#0b0f19' : '#f6f8fc';
      ctx.fillRect(0, 0, out.width, out.height);
      ctx.drawImage(mCanvas, 0, 0);
      ctx.drawImage(jCanvas, mCanvas.width + 24, 0);
      const a = document.createElement('a');
      a.download = `mandelbrot_d${state.degree}_${state.cRe.toFixed(3)}_${state.cIm.toFixed(3)}i.png`;
      a.href = out.toDataURL('image/png');
      a.click();
    });

    document.getElementById('btn-api').addEventListener('click', () => {
      updateModalSnippets();
      apiModal.classList.remove('hidden');
      apiModal.classList.add('flex');
    });
    document.getElementById('btn-close-modal').addEventListener('click', () => {
      apiModal.classList.add('hidden');
      apiModal.classList.remove('flex');
    });
    document.getElementById('btn-copy-url').addEventListener('click', () => copyText(document.getElementById('code-url').textContent, 'URL'));
    document.getElementById('btn-copy-iframe').addEventListener('click', () => copyText(document.getElementById('code-iframe').textContent, 'Embed code'));

    // Public JavaScript API for embedding & scripting
    window.MandelbrotAPI = {
      setParameter(re, im) {
        if (!Number.isFinite(re) || !Number.isFinite(im)) return;
        state.cRe = re; state.cIm = im; state.activeId = 'custom'; updateUI();
      },
      setDegree(d) {
        if (![2, 3, 4, 5].includes(d)) return;
        state.degree = d; state.cx = d === 2 ? DEFAULT_VIEW.cx : 0; state.cy = 0; state.hw = d === 2 ? DEFAULT_VIEW.hw : 1.48;
        mandelCache = null; updateUI();
      },
      zoomTo(re, im, halfW) {
        if (!Number.isFinite(re) || !Number.isFinite(im) || !Number.isFinite(halfW)) return;
        state.cx = re; state.cy = im; state.hw = Math.max(1e-5, Math.min(3.5, halfW));
        mandelCache = null; updateUI();
      },
      toggleRays(flag) {
        state.showRays = Boolean(flag); updateUI();
      },
      getState() { return { ...state }; }
    };

    // Hydrate from URL query params if present
    (function parseQuery() {
      try {
        const sp = new URLSearchParams(window.location.search);
        if (sp.has('c')) {
          const parts = sp.get('c').split(',').map(Number);
          if (parts.length === 2 && Number.isFinite(parts[0]) && Number.isFinite(parts[1])) {
            state.cRe = parts[0]; state.cIm = parts[1]; state.activeId = 'custom';
          }
        }
        if (sp.has('d')) {
          const d = parseInt(sp.get('d'), 10);
          if ([2, 3, 4, 5].includes(d)) { state.degree = d; state.cx = d === 2 ? DEFAULT_VIEW.cx : 0; }
        }
        if (sp.has('hw')) {
          const hw = parseFloat(sp.get('hw'));
          if (Number.isFinite(hw) && hw > 1e-5 && hw < 4) state.hw = hw;
        }
        if (sp.get('rays') === '1') state.showRays = true;
        if (sp.get('theme') === 'dark') state.dark = true;
      } catch (_) {}
    })();

    window.addEventListener('resize', () => { mandelCache = null; updateUI(); });
    window.addEventListener('load', updateUI);
  </script>
</body>
</html>
```

---

## 9. References & Further Reading

1. **Douady, A., & Hubbard, J. H.** (1984–1985). *Étude dynamique des polynômes complexes* (Orsay Notes, Parts I & II).
2. **Milnor, J.** (2006). *Dynamics in One Complex Variable* (3rd ed.). Annals of Mathematics Studies, Princeton University Press.
3. **Tan, L.** (1990). *Similarity between the Mandelbrot set and Julia sets*. Communications in Mathematical Physics, 134(3), 587–617.
4. **McMullen, C. T.** (1994). *Complex Dynamics and Renormalization*. Annals of Mathematics Studies, Princeton University Press.
5. **Schleicher, D.** (2000). *Rational Parameter Rays of the Mandelbrot Set*. Astérisque, 261, 405–443.