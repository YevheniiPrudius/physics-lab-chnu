<p align="center">
  <a href="https://physlab-chnu.netlify.app">
    <img src="docs/images/banner.png" alt="Virtual laboratory of phase and structural transformations" width="100%">
  </a>
</p>

<h1 align="center">Virtual Laboratory of Phase and Structural Transformations</h1>

<p align="center">
  <b>26 interactive models of thermodynamics and kinetics of materials — running entirely in the browser.</b><br>
  Ising and Potts models, nucleation, spinodal decomposition, grain growth, diffusion, the Kirkendall effect and size effects in nanoparticles.
</p>

<p align="center">
  <a href="https://physlab-chnu.netlify.app"><img alt="Live demo" src="https://img.shields.io/badge/live%20demo-physlab--chnu.netlify.app-0066cc?style=for-the-badge"></a>
</p>

<p align="center">
  <img alt="Models" src="https://img.shields.io/badge/models-26-0066cc">
  <img alt="Verified" src="https://img.shields.io/badge/verified-17%2F26-2e7d32">
  <img alt="Glossary" src="https://img.shields.io/badge/glossary-112%20terms-6a5acd">
  <img alt="No build step" src="https://img.shields.io/badge/build-none-lightgrey">
  <img alt="WebGL2" src="https://img.shields.io/badge/3D-WebGL2-990000">
  <img alt="Vanilla JS" src="https://img.shields.io/badge/JavaScript-vanilla-f7df1e?logo=javascript&logoColor=black">
  <a href="LICENSE"><img alt="License: CC BY-NC-SA 4.0" src="https://img.shields.io/badge/license-CC%20BY--NC--SA%204.0-lightgrey"></a>
</p>

<p align="center">
  <a href="#-models">Models</a> ·
  <a href="#-features">Features</a> ·
  <a href="#-run-locally">Run locally</a> ·
  <a href="#-project-structure">Structure</a> ·
  <a href="#-citation">Citation</a> ·
  <a href="#-license">License</a>
</p>

---

## About

This is a virtual laboratory for university courses on **phase transitions, statistical physics and physical kinetics of materials**.
Every model is a self-contained web page: you change temperature, composition, lattice type or system size and watch the
simulation respond in real time, with live plots next to the lattice and a theory section with formulas and references below it.

The lab was developed as a master's thesis at **Bohdan Khmelnytsky National University of Cherkasy (Ukraine)**
under the supervision of **Prof. Andriy M. Gusak**. The interface and documentation are in Ukrainian.

> **Status.** ✅ — the physics, the code and the cited sources of the model have been fully reviewed.
> 🧪 — beta: the model works, but its review is still in progress.

## 🖼 Screenshots

<p align="center">
  <img src="docs/images/model-page.png" alt="SKMF 2D model page: concentration field and phase diagram" width="100%">
  <br><sub><b>Model 4.2 · SKMF 2D</b> — spinodal decomposition of an A–B alloy; click on the phase diagram to choose the state.</sub>
</p>

<table>
  <tr>
    <td width="33%"><img src="docs/images/rotators-2d.png" alt="2D rotators with topological defects"></td>
    <td width="33%"><img src="docs/images/skmf-3d.png" alt="SKMF 3D spinodal structure"></td>
    <td width="33%"><img src="docs/images/dealloying.png" alt="Dealloying of an Ag–Au nanoparticle"></td>
  </tr>
  <tr>
    <td align="center"><sub><b>2.2 · Rotators 2D</b><br>nematic order and topological defects</sub></td>
    <td align="center"><sub><b>4.3 · SKMF 3D</b><br>bicontinuous spinodal structure</sub></td>
    <td align="center"><sub><b>12.1 · Dealloying</b><br>nanoporous gold from an Ag–Au alloy</sub></td>
  </tr>
</table>

<p align="center">
  <img src="docs/images/kirkendall-3d.png" alt="Kirkendall effect in 3D" width="100%">
  <br><sub><b>Model 6.2 · Kirkendall effect</b> — A–B diffusion couple with vacancies; the red plane is the Kirkendall marker plane.</sub>
</p>

## 📚 Models

The 26 models are grouped into four parts, following the structure of the course.

### Part I · Phase transitions and critical phenomena

| # | Model | What it shows | |
|:--|:--|:--|:-:|
| 1.1 | [**Mean-field model**](https://physlab-chnu.netlify.app/models/model-1_1-mean-field.html) | Para–ferro transition via the order parameter and free energy · Curie–Weiss, Landau | ✅ |
| 1.2 | [**Ising Monte Carlo 2D**](https://physlab-chnu.netlify.app/models/model-1_2-ising-2d.html) | Metropolis and Wolff algorithms, comparison with Onsager's exact solution | ✅ |
| 1.3 | [**Ising Monte Carlo 3D**](https://physlab-chnu.netlify.app/models/model-1_3-ising-3d.html) | 3D ordering, finite-size scaling of γ/ν and β/ν | ✅ |
| 1.4 | [**Domain kinetics**](https://physlab-chnu.netlify.app/models/model-1_4-domain-kinetics.html) | Coarsening after a quench: t<sup>1/2</sup> (Glauber) vs t<sup>1/3</sup> (Kawasaki) | ✅ |
| 1.5 | [**Potts model**](https://physlab-chnu.netlify.app/models/model-1_5-potts.html) | Multi-state model of domains, grains and ordering | ✅ |
| 1.6 | [**Potts model 3D**](https://physlab-chnu.netlify.app/models/model-1_6-potts-3d.html) | Grain growth in a cube: normal and abnormal growth, Zener pinning | ✅ |
| 2.1 | [**Rotators 1D**](https://physlab-chnu.netlify.app/models/model-2_1-rotators-1d.html) | Nematic XY chain with periodic boundaries, Verlet dynamics | ✅ |
| 2.2 | [**Rotators 2D**](https://physlab-chnu.netlify.app/models/model-2_2-rotators-2d.html) | Nematic rotators on square / triangular lattices, topological defects | ✅ |
| 2.3 | [**Rotators 3D**](https://physlab-chnu.netlify.app/models/model-2_3-rotators-3d.html) | Lebwohl–Lasher nematic on a simple cubic lattice | ✅ |

### Part II · First-order transformations and microstructure evolution

| # | Model | What it shows | |
|:--|:--|:--|:-:|
| 3.1 | [**Crystallisation: nucleation and growth**](https://physlab-chnu.netlify.app/models/model-3_1-kjma.html) | KJMA kinetics, Avrami exponent, Voronoi grain mosaic | 🧪 |
| 4.1 | [**Stochastic nucleation**](https://physlab-chnu.netlify.app/models/model-4_1-nucleation.html) | Critical nucleus, Zeldovich factor, exact Becker–Döring kinetics (Gillespie) | 🧪 |
| 4.2 | [**SKMF 2D**](https://physlab-chnu.netlify.app/models/model-4_2-skmf.html) | Stochastic kinetic mean-field: nucleation and spinodal decomposition of an A–B alloy | ✅ |
| 4.3 | [**SKMF 3D**](https://physlab-chnu.netlify.app/models/model-4_3-skmf-3d.html) | The same in bulk sc · bcc · fcc crystals, WebGL2 rendering | ✅ |
| 5.1 | [**Grain growth: mean field**](https://physlab-chnu.netlify.app/models/model-5_1-grain-growth-mean-field.html) | Hillert and Gusak–Tu theories in 2D and 3D, size distributions | ✅ |
| 5.2 | [**Grain boundary and triple-junction motion**](https://physlab-chnu.netlify.app/models/model-5_2-grain-boundaries.html) | Curvature- vs junction-controlled growth, von Neumann–Mullins law | ✅ |

### Part III · Diffusion and diffusion-controlled transformations in alloys

| # | Model | What it shows | |
|:--|:--|:--|:-:|
| 6.1 | [**Diffusion in a lattice gas**](https://physlab-chnu.netlify.app/models/model-6_1-random-walk.html) | Tracer D* and chemical D̃, erfc profile, correlation factor f₀ = 1/(π − 1) | ✅ |
| 6.2 | [**Kirkendall effect**](https://physlab-chnu.netlify.app/models/model-6_2-kirkendall.html) | Marker shift x<sub>K</sub> ∝ √t, vacancy sinks, Darken and Manning relations, 2D & 3D | ✅ |
| 7.1 | [**Growth of intermediate-phase layers**](https://physlab-chnu.netlify.app/models/model-7_1-reaction-diffusion.html) | Linear vs parabolic growth, phase competition, critical thickness | 🧪 |
| 8.1 | [**Vacancy-mediated decomposition · MC 2D**](https://physlab-chnu.netlify.app/models/model-8_1-vacancy-decomposition.html) | ABV model, exact Onsager–Yang binodal, coarsening R̄ ∝ t<sup>1/3</sup> | 🧪 |
| 8.2 | [**Vacancy-mediated decomposition · MC 3D**](https://physlab-chnu.netlify.app/models/model-8_2-vacancy-decomposition-3d.html) | Bicontinuous structure, MC binodal vs mean field, vacancy segregation | 🧪 |
| 9.1 | [**Bragg–Williams and Monte Carlo**](https://physlab-chnu.netlify.app/models/model-9_1-ordering.html) | Ordering of binary alloys on seven lattices: theory beside simulation | ✅ |
| 10.1 | [**Nucleation and growth of pores**](https://physlab-chnu.netlify.app/models/model-10_1-pores.html) | Vacancy-supersaturated crystal, void coalescence, void-denuded zone | 🧪 |

### Part IV · Size effects in small particles

| # | Model | What it shows | |
|:--|:--|:--|:-:|
| 10.2 | [**Hollow nanoparticle**](https://physlab-chnu.netlify.app/models/model-10_2-hollow-nanoparticle.html) | Kirkendall void formation and Gibbs–Thomson collapse: MC vs phenomenology | 🧪 |
| 11.1 | [**Decomposition in a nanoparticle**](https://physlab-chnu.netlify.app/models/model-11_1-nanoparticle-decomposition.html) | Surface segregation (McLean), matrix depletion, suppressed decomposition | 🧪 |
| 11.2 | [**Two states and hysteresis**](https://physlab-chnu.netlify.app/models/model-11_2-nanoparticle-hysteresis.html) | Single- ↔ two-phase switching, −ln P(n), heating/cooling hysteresis loop | 🧪 |
| 12.1 | [**Dealloying of an Ag–Au nanoparticle**](https://physlab-chnu.netlify.app/models/model-12_1-dealloying.html) | Kinetic MC of selective dissolution: passivation vs nanoporous gold (Erlebacher) | ✅ |

## ✨ Features

- **Zero install.** Open the link and the model runs: plain HTML, CSS and JavaScript, no build step, no server-side code.
- **Real-time simulation.** Monte Carlo (Metropolis, Glauber, Kawasaki, Wolff, kinetic MC), stochastic kinetic mean field,
  Langevin and Verlet dynamics, Gillespie algorithm — computed on the fly in the browser.
- **3D in WebGL2.** Large cubic lattices (up to 128³ sites) with orbit control, slices and surface views.
- **Theory next to the experiment.** Every page has a documentation section with derivations (KaTeX), limits of applicability and
  a reference list with links to open-access sources.
- **Glossary.** 112 terms with 38 SVG figures; terms are highlighted in the text and explained in tooltips.
- **Export.** Save plots and fields as PNG, record simulations to video, download data as CSV.

## 🚀 Run locally

The site is fully static. Open `index.html` in a browser, or serve the folder with any HTTP server:

```bash
git clone https://github.com/YevheniiPrudius/physics-lab-chnu.git
cd physics-lab-chnu
python3 -m http.server 8000
# open http://localhost:8000
```

A modern browser with WebGL2 is required (Chrome, Edge, Firefox, Safari 15+).

## 🗂 Project structure

```text
physics-lab-chnu/
├── index.html            # catalogue of all models
├── about.html            # about the project, authors, terms of use
├── glossary.html         # glossary of terms
├── models/               # one HTML page per model (model-<part>_<n>-<name>.html)
├── js/
│   ├── common.js         # shared UI: controls, plots, export, KaTeX
│   ├── glossary*.js      # glossary data, figures and tooltips
│   ├── rotator-video.js  # MP4 recording
│   └── models/           # simulation code of each model
├── css/                  # base, catalogue, model-page and glossary styles
├── img/                  # icons, social card, illustrations
├── vendor/               # KaTeX, mp4-muxer (MIT)
├── tools/glossary/       # helper scripts for building the glossary
└── docs/images/          # images for this README
```

## 📖 Citation

If you use the lab in teaching or research, please cite it. GitHub shows a **“Cite this repository”** button generated from
[`CITATION.cff`](CITATION.cff).

```bibtex
@software{prudius_gusak_2026_physlab,
  author  = {Prudius, Yevhenii and Gusak, Andriy M.},
  title   = {Virtual Laboratory of Phase and Structural Transformations},
  year    = {2026},
  url     = {https://physlab-chnu.netlify.app},
  note    = {Source code: https://github.com/YevheniiPrudius/physics-lab-chnu}
}
```

## 👥 Authors

- **Yevhenii Prudius** — development, models, documentation
- **Prof. Andriy M. Gusak** — scientific supervision, physical models

Bohdan Khmelnytsky National University of Cherkasy, Ukraine.

## 📄 License

The site, the code and the texts are licensed under
[**Creative Commons Attribution-NonCommercial-ShareAlike 4.0**](https://creativecommons.org/licenses/by-nc-sa/4.0/) —
you may use and adapt them for teaching and research with attribution, but not for commercial purposes;
derivatives must be shared under the same license. Third-party libraries in `vendor/` (KaTeX, mp4-muxer) keep their own
MIT licenses. See [LICENSE](LICENSE).

<p align="center"><sub>Made in Cherkasy, Ukraine 🇺🇦</sub></p>
