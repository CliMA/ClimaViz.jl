```@raw html
---
layout: home

hero:
  name: ClimaViz.jl
  text: Web dashboards for CliMA simulations
  tagline: Explore ClimaAtmos, ClimaLand and ClimaCoupler output in the browser, benchmark it against observations, and play with the parameterisations behind it, from HPC or locally.
  actions:
    - theme: brand
      text: Get started
      link: /dashboard
    - theme: alt
      text: Live dashboards
      link: '#Live-dashboards'
    - theme: alt
      text: API reference
      link: /api

features:
  - title: Interactive dashboards
    details: Maps, time series, vertical profiles and transects of every diagnostic in a simulation output folder.
    link: /dashboard
  - title: Observation benchmarking
    details: Bias maps, metrics and a one-page model performance summary against ERA5, GPCP, CarbonTracker, GOSIF and more (built-in artifacts).
  - title: ClimaCoupler support
    details: Browse the atmos, land, ocean and sea-ice components of a coupled run from one dashboard (coupled = true).
  - title: HPC and local
    details: Run directly on an HPC cluster with SSH port forwarding, or test and visualize locally before deployment.
  - title: ParamViz
    details: 31 ClimaLand and ClimaAtmos parameterisations as interactive response surfaces, with choosable axes and units.
    link: /extensions
  - title: CliCal
    details: A dashboard for calibration EKI objects from ClimaCalibrate.jl.
    link: /extensions
  - title: Cloud animations
    details: Generate animations of clouds from ClimaAtmos outputs.
  - title: Built on Makie and Bonito
    details: Pure Julia, served by Bonito with WGLMakie figures; ClimaAnalysis reads the output.
---
```

```@meta
CurrentModule = ClimaViz
```

ClimaViz is a Julia package for generating web dashboards from climate simulation outputs directly from HPC or locally. It currently supports ClimaAtmos, ClimaLand and ClimaCoupler.

## Live dashboards

Both dashboards below are live and interactive: they run on a server, exactly as `dashboard` and `dashboard_paramviz` do on your machine.

### ClimaAtmos AMIP simulation

A ClimaAtmos AMIP run served with [`dashboard`](@ref). Pick a variable, month and height, click the map for a local time series and vertical profile, and compare with observations.

```@raw html
<div class="cv-embed" style="--cv-max: 2346px;">
  <div class="cv-frame" data-width="2346" style="aspect-ratio: 2346 / 1300; background: #000;">
    <iframe src="https://dashboard.cupoftea.earth/amip/" title="ClimaAtmos AMIP dashboard (live)" loading="lazy" scrolling="no" style="width: 2346px; height: 1300px;"></iframe>
    <button type="button" class="cv-shield" aria-label="Use the AMIP dashboard"><span>Click to use the dashboard</span></button>
  </div>
  <p class="cv-caption">Scaled to fit this page; click it to use it. <a href="https://dashboard.cupoftea.earth/amip/" target="_blank" rel="noopener">Open full screen ↗</a></p>
</div>
<p class="cv-fallback">This dashboard needs a wider screen: <a href="https://dashboard.cupoftea.earth/amip/" target="_blank" rel="noopener">open the AMIP dashboard ↗</a></p>
```

### ParamViz

The ClimaLand and ClimaAtmos parameterisations of [`dashboard_paramviz`](@ref). Choose a domain and a parameterisation, which inputs go on the x and y axes, and the units, then move the sliders.

```@raw html
<div class="cv-embed" style="--cv-max: 1340px;">
  <div class="cv-frame" data-width="1340" style="aspect-ratio: 1340 / 1600; background: #f6f7f9;">
    <iframe src="https://dashboard.cupoftea.earth/paramviz/" title="ParamViz (live)" loading="lazy" style="width: 1340px; height: 1600px;"></iframe>
    <button type="button" class="cv-shield" aria-label="Use ParamViz"><span>Click to use the dashboard</span></button>
  </div>
  <p class="cv-caption">Click it to use it. <a href="https://dashboard.cupoftea.earth/paramviz/" target="_blank" rel="noopener">Open full screen ↗</a></p>
</div>
<p class="cv-fallback">This dashboard needs a wider screen: <a href="https://dashboard.cupoftea.earth/paramviz/" target="_blank" rel="noopener">open ParamViz ↗</a></p>
```

## Quick Start

### Installation

```julia
using Pkg
Pkg.add("ClimaViz")
```

### Basic Usage

```julia
using ClimaViz

# Provide the path to your output directory
path = "output/"

# Launch the web dashboard
dashboard(path)
```

Then open `http://localhost:8080/` in your browser.

### Using from HPC

When running from HPC, you need to set up SSH port forwarding:

```shell
ssh -L 8080:localhost:8080 user@ssh.example.com
```

Then run the Julia code as shown above and access the dashboard on your local browser at `http://localhost:8080/`.

## Table of Contents

```@contents
Pages = ["index.md", "dashboard.md", "api.md", "extensions.md", "examples.md"]
Depth = 2
```

## See Also

- [ClimaAnalysis.jl](https://github.com/CliMA/ClimaAnalysis.jl) - The analysis backend used by ClimaViz
- [ClimaCalibrate.jl](https://github.com/CliMA/ClimaCalibrate.jl) - For calibration workflows

```@raw html
<script setup>
import { onMounted, onBeforeUnmount } from 'vue'

// Scale each live dashboard (an iframe at its natural size) to the width of its
// frame. A shield over the iframe keeps the mouse wheel scrolling the page (Makie
// axes zoom on scroll); a click hands the dashboard the pointer until it leaves.
let observer
onMounted(() => {
  observer = new ResizeObserver((entries) => {
    for (const entry of entries) {
      const frame = entry.target
      const scale = Math.min(1, entry.contentRect.width / Number(frame.dataset.width))
      frame.style.setProperty('--cv-scale', String(scale))
    }
  })
  document.querySelectorAll('.cv-frame').forEach((frame) => {
    observer.observe(frame)
    frame.querySelector('.cv-shield').addEventListener('click', () => {
      frame.classList.add('cv-active')
      frame.querySelector('iframe').focus()
    })
    frame.addEventListener('mouseleave', () => frame.classList.remove('cv-active'))
  })
})
onBeforeUnmount(() => observer && observer.disconnect())
</script>

<style>
/* Home page only (.VPHome): keep prose to a readable width, let the live dashboards use the screen. */
@media (min-width: 960px) {
  .VPHome .vp-doc div:has(> .cv-embed) > :not(.cv-embed) {
    max-width: 860px;
    margin-left: auto;
    margin-right: auto;
  }
}
.VPHome .cv-embed {
  --cv-width: min(calc(100vw - 64px), var(--cv-max));
  width: var(--cv-width);
  margin: 20px 0 8px calc((100% - var(--cv-width)) / 2);
}
.VPHome .cv-frame {
  position: relative;
  width: 100%;
  overflow: hidden;
  border-radius: 10px;
  box-shadow: 0 0 0 1px var(--vp-c-divider), 0 6px 24px rgba(0, 0, 0, 0.12);
}
.VPHome .cv-frame iframe {
  position: absolute;
  top: 0;
  left: 0;
  border: 0;
  transform: scale(var(--cv-scale, 0.5));
  transform-origin: 0 0;
}
.VPHome .cv-shield {
  position: absolute;
  inset: 0;
  width: 100%;
  height: 100%;
  margin: 0;
  padding: 0;
  border: 0;
  background: transparent;
  cursor: pointer;
  display: flex;
  align-items: flex-end;
  justify-content: center;
}
.VPHome .cv-shield span {
  margin-bottom: 18px;
  padding: 6px 14px;
  border-radius: 999px;
  background: var(--vp-c-brand-1);
  color: #fff;
  font-size: 14px;
  box-shadow: 0 2px 10px rgba(0, 0, 0, 0.3);
  opacity: 0;
  transition: opacity 0.2s;
}
.VPHome .cv-shield:hover span,
.VPHome .cv-shield:focus-visible span {
  opacity: 1;
}
.VPHome .cv-frame.cv-active .cv-shield {
  display: none;
}
.VPHome .vp-doc p.cv-caption {
  margin: 8px 0 0;
  text-align: right;
  font-size: 14px;
  color: var(--vp-c-text-2);
}
.VPHome .vp-doc p.cv-fallback {
  display: none;
}
@media (max-width: 899px) {
  .VPHome .cv-embed {
    display: none;
  }
  .VPHome .vp-doc p.cv-fallback {
    display: block;
  }
}
</style>
```
