<script setup lang="ts">
import { withBase } from 'vitepress'

const examples = [
  ['01', 'Silicon', 'Localize valence bands', 'Read a DFT calculation and minimize the spread of four Wannier functions.', 'maximal_localization'],
  ['02', 'Graphene', 'Visualize orbitals', 'Disentangle the bands of graphene and inspect the Wannier functions in real space.', 'realspace_wf'],
  ['03', 'Silicon', 'Interpolate a band structure', 'Build a tight-binding model and compare the interpolated bands with Wannier90.', 'band_structure']
]
</script>

<template>
  <div class="landing">
    <section class="intro">
      <div>
        <p class="label">Computational materials science</p>
        <h1>Wannier<span>.jl</span></h1>
        <p class="lead">Construct Wannier functions and interpolate electronic bands in Julia.</p>
        <div class="actions">
          <a :href="withBase('/start')">Get started <span>→</span></a>
          <a :href="withBase('/examples_foreword')">Explore examples</a>
        </div>
      </div>
      <svg viewBox="0 0 540 430" role="img" aria-label="Schematic orbital with four lobes of alternating sign on a crystal lattice">
        <defs>
          <pattern id="lattice" width="88" height="60" patternUnits="userSpaceOnUse">
            <path d="M0 0L88 60M0 60L88 0" fill="none" stroke="currentColor" opacity=".14"/>
            <circle cx="44" cy="30" r="2.4" fill="currentColor" opacity=".45"/>
          </pattern>
          <radialGradient id="fade">
            <stop offset="45%" stop-color="white"/><stop offset="100%" stop-color="white" stop-opacity="0"/>
          </radialGradient>
          <mask id="edge"><ellipse cx="270" cy="215" rx="270" ry="215" fill="url(#fade)"/></mask>
          <radialGradient v-for="(color,i) in ['#365ff3','#f26036']" :id="'phase'+i" :key="i" cx=".68" cy=".26" r=".76">
            <stop stop-color="white"/><stop offset=".54" :stop-color="color"/>
            <stop offset="1" :stop-color="i ? '#a3271b' : '#0e2382'"/>
          </radialGradient>
          <g id="mesh" fill="none" stroke="white" stroke-width=".65" opacity=".64">
            <ellipse v-for="n in 23" :key="n" :cx="100+94*Math.cos(n*Math.PI/24)" cy="0"
              :rx="14*Math.sin(n*Math.PI/24)" :ry="62*Math.sin(n*Math.PI/24)"/>
            <ellipse v-for="n in 8" :key="n" cx="100" cy="0" rx="95" :ry="62*Math.sin(n*Math.PI/17)"/>
          </g>
        </defs>
        <rect width="540" height="430" fill="url(#lattice)" mask="url(#edge)"/>
        <g transform="translate(270 215) rotate(-14) scale(1 .79) rotate(-36)">
          <g v-for="i in [0,3,1,2]" :key="i" :transform="'rotate('+90*i+')'">
            <ellipse cx="100" cy="0" rx="95" ry="62" :fill="'url(#phase'+(i%2)+')'"/>
            <use href="#mesh"/>
          </g>
        </g>
      </svg>
    </section>
    <section class="work">
      <div class="heading">
        <h2>Worked examples</h2>
        <a :href="withBase('/examples_foreword')">All examples →</a>
      </div>
      <div class="examples">
        <a v-for="[number,material,title,summary,slug] in examples" :key="slug"
            :href="withBase('/examples/'+slug)">
          <div class="label">{{ number }} &nbsp; / &nbsp; {{ material }} <span>↗</span></div>
          <h3>{{ title }}</h3>
          <p>{{ summary }}</p>
        </a>
      </div>
    </section>
    <footer>Wannier.jl is under active development. The API may change.
      <a :href="withBase('/architecture')">Package architecture →</a>
    </footer>
  </div>
</template>
