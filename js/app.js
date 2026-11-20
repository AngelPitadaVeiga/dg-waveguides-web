// User interface: choice of the case and of the parameters, animation of the
// time loop and drawing of the results.

'use strict';

import { loadCase, createSim, step, stableStep, evalFields } from './varstar2d.js';
import { fieldLayout, makeColormap, drawField, setupChart, drawChart } from './render.js';

const $ = (id) => document.getElementById(id);

// Parameters of the page
const state = {
    geo: 'bend', angle: 90, r_in: '1', h: '4', deg: '3',
    flux: 'upwind', alpha: 1, cfl: 0.9, freq: 0.5, field: 'H', chart: 'ports',
};
const RUN_SECONDS = 9;      // wall time of a whole simulation
const FRAME_BUDGET = 22;    // ms of computation per frame at 60 fps

let cs = null;              // current case
let sim = null;             // current simulation
let layout = null;          // raster of the field
let chartDpr = 1;
let running = false;
let finished = false;
let blown = false;
let lastFrame = 0;
let loadToken = 0;
const cache = new Map();

// Incident pulse and duration of the simulation ------------------------------

function pulse() {
    const omega = state.freq*Math.PI;
    const sigma = 8/omega;
    const t0 = 3*sigma;
    const u = (t) => Math.sin(omega*(t - t0))*Math.exp(-(((t - t0)/sigma)**2));
    // Energy injected by the pulse, int u^2 dt, with the unit admittance and width
    const e_inc = 0.5*sigma*Math.sqrt(Math.PI/2)*(1 - Math.exp(-0.5*(omega*sigma)**2));
    return { omega, sigma, t0, u, e_inc };
}

function timeEnd() {
    const p = pulse();
    return 2*p.t0 + cs.meta.len_axis + 6;
}

function caseId() {
    if (state.geo === 'straight') {
        return `a000_r1_h${state.h}_p${state.deg}`;
    }
    return `a${String(state.angle).padStart(3, '0')}_r${state.r_in}_h4_p3`;
}

// Colors ---------------------------------------------------------------------

function css(name) {
    return getComputedStyle(document.documentElement).getPropertyValue(name).trim();
}

function isDark() {
    const t = document.documentElement.dataset.theme;
    return t ? t === 'dark' : window.matchMedia('(prefers-color-scheme: dark)').matches;
}

function colormaps() {
    const dark = isDark();
    const mid = dark ? [32, 35, 38] : [246, 246, 244];
    return {
        H: makeColormap([[33, 102, 172], [103, 169, 207], mid, [239, 138, 98], [178, 24, 43]]),
        E: makeColormap(dark ? [mid, [40, 90, 130], [95, 176, 232], [220, 240, 255]]
                             : [mid, [158, 202, 225], [49, 130, 189], [8, 48, 107]]),
    };
}
let cmaps = colormaps();

function updateColorbar() {
    const stops = state.field === 'H'
        ? ['#2166ac', '#67a9cf', isDark() ? '#202326' : '#f6f6f4', '#ef8a62', '#b2182b']
        : (isDark() ? ['#202326', '#285a82', '#5fb0e8', '#dcf0ff'] : ['#f6f6f4', '#9ecae1', '#3182bd', '#08306b']);
    $('cb-bar').style.background = `linear-gradient(90deg, ${stops.join(', ')})`;
    $('cb-min').textContent = state.field === 'H' ? '−1' : '0';
    $('cb-max').textContent = state.field === 'H' ? 'Hz  1' : '|E|  1';
}

// Drawing --------------------------------------------------------------------

function layoutAll() {
    if (!cs) return;
    // Widths of the card, or of the window if the page is not laid out yet
    const fallback = Math.max(240, Math.min(window.innerWidth || 375, 720) - 66);
    const w  = $('field').parentElement.clientWidth || fallback;
    const wc = $('chart').parentElement.clientWidth || fallback;
    const hmax = 0.5*(window.innerHeight || 800);
    layout = fieldLayout($('field'), cs, w, Math.min(hmax, 1.05*w));
    chartDpr = setupChart($('chart'), wc, 170);
}

function draw() {
    if (!cs || !sim) return;
    const colors = { outline: css('--muted'), ink: css('--ink'), grid: css('--line'), muted: css('--muted') };

    // Field
    const views = [];
    cs.vis.forEach((v, iptc) => views.push(layout.values.subarray(layout.bases[iptc], layout.bases[iptc] + v.npts[0]*v.npts[1])));
    evalFields(cs, sim, state.field, views);
    const [vmin, vmax] = state.field === 'H' ? [-1, 1] : [0, 1];
    drawField($('field'), layout, cmaps[state.field], vmin, vmax, colors);

    $('t-readout').innerHTML = `t = <b>${(sim.n*sim.time_step).toFixed(1)}</b> / ${timeEnd().toFixed(1)}`;

    // Chart
    const p = pulse();
    const T = timeEnd();
    const t = sim.t;
    let series, axes, legend;
    if (state.chart === 'ports') {
        const tt = [], inc = [];
        for (let k = 0; k <= 400; k++) {
            tt.push(T*k/400);
            inc.push(p.u(T*k/400));
        }
        const refl = sim.c_entry.map((c, k) => 10*(c - p.u(t[k])));
        series = [
            { x: tt, y: inc, color: css('--s-inc'), width: 1.5 },
            { x: t, y: refl, color: css('--s-ref'), width: 2 },
        ];
        legend = [['Incident', '--s-inc'], ['Reflected ×10', '--s-ref']];
        if (state.geo === 'straight') {
            const ex = tt.map((x) => p.u(x - cs.meta.len_axis));
            series.push({ x: tt, y: ex, color: css('--s-ex'), width: 1.2, dash: [4, 3] });
            series.push({ x: t, y: sim.c_exit, color: css('--s-out'), dots: 140 });
            legend.push(['Transmitted, exact', '--s-ex', true], ['Transmitted, numerical', '--s-out']);
        } else {
            series.push({ x: t, y: sim.c_exit, color: css('--s-out'), width: 2 });
            legend.push(['Transmitted', '--s-out']);
        }
        axes = { xmax: T, ymin: -1.1, ymax: 1.1, yticks: [-1, 0, 1], yfmt: (y) => String(y) };
    } else if (state.chart === 'energy') {
        const emax = 1.15*p.e_inc;
        series = [{ x: t, y: sim.energy, color: css('--s-out'), width: 2 }];
        legend = [['Discrete energy in the guide', '--s-out']];
        axes = { xmax: T, ymin: 0, ymax: emax, yticks: [0, emax/2, emax], yfmt: (y) => y.toFixed(1) };
    } else {
        const jmax = 0.08;
        series = [{ x: t, y: sim.jump, color: css('--s-ref'), width: 2 }];
        legend = [['Size of the jumps across the interfaces', '--s-ref']];
        axes = { xmax: T, ymin: 0, ymax: jmax, yticks: [0, jmax/2, jmax], yfmt: (y) => y.toFixed(2) };
    }
    drawChart($('chart'), chartDpr, axes, series, colors);
    $('legend').innerHTML = legend.map(([name, c, dashed]) =>
        `<span class="${dashed ? 'dashed' : ''}" style="--c: var(${c})">${name}</span>`).join('');
}

// Simulation -----------------------------------------------------------------

function newSim() {
    if (!cs) return;
    const alpha = state.flux === 'upwind' ? state.alpha : 0;
    const dt_stable = stableStep(cs.meta, alpha);
    const time_step = state.cfl*dt_stable;
    sim = createSim(cs, time_step, alpha, pulse().u);
    running = false;
    finished = false;
    blown = false;
    $('dt-readout').innerHTML = `Δt = <b>${time_step.toFixed(4)}</b> · stable up to ${dt_stable.toFixed(4)}`;
    setStatus('');
    updateButton();
    draw();
}

function setStatus(msg, warn = false) {
    $('status').textContent = msg;
    $('status').className = warn ? 'warn' : '';
}

function updateButton() {
    $('run').textContent = running ? '❚❚ Pause' : (finished || blown ? '↺ Replay' : (sim && sim.n > 0 ? '▶ Resume' : '▶ Run'));
}

function frame() {
    if (!running) return;
    const T = timeEnd();
    const N = Math.ceil(T/sim.time_step);
    // Steps for the wall time elapsed since the last frame, so that the whole
    // simulation lasts RUN_SECONDS whatever the frame rate
    const now = performance.now();
    const elapsed = Math.min(250, now - (lastFrame || now - 1000/60));
    lastFrame = now;
    const target = Math.max(1, Math.round(N*elapsed/(1000*RUN_SECONDS)));
    const budget = Math.max(FRAME_BUDGET, 0.6*elapsed);
    const p = pulse();
    let k = 0;
    while (k < target && sim.n < N && performance.now() - now < budget) {
        step(sim);
        k++;
        const e = sim.energy[sim.energy.length - 1];
        if (!Number.isFinite(e) || e > 1e3*p.e_inc) {
            blown = true;
            break;
        }
    }
    if (blown) {
        running = false;
        setStatus('The scheme blew up: the time step is above the stability limit of the leapfrog scheme.', true);
        // Keep the plots readable after the blow up
        for (const key of ['c_entry', 'c_exit', 'energy', 'jump']) {
            sim[key] = sim[key].map((v) => (Number.isFinite(v) ? v : 1e30));
        }
        sim.Hh.fill(0);
        sim.Eh.fill(0);
    } else if (sim.n >= N) {
        running = false;
        finished = true;
        const out = sim.c_exit.reduce((s, c) => s + c*c, 0)*sim.time_step;
        setStatus(`Done: ${(100*out/p.e_inc).toFixed(0)}% of the energy of the pulse got out.`);
    }
    draw();
    updateButton();
    if (running) requestAnimationFrame(frame);
}

function start() {
    if (!sim) return;
    if (finished || blown) newSim();
    running = true;
    lastFrame = 0;
    setStatus('');
    updateButton();
    requestAnimationFrame(frame);
}

async function selectCase() {
    const id = caseId();
    const token = ++loadToken;
    const wasRunning = running || !sim;
    running = false;
    let c = cache.get(id);
    if (!c) {
        setStatus('Loading…');
        try {
            c = await loadCase(`data/case_${id}.bin`);
        } catch (err) {
            setStatus('Could not load the case ' + id, true);
            return;
        }
        cache.set(id, c);
    }
    if (token !== loadToken) return;
    cs = c;
    layoutAll();
    newSim();
    if (wasRunning) start();
}

// Controls -------------------------------------------------------------------

function bindSeg(attr, key, onChange) {
    document.querySelectorAll(`[data-${attr}]`).forEach((b) => {
        b.addEventListener('click', () => {
            document.querySelectorAll(`[data-${attr}]`).forEach((o) => o.setAttribute('aria-pressed', String(o === b)));
            state[key] = b.dataset[attr];
            onChange();
        });
    });
}

function restart() {
    const wasRunning = running;
    newSim();
    if (wasRunning) start();
}

function syncOutputs() {
    $('angle-out').textContent = state.angle + '°';
    $('alpha-out').textContent = state.alpha.toFixed(2);
    $('cfl-out').textContent = state.cfl.toFixed(2);
    $('freq-out').textContent = state.freq.toFixed(2);
    $('bend-ctls').hidden = state.geo !== 'bend';
    $('straight-ctls').hidden = state.geo !== 'straight';
    $('alpha-ctl').classList.toggle('disabled', state.flux !== 'upwind');
    $('alpha').disabled = state.flux !== 'upwind';
}

bindSeg('geo', 'geo', () => { syncOutputs(); selectCase(); });
bindSeg('r', 'r_in', selectCase);
bindSeg('h', 'h', selectCase);
bindSeg('p', 'deg', selectCase);
bindSeg('flux', 'flux', () => { syncOutputs(); restart(); });
bindSeg('field', 'field', () => { updateColorbar(); draw(); });
bindSeg('chart', 'chart', draw);

$('angle').addEventListener('input', (e) => { state.angle = Number(e.target.value); syncOutputs(); selectCase(); });
$('alpha').addEventListener('input', (e) => { state.alpha = Number(e.target.value); syncOutputs(); restart(); });
$('cfl').addEventListener('input', (e) => { state.cfl = Number(e.target.value); syncOutputs(); restart(); });
$('freq').addEventListener('input', (e) => { state.freq = Number(e.target.value); syncOutputs(); restart(); });

$('run').addEventListener('click', () => {
    if (running) {
        running = false;
        updateButton();
    } else {
        start();
    }
});
$('reset').addEventListener('click', () => newSim());

$('theme').addEventListener('click', () => {
    document.documentElement.dataset.theme = isDark() ? 'light' : 'dark';
    cmaps = colormaps();
    updateColorbar();
    draw();
});
window.matchMedia('(prefers-color-scheme: dark)').addEventListener('change', () => {
    cmaps = colormaps();
    updateColorbar();
    draw();
});

let resizeTimer = null;
window.addEventListener('resize', () => {
    clearTimeout(resizeTimer);
    resizeTimer = setTimeout(() => { layoutAll(); draw(); }, 150);
});

// Start with the default case, running
syncOutputs();
updateColorbar();
selectCase();
