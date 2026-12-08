// User interface: choice of the case and of the parameters, animation of the
// time loop and drawing of the results and of the patches and the mesh.

'use strict';

import { loadCase, createSim, step, stableStep, evalFields } from './varstar2d.js';
import { fieldLayout, makeColormap, drawField, drawGeometry, setupChart, drawChart } from './render.js';

const $ = (id) => document.getElementById(id);

// Parameters of the page
const state = {
    geo: 'bend', angle: 90, r_in: '1', h: '4', deg: '3', iris: 'off', iris_d: 0.4, iris_t: '02', scheme: 'li',
    wave: 'pulse', freq: 0.5, field: 'H',
    flux: 'upwind', alpha: 1, cfl: 0.9, chart: 'ports', mesh: 'patches',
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

// Incident wave and duration of the simulation -------------------------------

// Modulated gaussian pulse, or continuous wave switched on by a ramp of four
// periods, of angular frequency omega; e_inc = int u^2 dt is the energy that
// enters the guide (unit admittance and width), and T the final time
function incident() {
    const omega = state.freq*Math.PI;
    const len = cs ? cs.meta.len_axis : 8;
    let u, T;
    if (state.wave === 'pulse') {
        const sigma = 8/omega;
        const t0 = 3*sigma;
        u = (t) => Math.sin(omega*(t - t0))*Math.exp(-(((t - t0)/sigma)**2));
        T = 2*t0 + len + 6;
    } else {
        const Tr = 8*Math.PI/omega;
        u = (t) => Math.sin(0.5*Math.PI*Math.min(t/Tr, 1))**2*Math.sin(omega*t);
        T = Tr + 2*len + 10;
    }
    let e_inc = 0;
    const n = 4000;
    for (let k = 0; k < n; k++) {
        e_inc += u((k + 0.5)*T/n)**2*T/n;
    }
    return { omega, u, T, e_inc };
}

// With one or two irises, the bends have angles 90 and 180 and the inner
// radius 1, and the straight guide h = 1/4 and p = 3
function caseId() {
    const angle = state.geo === 'straight' ? 0 : state.angle;
    if (state.iris !== 'off') {
        const n = state.iris === 'one' ? 1 : 2;
        const d = String(Math.round(100*state.iris_d)).padStart(2, '0');
        return `a${String(angle).padStart(3, '0')}_r1_h4_p3_n${n}_t${state.iris_t}_d${d}`;
    }
    if (state.geo === 'straight') {
        return `a000_r1_h${state.h}_p${state.deg}`;
    }
    return `a${String(angle).padStart(3, '0')}_r${state.r_in}_h4_p3`;
}

// Colors ---------------------------------------------------------------------

function css(name) {
    return getComputedStyle(document.documentElement).getPropertyValue(name).trim();
}

function colors() {
    return { ink: css('--ink'), grid: css('--line'), muted: css('--muted'), accent: css('--s-ref') };
}

function isDark() {
    const t = document.documentElement.dataset.theme;
    return t ? t === 'dark' : window.matchMedia('(prefers-color-scheme: dark)').matches;
}

// Colour maps in the palette of the group: diverging for H, from blue to the
// garnet of the accent, and sequential in garnet for |E|
function colormaps() {
    const dark = isDark();
    const mid = dark ? [31, 33, 39] : [251, 248, 246];
    return {
        H: makeColormap([[33, 102, 172], [103, 169, 207], mid, [214, 96, 77], dark ? [255, 122, 112] : [143, 0, 0]]),
        E: makeColormap(dark ? [mid, [107, 36, 34], [224, 87, 79], [255, 208, 204]]
                             : [mid, [232, 180, 176], [192, 57, 43], [143, 0, 0]]),
    };
}
let cmaps = colormaps();

function updateColorbar() {
    const dark = isDark();
    const mid = dark ? '#1f2127' : '#fbf8f6';
    const stops = state.field === 'H'
        ? ['#2166ac', '#67a9cf', mid, '#d6604d', dark ? '#ff7a70' : '#8f0000']
        : (dark ? [mid, '#6b2422', '#e0574f', '#ffd0cc'] : [mid, '#e8b4b0', '#c0392b', '#8f0000']);
    $('cb-bar').style.background = `linear-gradient(90deg, ${stops.join(', ')})`;
    $('cb-min').textContent = state.field === 'H' ? '−1' : '0';
    $('cb-max').textContent = state.field === 'H' ? 'Hz  1' : '|E|  1';
}

// Drawing --------------------------------------------------------------------

function cardWidth(id) {
    // Width of the card, or of the window if the page is not laid out yet
    const fallback = Math.max(240, Math.min(window.innerWidth || 375, 720) - 66);
    return $(id).parentElement.clientWidth || fallback;
}

function layoutAll() {
    if (!cs) return;
    const w = cardWidth('field');
    const hmax = 0.5*(window.innerHeight || 800);
    layout = fieldLayout($('field'), cs, w, Math.min(hmax, 1.05*w));
    chartDpr = setupChart($('chart'), cardWidth('chart'), 170);
    drawPatches();
}

// Patches and mesh of the case, apart from the field, and for the iris a zoom
// on the lower edge of the window
function drawPatches() {
    if (!cs) return;
    const w = cardWidth('geo');
    const L = fieldLayout($('geo'), cs, w, Math.min(0.5*(window.innerHeight || 800), 1.05*w), null, false);
    const mesh = state.mesh === 'mesh';
    drawGeometry($('geo'), L, cs, colors(), mesh);
    const metal = cs.meta.metal;
    $('zoom-box').hidden = !metal;
    if (metal) {
        const xc = 0.5*(metal[0][0] + metal[0][2]);
        const s = metal[0][3];
        const r = 0.12;
        const Lz = fieldLayout($('zoom'), cs, Math.min(w, 260), 260, [xc - r, xc + r, s - r, s + r], false);
        drawGeometry($('zoom'), Lz, cs, colors(), mesh, false);
        $('zoom-caption').textContent = `Around the lower edge of the window, ${Math.round(Lz.scale/L.scale)} times larger: `
            + `the plates are ${cs.meta.iris_t} thick.`;
    }
}

function draw() {
    if (!cs || !sim) return;
    const col = colors();

    // Field
    const views = [];
    cs.vis.forEach((v, iptc) => views.push(layout.values.subarray(layout.bases[iptc], layout.bases[iptc] + v.npts[0]*v.npts[1])));
    evalFields(cs, sim, state.field, views);
    const [vmin, vmax] = state.field === 'H' ? [-1, 1] : [0, 1];
    drawField($('field'), layout, cmaps[state.field], vmin, vmax, col);

    const inc = incident();
    const T = inc.T;
    $('t-readout').innerHTML = `t = <b>${(sim.n*sim.time_step).toFixed(1)}</b> / ${T.toFixed(1)}`;

    // Chart
    const t = sim.t;
    let series, axes, legend;
    if (state.chart === 'ports') {
        const tt = [], ui = [];
        for (let k = 0; k <= 600; k++) {
            tt.push(T*k/600);
            ui.push(inc.u(T*k/600));
        }
        // The reflection of the bends is small, magnified ×10
        const scale = state.iris === 'off' ? 10 : 1;
        const refl = sim.c_entry.map((c, k) => scale*(c - inc.u(t[k])));
        series = [
            { x: tt, y: ui, color: css('--s-inc'), width: 1.5 },
            { x: t, y: refl, color: css('--s-ref'), width: 2 },
        ];
        legend = [['Incident', '--s-inc'], [scale === 1 ? 'Reflected' : 'Reflected ×10', '--s-ref']];
        if (state.geo === 'straight') {
            const ex = tt.map((x) => inc.u(x - cs.meta.len_axis));
            series.push({ x: tt, y: ex, color: css('--s-ex'), width: 1.2, dash: [4, 3] });
            series.push({ x: t, y: sim.c_exit, color: css('--s-out'), dots: 140 });
            legend.push(['Transmitted, exact', '--s-ex', true], ['Transmitted, numerical', '--s-out']);
        } else {
            series.push({ x: t, y: sim.c_exit, color: css('--s-out'), width: 2 });
            legend.push(['Transmitted', '--s-out']);
        }
        axes = { xmax: T, ymin: -1.1, ymax: 1.1, yticks: [-1, 0, 1], yfmt: (y) => String(y) };
    } else {
        // At most the energy of the pulse, or of a wave of unit amplitude along the guide
        const emax = 1.15*(state.wave === 'pulse' ? inc.e_inc : cs.meta.len_axis);
        series = [{ x: t, y: sim.energy, color: css('--s-out'), width: 2 }];
        legend = [['Discrete energy in the guide', '--s-out']];
        axes = { xmax: T, ymin: 0, ymax: emax, yticks: [0, emax/2, emax], yfmt: (y) => y.toFixed(1) };
    }
    drawChart($('chart'), chartDpr, axes, series, col);
    $('legend').innerHTML = legend.map(([name, c, dashed]) =>
        `<span class="${dashed ? 'dashed' : ''}" style="--c: var(${c})">${name}</span>`).join('');
}

// Simulation -----------------------------------------------------------------

function scheme() {
    return state.iris === 'off' ? 'leapfrog' : state.scheme;
}

function newSim() {
    if (!cs) return;
    const alpha = state.flux === 'upwind' ? state.alpha : 0;
    const dt_stable = stableStep(cs.meta, alpha, scheme());
    const time_step = state.cfl*dt_stable;
    const inc = incident();
    sim = createSim(cs, time_step, alpha, inc.u, scheme());
    running = false;
    finished = false;
    blown = false;
    const nsteps = Math.ceil(inc.T/time_step);
    $('dt-readout').innerHTML = `Δt = <b>${time_step.toFixed(4)}</b> · stable up to ${dt_stable.toFixed(4)} · ${nsteps} steps`;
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

// Message at the end: the energy that got out with the pulse, or the power
// transmitted and reflected in the last two periods of the continuous wave
function summary(inc) {
    let msg;
    if (state.wave === 'pulse') {
        const out = sim.c_exit.reduce((s, c) => s + c*c, 0)*sim.time_step;
        msg = `Done: ${(100*out/inc.e_inc).toFixed(0)}% of the energy of the pulse got out.`;
    } else {
        const n0 = Math.max(0, sim.t.length - Math.round(4*Math.PI/(inc.omega*sim.time_step)));
        let pu = 0, pr = 0, po = 0;
        for (let k = n0; k < sim.t.length; k++) {
            const u = inc.u(sim.t[k]);
            pu += u*u;
            pr += (sim.c_entry[k] - u)**2;
            po += sim.c_exit[k]**2;
        }
        msg = `Done: ${(100*po/pu).toFixed(0)}% of the power gets through and ${(100*pr/pu).toFixed(0)}% is reflected.`;
    }
    if (sim.li) {
        msg += ` The implicit patches took ${(sim.iter_cg/sim.n).toFixed(1)} conjugate gradient iterations per step.`;
    }
    return msg;
}

function frame() {
    if (!running) return;
    const inc = incident();
    const N = Math.ceil(inc.T/sim.time_step);
    // Steps for the wall time elapsed since the last frame, so that the whole
    // simulation lasts RUN_SECONDS whatever the frame rate
    const now = performance.now();
    const elapsed = Math.min(250, now - (lastFrame || now - 1000/60));
    lastFrame = now;
    const target = Math.max(1, Math.round(N*elapsed/(1000*RUN_SECONDS)));
    const budget = Math.max(FRAME_BUDGET, 0.6*elapsed);
    let k = 0;
    while (k < target && sim.n < N && performance.now() - now < budget) {
        step(sim);
        k++;
        const e = sim.energy[sim.energy.length - 1];
        if (!Number.isFinite(e) || e > 1e3*inc.e_inc) {
            blown = true;
            break;
        }
    }
    if (blown) {
        running = false;
        setStatus('The scheme blew up: the time step is above its stability limit.', true);
        // Keep the plots readable after the blow up
        for (const key of ['c_entry', 'c_exit', 'energy']) {
            sim[key] = sim[key].map((v) => (Number.isFinite(v) ? v : 1e30));
        }
        sim.Hh.fill(0);
        sim.Eh.fill(0);
    } else if (sim.n >= N) {
        running = false;
        finished = true;
        setStatus(summary(inc));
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
    $('iris-out').textContent = state.iris_d.toFixed(1);
    $('alpha-out').textContent = state.alpha.toFixed(2);
    $('cfl-out').textContent = state.cfl.toFixed(2);
    $('freq-out').textContent = state.freq.toFixed(2);
    const iris = state.iris !== 'off';
    $('bend-ctls').hidden = state.geo !== 'bend';
    $('iris-ctls').hidden = !iris;
    $('straight-ctls').hidden = state.geo !== 'straight' || iris;
    $('scheme-ctl').hidden = !iris;
    $('mesh-fixed').hidden = state.geo === 'straight' && !iris;
    $('mesh-fixed').innerHTML = iris
        ? 'Element size h = 1/4 along the feeds and 1/8 across, refined around the irises, and degree p = 3.'
        : 'Element size h = 1/4 and degree p = 3 (choose them in the straight guide without iris).';
    // With the irises: angles 90 and 180 and the inner radius 1
    $('angle').min  = iris ? 90 : 10;
    $('angle').step = iris ? 90 : 10;
    $('radius-ctl').classList.toggle('disabled', iris);
    $('radius-ctl').querySelectorAll('button').forEach((b) => { b.disabled = iris; });
    $('radius-hint').hidden = !iris;
    $('alpha-ctl').classList.toggle('disabled', state.flux !== 'upwind');
    $('alpha').disabled = state.flux !== 'upwind';
}

// The irises need the angles 90 or 180 and the inner radius 1
function irisAngle() {
    if (state.iris !== 'off') {
        state.angle = Math.max(90, 90*Math.round(state.angle/90));
        $('angle').value = state.angle;
    }
}

bindSeg('geo', 'geo', () => { syncOutputs(); selectCase(); });
bindSeg('iris', 'iris', () => { syncOutputs(); irisAngle(); syncOutputs(); selectCase(); });
bindSeg('thick', 'iris_t', selectCase);
bindSeg('r', 'r_in', selectCase);
bindSeg('h', 'h', selectCase);
bindSeg('p', 'deg', selectCase);
bindSeg('scheme', 'scheme', restart);
bindSeg('wave', 'wave', restart);
bindSeg('flux', 'flux', () => { syncOutputs(); restart(); });
bindSeg('field', 'field', () => { updateColorbar(); draw(); });
bindSeg('chart', 'chart', draw);
bindSeg('mesh', 'mesh', drawPatches);

$('angle').addEventListener('input', (e) => { state.angle = Number(e.target.value); syncOutputs(); selectCase(); });
$('iris-d').addEventListener('input', (e) => { state.iris_d = Number(e.target.value); syncOutputs(); selectCase(); });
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

function retheme() {
    cmaps = colormaps();
    updateColorbar();
    draw();
    drawPatches();
}
$('theme').addEventListener('click', () => {
    document.documentElement.dataset.theme = isDark() ? 'light' : 'dark';
    retheme();
});
window.matchMedia('(prefers-color-scheme: dark)').addEventListener('change', retheme);

let resizeTimer = null;
window.addEventListener('resize', () => {
    clearTimeout(resizeTimer);
    resizeTimer = setTimeout(() => { layoutAll(); draw(); }, 150);
});

// Start with the default case, running
syncOutputs();
updateColorbar();
selectCase();
