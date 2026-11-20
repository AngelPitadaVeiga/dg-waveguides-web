// Leapfrog DG scheme with the varstar discretization of the Hodge operators
// for 2D waveguides: the time loop of solver_waveguide_transient_mp_2D_varstar
// (matlab/solvers), with the matrices of each case assembled in MATLAB and
// written by write_web_case (matlab/utils).
//
// E is a primal 1-form, H a dual 0-form, D a dual 1-form and B a primal 2-form.
// E and D are at integer times, H and B are staggered by half a time step.

'use strict';

// Reading of a case ----------------------------------------------------------

// Parse the binary file of a case: uint32 length of the JSON header, header,
// and arrays aligned to 8 bytes, little endian
export function parseCase(buffer) {
    const view   = new DataView(buffer);
    const hlen   = view.getUint32(0, true);
    const header = JSON.parse(new TextDecoder().decode(new Uint8Array(buffer, 4, hlen)));
    const start  = 4 + hlen;

    const arrays = {};
    for (const a of header.arrays) {
        const ctor = { int32: Int32Array, float32: Float32Array, float64: Float64Array }[a.type];
        arrays[a.name] = new ctor(buffer, start + a.offset, a.length);
    }

    const cs = { meta: header.meta, nE: header.nE, nH: header.nH, nD: header.nD, nB: header.nB };

    // Sparse matrices in CSR format
    for (const name of Object.keys(header.sparse)) {
        const s = header.sparse[name];
        cs[name] = {
            nrows:  s.nrows,
            ncols:  s.ncols,
            rowptr: arrays[name + '.rowptr'],
            col:    arrays[name + '.col'],
            val:    arrays[name + '.val'],
        };
    }
    cs.b       = arrays['b'];
    cs.g_entry = arrays['g_entry'];
    cs.g_exit  = arrays['g_exit'];
    cs.int_dofs_Xh1_primal = arrays['int_dofs_Xh1_primal'];

    // Tensor product Hodge matrices
    for (const name of Object.keys(header.hodge)) {
        cs[name] = hodgeSetup(header.hodge[name], arrays[name]);
    }

    // Visualization data of each patch
    cs.vis = toArray(header.vis).map((v, iptc) => {
        const pre = 'vis' + iptc + '.';
        const out = { npts: v.npts, xy: arrays[pre + 'xy'], jac_inv_t: arrays[pre + 'jac_inv_t'] };
        for (const f of ['H', 'E1', 'E2']) {
            out[f] = { offset: v[f].offset, n: v[f].n, Bu: arrays[pre + f + '.Bu'], Bv: arrays[pre + f + '.Bv'] };
        }
        return out;
    });
    cs.nE_full = cs.vis.reduce((s, v) => s + v.E1.n[0]*v.E1.n[1] + v.E2.n[0]*v.E2.n[1], 0);

    return cs;
}

export async function loadCase(url) {
    const response = await fetch(url);
    if (!response.ok) {
        throw new Error('loadCase: ' + url + ' ' + response.status);
    }
    return parseCase(await response.arrayBuffer());
}

function toArray(x) {
    return Array.isArray(x) ? x : [x];
}

// Sparse and dense linear algebra --------------------------------------------

// y = A*x (or y += s*A*x with add = true)
export function csrMul(A, x, y, s = 1, add = false) {
    const { nrows, rowptr, col, val } = A;
    for (let i = 0; i < nrows; i++) {
        let sum = 0;
        for (let k = rowptr[i]; k < rowptr[i+1]; k++) {
            sum += val[k]*x[col[k]];
        }
        y[i] = add ? y[i] + s*sum : s*sum;
    }
    return y;
}

export function dot(x, y) {
    let s = 0;
    for (let i = 0; i < x.length; i++) {
        s += x[i]*y[i];
    }
    return s;
}

// LU factorization with partial pivoting of a dense matrix stored by columns
function luFactor(K, n) {
    const A   = Float64Array.from(K);
    const piv = new Int32Array(n);
    for (let k = 0; k < n; k++) {
        let p = k;
        let amax = Math.abs(A[k + n*k]);
        for (let i = k+1; i < n; i++) {
            const a = Math.abs(A[i + n*k]);
            if (a > amax) {
                amax = a;
                p = i;
            }
        }
        piv[k] = p;
        if (p !== k) {
            for (let j = 0; j < n; j++) {
                const t = A[k + n*j];
                A[k + n*j] = A[p + n*j];
                A[p + n*j] = t;
            }
        }
        const akk = A[k + n*k];
        for (let i = k+1; i < n; i++) {
            A[i + n*k] /= akk;
        }
        for (let j = k+1; j < n; j++) {
            const akj = A[k + n*j];
            if (akj !== 0) {
                for (let i = k+1; i < n; i++) {
                    A[i + n*j] -= A[i + n*k]*akj;
                }
            }
        }
    }
    return { n, A, piv };
}

// Solve K x = b in place, with the LU factorization of K
function luSolve(lu, x) {
    const { n, A, piv } = lu;
    for (let k = 0; k < n; k++) {
        const p = piv[k];
        if (p !== k) {
            const t = x[k];
            x[k] = x[p];
            x[p] = t;
        }
    }
    for (let i = 1; i < n; i++) {
        let s = x[i];
        for (let j = 0; j < i; j++) {
            s -= A[i + n*j]*x[j];
        }
        x[i] = s;
    }
    for (let i = n-1; i >= 0; i--) {
        let s = x[i];
        for (let j = i+1; j < n; j++) {
            s -= A[i + n*j]*x[j];
        }
        x[i] = s/A[i + n*i];
    }
}

// x = K b in place, with K dense by columns
function denseApply(K, n, x, tmp) {
    for (let i = 0; i < n; i++) {
        let s = 0;
        for (let j = 0; j < n; j++) {
            s += K[i + n*j]*x[j];
        }
        tmp[i] = s;
    }
    for (let i = 0; i < n; i++) {
        x[i] = tmp[i];
    }
}

// Tensor product Hodge matrices ----------------------------------------------

// Blocks of the Hodge matrix, one per patch and component, with the univariate
// matrices of both directions and their LU factorizations
function hodgeSetup(info, vals) {
    const ncomp = toArray(info.ncomp);
    const sizes = toArray(info.sizes);
    const blocks = [];
    let iK = 0;
    let pos = 0;
    let offset = 0;
    for (let iptc = 0; iptc < ncomp.length; iptc++) {
        for (let icomp = 0; icomp < ncomp[iptc]; icomp++) {
            const n = [], K = [], lu = [];
            for (let idim = 0; idim < 2; idim++) {
                const m = sizes[iK++];
                const Kd = vals.subarray(pos, pos + m*m);
                pos += m*m;
                n.push(m);
                K.push(Kd);
                lu.push(luFactor(Kd, m));
            }
            blocks.push({ offset, n, K, lu });
            offset += n[0]*n[1];
        }
    }
    const nmax = Math.max(...sizes);
    return { blocks, size: offset, tmp: new Float64Array(nmax), tmp2: new Float64Array(nmax) };
}

// x = K^{-1} b (inverse = true) or x = K b, block by block, with the univariate
// matrices applied along their direction of the tensor (the first direction
// runs fastest)
export function hodge(H, b, x, inverse) {
    if (x !== b) {
        x.set(b);
    }
    const { tmp, tmp2 } = H;
    for (const blk of H.blocks) {
        const [n1, n2] = blk.n;
        const o = blk.offset;
        // First direction: contiguous columns
        for (let j = 0; j < n2; j++) {
            const v = x.subarray(o + n1*j, o + n1*(j+1));
            if (inverse) {
                luSolve(blk.lu[0], v);
            } else {
                denseApply(blk.K[0], n1, v, tmp2);
            }
        }
        // Second direction: rows with stride n1
        const v = tmp.subarray(0, n2);
        for (let i = 0; i < n1; i++) {
            for (let j = 0; j < n2; j++) {
                v[j] = x[o + i + n1*j];
            }
            if (inverse) {
                luSolve(blk.lu[1], v);
            } else {
                denseApply(blk.K[1], n2, v, tmp2);
            }
            for (let j = 0; j < n2; j++) {
                x[o + i + n1*j] = v[j];
            }
        }
    }
    return x;
}

// Time loop ------------------------------------------------------------------

// Simulation at rest for a case, with the time step, the weight of the upwind
// penalties (0 for the centered flux) and the amplitude u(t) of the incident mode
export function createSim(cs, time_step, upw_alpha, u_signal) {
    const sim = {
        cs, time_step, upw_alpha, u_signal,
        n: 0,
        Dh: new Float64Array(cs.nD),
        Bh: new Float64Array(cs.nB),
        Eh: new Float64Array(cs.nE),
        Hh: new Float64Array(cs.nH),
        // Work vectors
        rD:  new Float64Array(cs.nE),
        rB:  new Float64Array(cs.nH),
        tD:  new Float64Array(cs.nD),
        tE:  new Float64Array(cs.nE),
        tB:  new Float64Array(cs.nB),
        tH:  new Float64Array(cs.nH),
        Hn:  new Float64Array(cs.nH),
        // Histories: time, amplitudes on the ports, energy and interface jumps
        t:       [0],
        c_entry: [0],
        c_exit:  [0],
        energy:  [0],
        jump:    [0],
    };
    return sim;
}

// One step of the leapfrog scheme, as in the time loop of the MATLAB solver
export function step(sim) {
    const { cs, time_step: dt, upw_alpha: alpha } = sim;
    const { Dh, Bh, Eh, Hh, rD, rB, tD, tE, tB, tH, Hn } = sim;
    const n = sim.n + 1;

    // rhs_D = -(AH*H + (BE + BE_ports)*E - src)
    const u = sim.u_signal((n - 0.5)*dt);
    csrMul(cs.AH, Hh, rD, -1);
    csrMul(cs.BE_ports, Eh, rD, -1, true);
    if (alpha !== 0) {
        csrMul(cs.BE, Eh, rD, -alpha, true);
    }
    for (let i = 0; i < cs.nE; i++) {
        rD[i] += u*cs.b[i];
    }

    // D = D + dt*(D0_dual*H + K1_dual \ rhs_D),  E = K1_primal \ (M1_dual*D)
    hodge(cs.K1_dual, rD, rD, true);
    csrMul(cs.D0_dual, Hh, tD);
    for (let i = 0; i < cs.nD; i++) {
        Dh[i] += dt*(tD[i] + rD[i]);
    }
    csrMul(cs.M1_dual, Dh, tE);
    hodge(cs.K1_primal, tE, Eh, true);

    // rhs_B = AE*E - BH*H,  B = B + dt*(K2_primal \ rhs_B - D1_primal*E)
    csrMul(cs.AE, Eh, rB);
    if (alpha !== 0) {
        csrMul(cs.BH, Hh, rB, -alpha, true);
    }
    hodge(cs.K2_primal, rB, rB, true);
    csrMul(cs.D1_primal, Eh, tB);
    for (let i = 0; i < cs.nB; i++) {
        Bh[i] += dt*(rB[i] - tB[i]);
    }

    // H = K0_dual \ (M2_primal*B)
    csrMul(cs.M2_primal, Bh, tH);
    hodge(cs.K0_dual, tH, Hn, true);

    // Energy, with H at the previous half step, and amplitudes on the ports
    hodge(cs.K1_dual, Dh, tE, false);
    const eE = dot(Eh, tE);
    hodge(cs.K2_primal, Bh, tH, false);
    const eH = dot(Hh, tH);

    // Jumps of the fields across the interfaces, (E'*G_E*E + H'*G_H*H)^(1/2),
    // with BE = G_E/2 and BH = G_H/2 the upwind penalties for upw_alpha = 1
    csrMul(cs.BE, Eh, tE);
    csrMul(cs.BH, Hn, tH);
    const jump = Math.sqrt(Math.max(0, 2*(dot(Eh, tE) + dot(Hn, tH))));

    Hh.set(Hn);
    sim.n = n;
    sim.t.push(n*dt);
    sim.c_entry.push(dot(cs.g_entry, Eh));
    sim.c_exit.push(dot(cs.g_exit, Eh));
    sim.energy.push(0.5*(eE + eH));
    sim.jump.push(jump);
}

// Largest stable time step for a weight of the upwind penalties, interpolated
// in the table computed in MATLAB (max_time_step_varstar)
export function stableStep(meta, alpha) {
    const a  = toArray(meta.upw_alpha);
    const dt = toArray(meta.dt_max);
    if (alpha <= a[0]) {
        return dt[0];
    }
    for (let k = 1; k < a.length; k++) {
        if (alpha <= a[k]) {
            const s = (alpha - a[k-1])/(a[k] - a[k-1]);
            return (1 - s)*dt[k-1] + s*dt[k];
        }
    }
    return dt[dt.length - 1];
}

// Fields on the visualization grid ------------------------------------------

// Values of H, or of |E|, at the points of the grid of each patch
export function evalFields(cs, sim, field, out) {
    let E_full = null;
    if (field === 'E') {
        E_full = sim.E_full || (sim.E_full = new Float64Array(cs.nE_full));
        const idx = cs.int_dofs_Xh1_primal;
        for (let i = 0; i < idx.length; i++) {
            E_full[idx[i]] = sim.Eh[i];
        }
    }
    cs.vis.forEach((v, iptc) => {
        const [mu, mv] = v.npts;
        const res = out[iptc];
        if (field === 'H') {
            tensorEval(v.H, sim.Hh, mu, mv, res, false);
        } else {
            const e1 = v.e1 || (v.e1 = new Float64Array(mu*mv));
            const e2 = v.e2 || (v.e2 = new Float64Array(mu*mv));
            tensorEval(v.E1, E_full, mu, mv, e1, false);
            tensorEval(v.E2, E_full, mu, mv, e2, false);
            const J = v.jac_inv_t;
            for (let k = 0; k < mu*mv; k++) {
                const ex = J[4*k]*e1[k] + J[4*k+2]*e2[k];
                const ey = J[4*k+1]*e1[k] + J[4*k+3]*e2[k];
                res[k] = Math.sqrt(ex*ex + ey*ey);
            }
        }
    });
}

// res(i, j) = sum_a sum_b Bu(i, a) C(a, b) Bv(j, b), with C the coefficients of
// the patch (first direction fastest) and the result by columns (i fastest)
function tensorEval(sp, coefs, mu, mv, res) {
    const [nu, nv] = sp.n;
    const { Bu, Bv, offset } = sp;
    const T = sp.T || (sp.T = new Float64Array(mu*nv));
    for (let b = 0; b < nv; b++) {
        for (let i = 0; i < mu; i++) {
            let s = 0;
            for (let a = 0; a < nu; a++) {
                s += Bu[i + mu*a]*coefs[offset + a + nu*b];
            }
            T[i + mu*b] = s;
        }
    }
    for (let j = 0; j < mv; j++) {
        for (let i = 0; i < mu; i++) {
            let s = 0;
            for (let b = 0; b < nv; b++) {
                s += T[i + mu*b]*Bv[j + mv*b];
            }
            res[i + mu*j] = s;
        }
    }
}
