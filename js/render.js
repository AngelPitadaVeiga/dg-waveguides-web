// Drawing of the fields on the curved patches and of the time series, with the
// Canvas 2D API.

'use strict';

// Field ----------------------------------------------------------------------

// Raster of the geometry: for every pixel inside the guide, the triangle of
// the visualization grid that contains it and its barycentric weights. The
// vertices are numbered patch after patch, and the canvas keeps the aspect
// ratio of the geometry.
export function fieldLayout(canvas, cs, cssWidth, maxHeight) {
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    let xmin = Infinity, xmax = -Infinity, ymin = Infinity, ymax = -Infinity;
    for (const v of cs.vis) {
        for (let k = 0; k < v.xy.length; k += 2) {
            xmin = Math.min(xmin, v.xy[k]);   xmax = Math.max(xmax, v.xy[k]);
            ymin = Math.min(ymin, v.xy[k+1]); ymax = Math.max(ymax, v.xy[k+1]);
        }
    }
    const pad = 0.6;
    xmin -= pad; xmax += pad; ymin -= pad; ymax += pad;
    let cssW = cssWidth;
    let cssH = cssW*(ymax - ymin)/(xmax - xmin);
    if (cssH > maxHeight) {
        cssH = maxHeight;
        cssW = cssH*(xmax - xmin)/(ymax - ymin);
    }
    canvas.style.width  = cssW + 'px';
    canvas.style.height = cssH + 'px';
    const W = Math.round(cssW*dpr);
    const H = Math.round(cssH*dpr);
    canvas.width  = W;
    canvas.height = H;
    const scale = W/(xmax - xmin);
    const toPx = (x, y) => [(x - xmin)*scale, (ymax - y)*scale];

    // Vertices in pixels
    const nv = cs.vis.reduce((s, v) => s + v.npts[0]*v.npts[1], 0);
    const px = new Float32Array(nv), py = new Float32Array(nv);
    let base = 0;
    const bases = [];
    for (const v of cs.vis) {
        bases.push(base);
        for (let k = 0; k < v.npts[0]*v.npts[1]; k++) {
            const [a, b] = toPx(v.xy[2*k], v.xy[2*k+1]);
            px[base + k] = a;
            py[base + k] = b;
        }
        base += v.npts[0]*v.npts[1];
    }

    // Triangles of each cell of the grids, rasterized at the pixel centres
    const owner = new Int32Array(W*H).fill(-1);
    const tri = [], wts = [];
    let npix = 0;
    const pixList = [];
    const raster = (a, b, c) => {
        const x0 = Math.max(0, Math.floor(Math.min(px[a], px[b], px[c])));
        const x1 = Math.min(W-1, Math.ceil(Math.max(px[a], px[b], px[c])));
        const y0 = Math.max(0, Math.floor(Math.min(py[a], py[b], py[c])));
        const y1 = Math.min(H-1, Math.ceil(Math.max(py[a], py[b], py[c])));
        const det = (py[b] - py[c])*(px[a] - px[c]) + (px[c] - px[b])*(py[a] - py[c]);
        if (Math.abs(det) < 1e-12) {
            return;
        }
        for (let j = y0; j <= y1; j++) {
            for (let i = x0; i <= x1; i++) {
                const p = i + W*j;
                if (owner[p] >= 0) {
                    continue;
                }
                const X = i + 0.5, Y = j + 0.5;
                const l1 = ((py[b] - py[c])*(X - px[c]) + (px[c] - px[b])*(Y - py[c]))/det;
                const l2 = ((py[c] - py[a])*(X - px[c]) + (px[a] - px[c])*(Y - py[c]))/det;
                const l3 = 1 - l1 - l2;
                if (l1 >= -1e-4 && l2 >= -1e-4 && l3 >= -1e-4) {
                    owner[p] = npix++;
                    pixList.push(p);
                    tri.push(a, b, c);
                    wts.push(l1, l2, l3);
                }
            }
        }
    };
    cs.vis.forEach((v, iptc) => {
        const [mu, mv] = v.npts;
        const o = bases[iptc];
        for (let j = 0; j < mv-1; j++) {
            for (let i = 0; i < mu-1; i++) {
                const p00 = o + i + mu*j, p10 = p00 + 1, p01 = p00 + mu, p11 = p01 + 1;
                raster(p00, p10, p11);
                raster(p00, p11, p01);
            }
        }
    });

    // Outlines of the patches and labels of the ports
    const outlines = cs.vis.map((v, iptc) => {
        const [mu, mv] = v.npts;
        const o = bases[iptc];
        const pts = [];
        for (let i = 0; i < mu; i++) pts.push(o + i);
        for (let j = 0; j < mv; j++) pts.push(o + mu-1 + mu*j);
        for (let i = mu-1; i >= 0; i--) pts.push(o + i + mu*(mv-1));
        for (let j = mv-1; j >= 0; j--) pts.push(o + mu*j);
        return pts;
    });
    const portLabel = (iptc, i, sgn) => {
        const v = cs.vis[iptc];
        const [mu, mv] = v.npts;
        const o = bases[iptc];
        const jm = Math.floor(mv/2);
        const a = o + i + mu*jm, b = o + i + sgn + mu*jm;
        const dx = px[a] - px[b], dy = py[a] - py[b];
        const len = Math.hypot(dx, dy) || 1;
        return { x: px[a] + 0.22*scale*dx/len, y: py[a] + 0.22*scale*dy/len };
    };
    const last = cs.vis.length - 1;
    const ports = [portLabel(0, 0, 1), portLabel(last, cs.vis[last].npts[0]-1, -1)];

    const img = canvas.getContext('2d').createImageData(W, H);
    return {
        W, H, dpr, scale, nv, bases, px, py, img, outlines, ports,
        npix, pixList: Int32Array.from(pixList), tri: Int32Array.from(tri), wts: Float32Array.from(wts),
        values: new Float64Array(nv),
    };
}

// Color maps as tables of 256 RGB colors, interpolated between stops
export function makeColormap(stops) {
    const lut = new Uint8ClampedArray(256*3);
    for (let k = 0; k < 256; k++) {
        const s = k/255*(stops.length - 1);
        const i = Math.min(Math.floor(s), stops.length - 2);
        const f = s - i;
        for (let c = 0; c < 3; c++) {
            lut[3*k + c] = stops[i][c]*(1 - f) + stops[i+1][c]*f;
        }
    }
    return lut;
}

// Draw the field: values at the vertices, mapped from [vmin, vmax] to the colormap
export function drawField(canvas, L, lut, vmin, vmax, colors) {
    const ctx = canvas.getContext('2d');
    const data = L.img.data;
    data.fill(0);
    const { pixList, tri, wts, values } = L;
    const s = 255/(vmax - vmin);
    for (let k = 0; k < L.npix; k++) {
        const val = wts[3*k]*values[tri[3*k]] + wts[3*k+1]*values[tri[3*k+1]] + wts[3*k+2]*values[tri[3*k+2]];
        let c = Math.round((val - vmin)*s);
        c = c < 0 ? 0 : (c > 255 ? 255 : c);
        const p = 4*pixList[k];
        data[p]   = lut[3*c];
        data[p+1] = lut[3*c+1];
        data[p+2] = lut[3*c+2];
        data[p+3] = 255;
    }
    ctx.putImageData(L.img, 0, 0);

    // Patch outlines: interfaces and walls
    ctx.lineWidth = 1*L.dpr;
    ctx.strokeStyle = colors.outline;
    ctx.setLineDash([3*L.dpr, 3*L.dpr]);
    for (const pts of L.outlines) {
        ctx.beginPath();
        pts.forEach((p, k) => (k === 0 ? ctx.moveTo(L.px[p], L.py[p]) : ctx.lineTo(L.px[p], L.py[p])));
        ctx.closePath();
        ctx.stroke();
    }
    ctx.setLineDash([]);

    ctx.fillStyle = colors.ink;
    ctx.font = `600 ${11*L.dpr}px system-ui, sans-serif`;
    ctx.textAlign = 'center';
    ctx.textBaseline = 'middle';
    ctx.fillText('in', L.ports[0].x, L.ports[0].y);
    ctx.fillText('out', L.ports[1].x, L.ports[1].y);
}

// Time series ----------------------------------------------------------------

export function setupChart(canvas, cssWidth, cssHeight) {
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    canvas.style.width  = cssWidth + 'px';
    canvas.style.height = cssHeight + 'px';
    canvas.width  = Math.round(cssWidth*dpr);
    canvas.height = Math.round(cssHeight*dpr);
    return dpr;
}

// Draw series {x, y, color, dash, width, dots} on fixed axes [0, xmax] x [ymin, ymax]
export function drawChart(canvas, dpr, axes, series, colors) {
    const ctx = canvas.getContext('2d');
    const W = canvas.width, H = canvas.height;
    const m = { l: 34*dpr, r: 8*dpr, t: 8*dpr, b: 22*dpr };
    const X = (x) => m.l + (W - m.l - m.r)*x/axes.xmax;
    const Y = (y) => m.t + (H - m.t - m.b)*(axes.ymax - y)/(axes.ymax - axes.ymin);
    ctx.clearRect(0, 0, W, H);

    // Axes, zero line and ticks
    ctx.strokeStyle = colors.grid;
    ctx.lineWidth = dpr;
    ctx.beginPath();
    ctx.moveTo(m.l, m.t);
    ctx.lineTo(m.l, H - m.b);
    ctx.lineTo(W - m.r, H - m.b);
    if (axes.ymin < 0) {
        ctx.moveTo(m.l, Y(0));
        ctx.lineTo(W - m.r, Y(0));
    }
    ctx.stroke();
    ctx.fillStyle = colors.muted;
    ctx.font = `${10*dpr}px system-ui, sans-serif`;
    ctx.textAlign = 'right';
    ctx.textBaseline = 'middle';
    for (const y of axes.yticks) {
        ctx.fillText(axes.yfmt(y), m.l - 4*dpr, Y(y));
    }
    ctx.textAlign = 'center';
    ctx.textBaseline = 'top';
    const xstep = niceStep(axes.xmax/5);
    for (let x = 0; x <= axes.xmax + 1e-9; x += xstep) {
        ctx.fillText(String(Math.round(x)), X(x), H - m.b + 5*dpr);
    }
    ctx.textAlign = 'right';
    ctx.fillText('t', W - m.r, H - m.b + 5*dpr);

    // Series, clipped to the plot area
    ctx.save();
    ctx.beginPath();
    ctx.rect(m.l, m.t - 2*dpr, W - m.l - m.r, H - m.t - m.b + 4*dpr);
    ctx.clip();
    for (const s of series) {
        const n = s.y.length;
        if (n === 0) continue;
        const stride = Math.max(1, Math.floor(n/(W/dpr)));
        ctx.strokeStyle = s.color;
        ctx.fillStyle = s.color;
        ctx.lineWidth = (s.width || 1.5)*dpr;
        ctx.setLineDash(s.dash ? s.dash.map((d) => d*dpr) : []);
        if (s.dots) {
            const every = Math.max(1, Math.round(n/(s.dots*axes.xmax/s.x[n-1])));
            for (let k = 0; k < n; k += every) {
                const yy = Math.max(axes.ymin - 1, Math.min(axes.ymax + 1, s.y[k]));
                ctx.beginPath();
                ctx.arc(X(s.x[k]), Y(yy), 1.8*dpr, 0, 2*Math.PI);
                ctx.fill();
            }
        } else {
            ctx.beginPath();
            for (let k = 0; k < n; k += stride) {
                const yy = Math.max(axes.ymin - 1, Math.min(axes.ymax + 1, s.y[k]));
                if (k === 0) ctx.moveTo(X(s.x[k]), Y(yy));
                else ctx.lineTo(X(s.x[k]), Y(yy));
            }
            ctx.stroke();
        }
    }
    ctx.restore();
    ctx.setLineDash([]);
}

export function niceStep(x) {
    const p = Math.pow(10, Math.floor(Math.log10(x)));
    const f = x/p;
    return (f < 1.5 ? 1 : f < 3.5 ? 2 : f < 7.5 ? 5 : 10)*p;
}
