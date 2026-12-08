// Drawing of the fields on the curved patches, of the patches and the mesh, and
// of the time series, with the Canvas 2D API.

'use strict';

const toArray = (x) => (x === undefined || x === null ? [] : (Array.isArray(x) ? x : [x]));

// Colors of the patches, drawn with transparency
const PATCH_COLORS = ['#4e79a7', '#f28e2b', '#59a14f', '#e15759', '#76b7b2', '#edc948', '#b07aa1', '#ff9da7'];

// Points per element and direction of the visualization grids (n_pts_elem of
// main_web_cases and main_web_iris_cases): the lines of the mesh are every
// N_PTS_ELEM points of the grid
const N_PTS_ELEM = 4;

// Field ----------------------------------------------------------------------

// Raster of the geometry: for every pixel inside the guide, the triangle of
// the visualization grid that contains it and its barycentric weights. The
// vertices are numbered patch after patch, and the canvas keeps the aspect
// ratio of the geometry, or of the window view = [xmin, xmax, ymin, ymax]. With
// withRaster = false, only the vertices in pixels, the outlines and the labels.
export function fieldLayout(canvas, cs, cssWidth, maxHeight, view = null, withRaster = true) {
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    let xmin = Infinity, xmax = -Infinity, ymin = Infinity, ymax = -Infinity;
    if (view) {
        [xmin, xmax, ymin, ymax] = view;
    } else {
        for (const v of cs.vis) {
            for (let k = 0; k < v.xy.length; k += 2) {
                xmin = Math.min(xmin, v.xy[k]);   xmax = Math.max(xmax, v.xy[k]);
                ymin = Math.min(ymin, v.xy[k+1]); ymax = Math.max(ymax, v.xy[k+1]);
            }
        }
        const pad = 0.6;
        xmin -= pad; xmax += pad; ymin -= pad; ymax += pad;
    }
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
        for (let j = 0; withRaster && j < mv-1; j++) {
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

    // Walls of the guide: the sides of the patches that are neither on another
    // patch (their midpoint lies on another side) nor a port (the side i = 0 of
    // the first patch and the side i = mu-1 of the last one)
    const sides = cs.vis.map((v, iptc) => {
        const [mu, mv] = v.npts;
        const o = bases[iptc];
        const range = (n, f) => Array.from({ length: n }, (_, k) => f(k));
        return [
            range(mu, (i) => o + i),
            range(mv, (j) => o + mu-1 + mu*j),
            range(mu, (i) => o + i + mu*(mv-1)),
            range(mv, (j) => o + mu*j),
        ];
    });
    const distToPolyline = (x, y, pts) => {
        let d = Infinity;
        for (let k = 0; k + 1 < pts.length; k++) {
            const ax = px[pts[k]], ay = py[pts[k]], bx = px[pts[k+1]], by = py[pts[k+1]];
            const ex = bx - ax, ey = by - ay;
            const t = Math.max(0, Math.min(1, ((x - ax)*ex + (y - ay)*ey)/(ex*ex + ey*ey || 1)));
            d = Math.min(d, Math.hypot(ax + t*ex - x, ay + t*ey - y));
        }
        return d;
    };
    const lastPatch = cs.vis.length - 1;
    const walls = [];
    sides.forEach((ss, iptc) => {
        ss.forEach((pts, iside) => {
            if ((iptc === 0 && iside === 3) || (iptc === lastPatch && iside === 1)) return;
            const m = pts[Math.floor(pts.length/2)];
            const shared = sides.some((tt, jptc) => jptc !== iptc && tt.some((q) => distToPolyline(px[m], py[m], q) < 0.5*dpr));
            if (!shared) walls.push(pts);
        });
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
    let ports = [portLabel(0, 0, 1), portLabel(last, cs.vis[last].npts[0]-1, -1)];
    if (cs.meta.ports_xy) {
        // Centre of each port and outer normal
        ports = cs.meta.ports_xy.map(([x, y, nx, ny]) => {
            const [a, b] = toPx(x, y);
            return { x: a + 4*dpr*nx, y: b - 4*dpr*ny, align: nx < 0 ? 'right' : (nx > 0 ? 'left' : 'center') };
        });
    }

    // Labels of the patches at the centre of their outline, the implicit
    // patches of the locally implicit scheme (zero based) and the metal plates
    const labels = outlines.map((pts) => {
        let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
        for (const p of pts) {
            x0 = Math.min(x0, px[p]); x1 = Math.max(x1, px[p]);
            y0 = Math.min(y0, py[p]); y1 = Math.max(y1, py[p]);
        }
        return { x: 0.5*(x0 + x1), y: 0.5*(y0 + y1), w: x1 - x0, h: y1 - y0 };
    });
    const implicit = toArray(cs.meta.implicit).map((p) => p - 1);
    const metal = toArray(cs.meta.metal).filter((r) => Array.isArray(r)).map(([x0, y0, x1, y1]) => {
        const [a0, b0] = toPx(x0, y1);
        const [a1, b1] = toPx(x1, y0);
        return { x0: a0, y0: b0, x1: a1, y1: b1 };
    });

    const img = withRaster ? canvas.getContext('2d').createImageData(W, H) : null;
    return {
        W, H, dpr, scale, nv, bases, px, py, img, outlines, walls, ports, labels, implicit, metal,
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
    drawWalls(ctx, L, colors);
    drawMetal(ctx, L, colors);
    drawPorts(ctx, L, colors);
}

// Metal walls of the guide, as thick lines
function drawWalls(ctx, L, colors) {
    ctx.strokeStyle = colors.ink;
    ctx.lineWidth = 3*L.dpr;
    ctx.lineCap = 'round';
    ctx.lineJoin = 'round';
    for (const pts of L.walls) {
        ctx.beginPath();
        pts.forEach((p, k) => (k === 0 ? ctx.moveTo(L.px[p], L.py[p]) : ctx.lineTo(L.px[p], L.py[p])));
        ctx.stroke();
    }
}

// Metal plates of the iris, at least 3 pixels wide
function drawMetal(ctx, L, colors) {
    ctx.fillStyle = colors.ink;
    for (const r of L.metal) {
        const w = Math.max(r.x1 - r.x0, 3*L.dpr);
        const xc = 0.5*(r.x0 + r.x1);
        ctx.fillRect(xc - 0.5*w, r.y0, w, r.y1 - r.y0);
    }
}

// Labels of the ports
function drawPorts(ctx, L, colors) {
    ctx.fillStyle = colors.ink;
    ctx.font = `600 ${11*L.dpr}px system-ui, sans-serif`;
    ctx.textBaseline = 'middle';
    ctx.textAlign = L.ports[0].align || 'center';
    ctx.fillText('in', L.ports[0].x, L.ports[0].y);
    ctx.textAlign = L.ports[1].align || 'center';
    ctx.fillText('out', L.ports[1].x, L.ports[1].y);
}

// Patches and mesh -----------------------------------------------------------

// Draw the patches, with a color for each one, their numbers where they fit and
// the implicit patches outlined in the accent color, and, with mesh = true, the
// lines of the elements. With labels = false (a zoomed view), no numbers nor ports
export function drawGeometry(canvas, L, cs, colors, mesh, labels = true) {
    const ctx = canvas.getContext('2d');
    ctx.clearRect(0, 0, L.W, L.H);
    const { px, py } = L;
    const path = (pts, close = true) => {
        ctx.beginPath();
        pts.forEach((p, k) => (k === 0 ? ctx.moveTo(px[p], py[p]) : ctx.lineTo(px[p], py[p])));
        if (close) {
            ctx.closePath();
        }
    };

    ctx.globalAlpha = 0.35;
    L.outlines.forEach((pts, iptc) => {
        path(pts);
        ctx.fillStyle = PATCH_COLORS[iptc % PATCH_COLORS.length];
        ctx.fill();
    });
    ctx.globalAlpha = 1;

    // Lines of the elements, every N_PTS_ELEM points of the grid of each patch
    if (mesh) {
        ctx.strokeStyle = colors.muted;
        ctx.lineWidth = 0.7*L.dpr;
        cs.vis.forEach((v, iptc) => {
            const [mu, mv] = v.npts;
            const o = L.bases[iptc];
            for (let i = N_PTS_ELEM; i < mu-1; i += N_PTS_ELEM) {
                const pts = [];
                for (let j = 0; j < mv; j++) pts.push(o + i + mu*j);
                path(pts, false);
                ctx.stroke();
            }
            for (let j = N_PTS_ELEM; j < mv-1; j += N_PTS_ELEM) {
                const pts = [];
                for (let i = 0; i < mu; i++) pts.push(o + i + mu*j);
                path(pts, false);
                ctx.stroke();
            }
        });
    }

    ctx.strokeStyle = colors.ink;
    ctx.lineWidth = 1.2*L.dpr;
    for (const pts of L.outlines) {
        path(pts);
        ctx.stroke();
    }
    ctx.strokeStyle = colors.accent;
    ctx.lineWidth = 2.5*L.dpr;
    for (const iptc of L.implicit) {
        path(L.outlines[iptc]);
        ctx.stroke();
    }
    drawWalls(ctx, L, colors);
    drawMetal(ctx, L, colors);

    if (labels) {
        ctx.fillStyle = colors.ink;
        ctx.font = `600 ${10*L.dpr}px system-ui, sans-serif`;
        ctx.textAlign = 'center';
        ctx.textBaseline = 'middle';
        L.labels.forEach((lb, iptc) => {
            if (lb.w > 18*L.dpr && lb.h > 14*L.dpr && !L.implicit.includes(iptc)) {
                ctx.fillText(String(iptc + 1), lb.x, lb.y);
            }
        });
        // One label above the implicit patches
        if (L.implicit.length > 0) {
            let x0 = Infinity, x1 = -Infinity, y0 = Infinity;
            for (const iptc of L.implicit) {
                const lb = L.labels[iptc];
                x0 = Math.min(x0, lb.x - 0.5*lb.w);
                x1 = Math.max(x1, lb.x + 0.5*lb.w);
                y0 = Math.min(y0, lb.y - 0.5*lb.h);
            }
            ctx.fillStyle = colors.accent;
            ctx.textBaseline = 'bottom';
            ctx.fillText(L.implicit.length > 1 ? 'implicit patches' : 'implicit patch', 0.5*(x0 + x1), y0 - 4*L.dpr);
        }
        drawPorts(ctx, L, colors);
    }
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

// Draw series {x, y, color, width} on fixed axes [0, xmax] x [ymin, ymax]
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
    for (let x = 0; x <= axes.xmax - 0.5*xstep; x += xstep) {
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
        ctx.lineWidth = (s.width || 1.5)*dpr;
        ctx.beginPath();
        for (let k = 0; k < n; k += stride) {
            const yy = Math.max(axes.ymin - 1, Math.min(axes.ymax + 1, s.y[k]));
            if (k === 0) ctx.moveTo(X(s.x[k]), Y(yy));
            else ctx.lineTo(X(s.x[k]), Y(yy));
        }
        ctx.stroke();
    }
    ctx.restore();
}

export function niceStep(x) {
    const p = Math.pow(10, Math.floor(Math.log10(x)));
    const f = x/p;
    return (f < 1.5 ? 1 : f < 3.5 ? 2 : f < 7.5 ? 5 : 10)*p;
}
