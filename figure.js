/* Figure 1: torsion function of a Zaremba problem on an eccentric annulus.
   -Δv = 1 in Ω_t = B_1(0) \ closed B_r(t e_1),  v = 0 on the inner circle,  ∂v/∂n = 0 on the outer circle.
   The Möbius map z = (ζ + a)/(1 + aζ) sends the concentric annulus ρ < |ζ| < 1 onto Ω_t, and there
   -Δw = |dz/dζ|². That problem is solved with a cosine series in θ and finite differences in s = |ζ|. */
var TorsionFig = (function () {
  "use strict";

  // N radial intervals, M angular samples for the Fourier analysis, K modes, Mc angles for drawing.
  function solve(t, r, N, M, K, Mc) {
    var a = 0, i, j, k;
    if (t > 1e-12) {
      var A = 1 + t * t - r * r;
      a = (A - Math.sqrt(A * A - 4 * t * t)) / (2 * t);
    }
    var rho = (t + r - a) / (1 - a * (t + r));
    var h = (1 - rho) / N, N1 = N + 1;
    var s = new Float64Array(N1);
    for (i = 0; i <= N; i++) s[i] = rho + i * h;

    var cosT = new Float64Array((K + 1) * M);
    for (k = 0; k <= K; k++) for (j = 0; j < M; j++) cosT[k * M + j] = Math.cos(2 * Math.PI * k * j / M);

    // Cosine coefficients of g = (1 - a²)² / |1 + aζ|⁴ on each circle |ζ| = s_i
    var c2 = (1 - a * a) * (1 - a * a);
    var G = new Float64Array((K + 1) * N1), g = new Float64Array(M);
    for (i = 0; i <= N; i++) {
      var as = a * s[i], b = 1 + as * as;
      for (j = 0; j < M; j++) { var d = b + 2 * as * cosT[M + j]; g[j] = c2 / (d * d); }
      for (k = 0; k <= K; k++) {
        var acc = 0, off = k * M;
        for (j = 0; j < M; j++) acc += g[j] * cosT[off + j];
        G[k * N1 + i] = acc * (k === 0 ? 1 / M : 2 / M);
      }
    }

    // -(w'' + w'/s) + k² w / s² = g_k,  w(ρ) = 0,  w'(1) = 0  (Thomas algorithm, ghost point at s = 1)
    var Wk = new Float64Array((K + 1) * N1), cp = new Float64Array(N1), dp = new Float64Array(N1);
    var ih2 = 1 / (h * h);
    for (k = 0; k <= K; k++) {
      var base = k * N1;
      for (i = 1; i <= N; i++) {
        var sv = s[i], lo, up;
        if (i < N) { lo = -(ih2 - 1 / (2 * sv * h)); up = -(ih2 + 1 / (2 * sv * h)); }
        else { lo = -2 * ih2; up = 0; }
        var di = 2 * ih2 + k * k / (sv * sv), rhs = G[base + i];
        if (i === 1) { cp[i] = up / di; dp[i] = rhs / di; }
        else { var m = di - lo * cp[i - 1]; cp[i] = up / m; dp[i] = (rhs - lo * dp[i - 1]) / m; }
      }
      Wk[base + N] = dp[N];
      for (i = N - 1; i >= 1; i--) Wk[base + i] = dp[i] - cp[i] * Wk[base + i + 1];
      Wk[base] = 0;
    }

    // Torsional rigidity T = ∫ v dx = ∫∫ w g s ds dθ
    var T = 0;
    for (i = 0; i <= N; i++) {
      var sum = 2 * Math.PI * Wk[i] * G[i];
      for (k = 1; k <= K; k++) sum += Math.PI * Wk[k * N1 + i] * G[k * N1 + i];
      T += (i === 0 || i === N ? 0.5 : 1) * sum * s[i] * h;
    }

    // Drawing grid: angles θ_j chosen so that their images on the outer circle |z| = 1 are equally spaced
    // (the map stretches the ζ-grid by up to (1 + a)/(1 - a) near the far point z = -1).
    var th = new Float64Array(Mc + 1);
    for (j = 0; j < Mc; j++) {
      var ps = 2 * Math.PI * j / Mc, cx = Math.cos(ps) - a, cy = Math.sin(ps);
      var ex = 1 - a * Math.cos(ps), ey = -a * Math.sin(ps), ang = Math.atan2(cy * ex - cx * ey, cx * ex + cy * ey);
      th[j] = j === 0 ? 0 : (ang <= 0 ? ang + 2 * Math.PI : ang);
    }
    th[Mc] = 2 * Math.PI;
    var cosD = new Float64Array((K + 1) * Mc);
    for (k = 0; k <= K; k++) for (j = 0; j < Mc; j++) cosD[k * Mc + j] = Math.cos(k * th[j]);

    // Values of v on the (s, θ) drawing grid
    var W = new Float64Array(N1 * Mc), vmax = 0;
    for (i = 0; i <= N; i++) {
      for (j = 0; j < Mc; j++) {
        var v = 0;
        for (k = 0; k <= K; k++) v += Wk[k * N1 + i] * cosD[k * Mc + j];
        W[i * Mc + j] = v;
        if (v > vmax) vmax = v;
      }
    }
    return { t: t, r: r, a: a, rho: rho, h: h, N: N, M: Mc, th: th, W: W, T: T, vmax: vmax };
  }

  // Marching squares on the periodic (s, θ) grid; returns polylines of [i, j] index coordinates.
  var CASES = [null, [3, 0], [0, 1], [3, 1], [1, 2], null, [0, 2], [3, 2], [2, 3], [0, 2], null, [1, 2], [1, 3], [0, 1], [0, 3], null];
  function contour(F, level) {
    var N = F.N, M = F.M, W = F.W, pts = new Map(), adj = new Map();
    function add(key, pi, pj) { if (!pts.has(key)) { pts.set(key, [pi, pj]); adj.set(key, []); } return key; }
    function edge(n, i, j, j1, v00, v10, v11, v01) {
      if (n === 0) return add(2 * (i * M + j), i + (level - v00) / (v10 - v00), j);
      if (n === 1) return add(2 * ((i + 1) * M + j) + 1, i + 1, j + (level - v10) / (v11 - v10));
      if (n === 2) return add(2 * (i * M + j1), i + (level - v01) / (v11 - v01), j + 1);
      return add(2 * (i * M + j) + 1, i, j + (level - v00) / (v01 - v00));
    }
    function link(p, q) { adj.get(p).push(q); adj.get(q).push(p); }
    for (var i = 0; i < N; i++) {
      for (var j = 0; j < M; j++) {
        var j1 = (j + 1) % M;
        var v00 = W[i * M + j], v10 = W[(i + 1) * M + j], v11 = W[(i + 1) * M + j1], v01 = W[i * M + j1];
        var c = (v00 > level ? 1 : 0) | (v10 > level ? 2 : 0) | (v11 > level ? 4 : 0) | (v01 > level ? 8 : 0);
        if (c === 0 || c === 15) continue;
        var segs;
        if (c === 5 || c === 10) {
          var above = (v00 + v10 + v11 + v01) / 4 > level;
          segs = (c === 5) === above ? [[0, 1], [2, 3]] : [[3, 0], [1, 2]];
        } else segs = [CASES[c]];
        for (var q = 0; q < segs.length; q++) {
          link(edge(segs[q][0], i, j, j1, v00, v10, v11, v01), edge(segs[q][1], i, j, j1, v00, v10, v11, v01));
        }
      }
    }
    var used = new Set(), lines = [];
    function walk(start) {
      var line = [pts.get(start)], cur = start;
      used.add(start);
      for (;;) {
        var nb = adj.get(cur), next = null;
        for (var q = 0; q < nb.length; q++) if (!used.has(nb[q])) { next = nb[q]; break; }
        if (next === null) { line.closed = line.length > 2 && nb.indexOf(start) >= 0; return line; }
        used.add(next); line.push(pts.get(next)); cur = next;
      }
    }
    adj.forEach(function (nb, key) { if (nb.length === 1 && !used.has(key)) lines.push(walk(key)); });
    adj.forEach(function (nb, key) { if (!used.has(key)) lines.push(walk(key)); });
    return lines;
  }

  // Index coordinates -> point z in Ω_t
  function toZ(F, p) {
    var j = Math.min(Math.floor(p[1]), F.M - 1), f = p[1] - j;
    var sv = F.rho + p[0] * F.h, th = F.th[j] + f * (F.th[j + 1] - F.th[j]), a = F.a;
    var x = sv * Math.cos(th), y = sv * Math.sin(th);
    var nx = x + a, ny = y, dx = 1 + a * x, dy = a * y, den = dx * dx + dy * dy;
    return [(nx * dx + ny * dy) / den, (ny * dx - nx * dy) / den];
  }

  function simplify(P, eps) {
    if (P.length < 3) return P;
    var keep = new Uint8Array(P.length), stack = [[0, P.length - 1]], e2 = eps * eps, q;
    keep[0] = keep[P.length - 1] = 1;
    while (stack.length) {
      var sg = stack.pop(), i0 = sg[0], i1 = sg[1];
      var ax = P[i0][0], ay = P[i0][1], dx = P[i1][0] - ax, dy = P[i1][1] - ay, L2 = dx * dx + dy * dy;
      var dmax = -1, idx = -1;
      for (q = i0 + 1; q < i1; q++) {
        var px = P[q][0] - ax, py = P[q][1] - ay, d;
        if (L2 === 0) d = px * px + py * py; else { var cr = px * dy - py * dx; d = cr * cr / L2; }
        if (d > dmax) { dmax = d; idx = q; }
      }
      if (dmax > e2) { keep[idx] = 1; stack.push([i0, idx], [idx, i1]); }
    }
    var out = [];
    for (q = 0; q < P.length; q++) if (keep[q]) out.push(P[q]);
    return out;
  }

  // SVG path data for one level set, in a viewBox where z = 0 sits at (c, c) and |z| = 1 has radius S.
  function levelPath(F, level, c, S) {
    var lines = contour(F, level), d = "";
    for (var n = 0; n < lines.length; n++) {
      var P = lines[n].map(function (p) { var z = toZ(F, p); return [c + S * z[0], c - S * z[1]]; });
      P = simplify(P, 0.2);
      if (P.length < 2) continue;
      d += "M" + P[0][0].toFixed(1) + " " + P[0][1].toFixed(1);
      for (var q = 1; q < P.length; q++) d += "L" + P[q][0].toFixed(1) + " " + P[q][1].toFixed(1);
      if (lines[n].closed) d += "Z";
    }
    return d;
  }

  return { solve: solve, contour: contour, toZ: toZ, levelPath: levelPath };
})();
/* Figure 1: slider. No need to edit. */
(function () {
  var svg = document.getElementById("fig1"), input = document.getElementById("tslider");
  if (!svg || !input || !window.TorsionFig) return;
  var paths = svg.querySelectorAll(".lv"), hole = document.getElementById("hole");
  var dot = document.getElementById("dot"), drop = document.getElementById("drop");
  var tOut = document.getElementById("tval"), TOut = document.getElementById("Tval");
  var R_IN = 0.3, DV = 0.0625, T_LO = 0.851261, T_HI = 1.843375, pending = false;
  function px(t) { return 8 + 404 * t / 0.6; }
  function py(T) { return 62 - 52 * (T - T_LO) / (T_HI - T_LO); }
  function draw() {
    pending = false;
    var t = parseFloat(input.value), F = TorsionFig.solve(t, R_IN, 120, 128, 48, 256);
    for (var m = 1; m <= paths.length; m++) {
      paths[m - 1].setAttribute("d", m * DV < F.vmax ? TorsionFig.levelPath(F, m * DV, 210, 200) : "");
    }
    hole.setAttribute("transform", "translate(" + (210 + 200 * t).toFixed(1) + " 210)");
    var x = px(t).toFixed(1), y = py(F.T).toFixed(1);
    dot.setAttribute("cx", x); dot.setAttribute("cy", y);
    drop.setAttribute("x1", x); drop.setAttribute("x2", x); drop.setAttribute("y1", y);
    tOut.textContent = t.toFixed(2);
    TOut.textContent = F.T.toFixed(3);
    input.setAttribute("aria-valuetext", "t = " + t.toFixed(2) + ", torsional rigidity " + F.T.toFixed(3));
  }
  input.addEventListener("input", function () {
    svg.classList.remove("intro");
    if (!pending) { pending = true; requestAnimationFrame(draw); }
  });
})();
