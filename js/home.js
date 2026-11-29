(() => {
  const canvas = document.getElementById('fractal');
  if (!canvas || typeof DD === 'undefined') return;
  const ctx = canvas.getContext('2d', { alpha: false });

  // Coordinates are double-double pairs so the view can zoom far past double precision.
  const homeView = { x: [0, 0], y: [-4, 0], zoom: 4 };
  const view = { x: homeView.x, y: homeView.y, zoom: homeView.zoom };
  const MAX_ZOOM = 2 ** 80;
  // Above this zoom, plain doubles can no longer resolve neighbouring pixels.
  const DD_ZOOM = 2 ** 24;
  const methods = ['Halley', 'Chebyshev', 'Newton'];
  const baseSpan = 21;
  let methodIndex = 0;
  let frame = 0;

  // The roots of exp(z)=1 are z=2k·pi·i. Each root gets one colour.
  const palette = [
    [225, 18, 52], [160, 24, 128], [255, 104, 140], [14, 10, 12]
  ];

  const TWO_PI = 2 * Math.PI;

  // One Newton-type step in plain doubles, shared by the double path.
  function solveDouble(x, y, maxIterations) {
    let n = 0;
    while (n < maxIterations) {
      if (!Number.isFinite(x + y)) break;
      let deltaR, deltaI;
      if (x > 40) {
        deltaR = methodIndex === 0 ? 2 : methodIndex === 1 ? 1.5 : 1;
        deltaI = 0;
      } else if (x < -40) {
        if (methodIndex !== 0) break;
        deltaR = -2; deltaI = 0;
      } else if (methodIndex === 0) {
        const mag = Math.exp(x), tr = mag * Math.cos(y), ti = mag * Math.sin(y);
        const nr = tr - 1, ni = ti, dr = tr + 1, di = ti;
        const den = dr * dr + di * di;
        if (den < 1e-20) break;
        deltaR = 2 * (nr * dr + ni * di) / den;
        deltaI = 2 * (ni * dr - nr * di) / den;
      } else {
        const mag = Math.exp(-x);
        let rr = 1 - mag * Math.cos(y);
        let ri = mag * Math.sin(y);
        if (methodIndex === 1) {
          const r2r = rr * rr - ri * ri, r2i = 2 * rr * ri;
          rr += 0.5 * r2r;
          ri += 0.5 * r2i;
        }
        deltaR = rr;
        deltaI = ri;
      }
      const nextX = x - deltaR, nextY = y - deltaI;
      n++;
      if (!Number.isFinite(nextX + nextY) || Math.abs(nextX) > 1e5 || Math.abs(nextY) > 1e5) break;
      x = nextX;
      y = nextY;
      if (Math.abs(x) < 1e-5 && Math.abs(y - TWO_PI * Math.round(y / TWO_PI)) < 1e-5) break;
    }
    let residual = Infinity;
    if (Math.abs(x) < 40) {
      const mag = Math.exp(x);
      residual = Math.hypot(mag * Math.cos(y) - 1, mag * Math.sin(y));
    }
    return rootResult(residual, y, n);
  }

  // Same iteration in double-double, for deep zooms.
  function solveDD(x, y, maxIterations) {
    const D = DD;
    let n = 0;
    while (n < maxIterations) {
      const hx = x[0], hy = y[0];
      if (!Number.isFinite(hx + hy)) break;
      let dR, dI;
      if (hx > 40) {
        dR = [methodIndex === 0 ? 2 : methodIndex === 1 ? 1.5 : 1, 0];
        dI = D.ZERO;
      } else if (hx < -40) {
        if (methodIndex !== 0) break;
        dR = [-2, 0]; dI = D.ZERO;
      } else if (methodIndex === 0) {
        const mag = D.exp(x);
        const [s, c] = D.sincos(y);
        const tr = D.mul(mag, c), ti = D.mul(mag, s);
        const nr = D.sub(tr, D.ONE), ni = ti;
        const dr = D.add(tr, D.ONE), di = ti;
        const den = D.add(D.mul(dr, dr), D.mul(di, di));
        if (den[0] < 1e-300) break;
        dR = D.mulD(D.div(D.add(D.mul(nr, dr), D.mul(ni, di)), den), 2);
        dI = D.mulD(D.div(D.sub(D.mul(ni, dr), D.mul(nr, di)), den), 2);
      } else {
        const mag = D.exp(D.neg(x));
        const [s, c] = D.sincos(y);
        let rr = D.sub(D.ONE, D.mul(mag, c));
        let ri = D.mul(mag, s);
        if (methodIndex === 1) {
          const r2r = D.sub(D.mul(rr, rr), D.mul(ri, ri));
          const r2i = D.mulD(D.mul(rr, ri), 2);
          rr = D.add(rr, D.mulD(r2r, 0.5));
          ri = D.add(ri, D.mulD(r2i, 0.5));
        }
        dR = rr; dI = ri;
      }
      const nx = D.sub(x, dR), ny = D.sub(y, dI);
      n++;
      if (!Number.isFinite(nx[0] + ny[0]) || Math.abs(nx[0]) > 1e5 || Math.abs(ny[0]) > 1e5) break;
      x = nx; y = ny;
      if (Math.abs(x[0]) < 1e-5 && Math.abs(y[0] - TWO_PI * Math.round(y[0] / TWO_PI)) < 1e-5) break;
    }
    const hx = x[0], hy = y[0];
    let residual = Infinity;
    if (Math.abs(hx) < 40) {
      const [s, c] = D.sincos(y);
      const mag = D.exp(x);
      residual = Math.hypot(D.mul(mag, c)[0] - 1, D.mul(mag, s)[0]);
    }
    return rootResult(residual, hy, n);
  }

  // residual near 0 means converged; the root index comes from the imaginary part.
  function rootResult(residual, y, n) {
    if (residual >= 0.02) return [-1, n];
    return [((Math.round(y / TWO_PI) % 4) + 4) % 4, n];
  }

  // Progressive rendering: a quick low-resolution pass is shown first, then full resolution.
  // Each pass runs in short time slices so the page stays responsive, and a newer
  // request (pan, zoom, method change) cancels any pass still running.
  const SLICE_MS = 12;
  const offscreen = document.createElement('canvas');
  const offCtx = offscreen.getContext('2d', { alpha: false });
  let generation = 0;

  function draw() {
    const gen = ++generation;
    const deep = view.zoom > DD_ZOOM;
    const scale = Math.min(window.devicePixelRatio || 1, 2) * (deep ? 0.3 : 0.85);
    const fullW = Math.max(1, Math.floor(canvas.clientWidth * scale));
    const fullH = Math.max(1, Math.floor(canvas.clientHeight * scale));
    if (canvas.width !== fullW || canvas.height !== fullH) {
      canvas.width = fullW;
      canvas.height = fullH;
    }
    const lowW = Math.max(1, Math.floor(fullW / 4));
    const lowH = Math.max(1, Math.floor(fullH / 4));
    renderPass(lowW, lowH, gen, false, () => renderPass(fullW, fullH, gen, true, null));
  }

  function renderPass(width, height, gen, isFinal, next) {
    const deep = view.zoom > DD_ZOOM;
    offscreen.width = width;
    offscreen.height = height;
    const pixels = offCtx.createImageData(width, height);
    const data = pixels.data;
    const maxIterations = Math.min(200, 48 + Math.floor(Math.log2(view.zoom + 1) * 14));
    const spanX = DD.div([baseSpan, 0], [view.zoom, 0]);
    const spanY = DD.mulD(spanX, height / width);
    const xoff = [];
    for (let px = 0; px < width; px++) xoff.push(DD.mulD(spanX, px / width - 0.5));
    let converged = 0, totalIterations = 0, row = 0;

    const drawRow = py => {
      const y0 = DD.add(view.y, DD.mulD(spanY, 0.5 - py / height));
      let pixel = py * width * 4;
      for (let px = 0; px < width; px++) {
        let root, n;
        if (deep) {
          [root, n] = solveDD(DD.add(view.x, xoff[px]), y0, maxIterations);
        } else {
          [root, n] = solveDouble(view.x[0] + xoff[px][0], y0[0], maxIterations);
        }
        if (root < 0) {
          data[pixel++] = 10; data[pixel++] = 9; data[pixel++] = 9; data[pixel++] = 255;
        } else {
          const color = palette[root];
          const brightness = 0.46 + 0.54 * Math.exp(-n / 7);
          data[pixel++] = color[0] * brightness;
          data[pixel++] = color[1] * brightness;
          data[pixel++] = color[2] * brightness;
          data[pixel++] = 255;
          converged++;
          totalIterations += n;
        }
      }
    };

    const step = () => {
      if (gen !== generation) return;
      const start = performance.now();
      while (row < height && performance.now() - start < SLICE_MS) drawRow(row++);
      if (row < height) { setTimeout(step, 0); return; }
      offCtx.putImageData(pixels, 0, 0);
      ctx.drawImage(offscreen, 0, 0, canvas.width, canvas.height);
      if (isFinal) {
        const mean = converged ? (totalIterations / converged).toFixed(1) : '—';
        document.getElementById('method-stats').textContent = `MEAN: ${mean} STEPS / CONVERGED POINT`;
      }
      if (next) next();
    };
    step();
  }

  function zoomAt(clientX, clientY, factor) {
    const rect = canvas.getBoundingClientRect();
    const px = (clientX - rect.left) / rect.width;
    const py = (clientY - rect.top) / rect.height;
    const spanX = DD.div([baseSpan, 0], [view.zoom, 0]);
    const spanY = DD.mulD(spanX, canvas.height / canvas.width);
    view.x = DD.add(view.x, DD.mulD(spanX, px - 0.5));
    view.y = DD.sub(view.y, DD.mulD(spanY, py - 0.5));
    view.zoom = Math.max(0.5, Math.min(MAX_ZOOM, view.zoom * factor));
    draw();
  }
  function zoomCenter(factor) {
    const rect = canvas.getBoundingClientRect();
    zoomAt(rect.left + rect.width / 2, rect.top + rect.height / 2, factor);
  }
  function reset() {
    view.x = homeView.x; view.y = homeView.y; view.zoom = homeView.zoom;
    draw();
  }
  function cycleMethod() {
    methodIndex = (methodIndex + 1) % methods.length;
    document.getElementById('method-name').textContent = methods[methodIndex].toUpperCase();
    draw();
  }

  canvas.addEventListener('click', event => zoomAt(event.clientX, event.clientY, 1.8));
  canvas.addEventListener('wheel', event => {
    event.preventDefault();
    zoomAt(event.clientX, event.clientY, event.deltaY < 0 ? 1.25 : 1 / 1.25);
  }, { passive: false });
  document.getElementById('zoom-in').addEventListener('click', () => zoomCenter(1.8));
  document.getElementById('zoom-out').addEventListener('click', () => zoomCenter(1 / 1.8));
  document.getElementById('reset-view').addEventListener('click', reset);
  document.getElementById('method-cycle').addEventListener('click', cycleMethod);
  window.addEventListener('keydown', event => {
    if (event.target instanceof HTMLElement && /^(INPUT|TEXTAREA|BUTTON|A)$/.test(event.target.tagName)) return;
    if (event.key === '+' || event.key === '=') { event.preventDefault(); zoomCenter(1.8); }
    else if (event.key === '-' || event.key === '_') { event.preventDefault(); zoomCenter(1 / 1.8); }
    else if (event.key === '0') { event.preventDefault(); reset(); }
    else if (event.key.toLowerCase() === 'm') cycleMethod();
    else if (['ArrowLeft', 'ArrowRight', 'ArrowUp', 'ArrowDown'].includes(event.key)) {
      event.preventDefault();
      const shift = 0.18 * baseSpan / view.zoom;
      if (event.key === 'ArrowLeft') view.x = DD.add(view.x, [-shift, 0]);
      if (event.key === 'ArrowRight') view.x = DD.add(view.x, [shift, 0]);
      if (event.key === 'ArrowUp') view.y = DD.add(view.y, [shift, 0]);
      if (event.key === 'ArrowDown') view.y = DD.sub(view.y, [shift, 0]);
      draw();
    }
  });
  window.addEventListener('resize', draw, { passive: true });
  draw();
})();
