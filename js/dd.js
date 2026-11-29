// Double-double arithmetic: a number is [hi, lo] with about 32 significant digits.
// Used by the fractal when zoomed past what plain doubles can resolve.
const DD = (() => {
  const SPLIT = 134217729; // 2^27 + 1, for Dekker's product

  function twoSum(a, b) {
    const s = a + b, bb = s - a;
    return [s, (a - (s - bb)) + (b - bb)];
  }
  function quickTwoSum(a, b) {
    const s = a + b;
    return [s, b - (s - a)];
  }
  function twoProd(a, b) {
    const p = a * b;
    let t = SPLIT * a; const ah = t - (t - a), al = a - ah;
    t = SPLIT * b; const bh = t - (t - b), bl = b - bh;
    return [p, ((ah * bh - p) + ah * bl + al * bh) + al * bl];
  }

  const ONE = [1, 0], ZERO = [0, 0];
  const LN2 = [0.6931471805599453, 2.3190468138462996e-17];
  const TWO_PI = [6.283185307179586, 2.4492935982947064e-16];

  function add(a, b) {
    let [s, e] = twoSum(a[0], b[0]);
    const [t, f] = twoSum(a[1], b[1]);
    e += t;
    [s, e] = quickTwoSum(s, e);
    e += f;
    return quickTwoSum(s, e);
  }
  function neg(a) { return [-a[0], -a[1]]; }
  function sub(a, b) { return add(a, [-b[0], -b[1]]); }
  function mul(a, b) {
    const [p, e0] = twoProd(a[0], b[0]);
    return quickTwoSum(p, e0 + (a[0] * b[1] + a[1] * b[0]));
  }
  function mulD(a, d) {
    const [p, e0] = twoProd(a[0], d);
    return quickTwoSum(p, e0 + a[1] * d);
  }
  function div(a, b) {
    const q1 = a[0] / b[0];
    let r = sub(a, mulD(b, q1));
    const q2 = r[0] / b[0];
    r = sub(r, mulD(b, q2));
    const q3 = r[0] / b[0];
    return add(quickTwoSum(q1, q2), [q3, 0]);
  }
  function divD(a, d) { return div(a, [d, 0]); }
  function scale2(a, k) { const f = 2 ** k; return [a[0] * f, a[1] * f]; }

  // exp(a): split a = k ln2 + r, shrink r by 2^-12, Taylor, then square back up.
  function exp(a) {
    const k = Math.round(a[0] / LN2[0]);
    const r = scale2(sub(a, mulD(LN2, k)), -12);
    let sum = ONE, term = ONE;
    for (let n = 1; n <= 7; n++) {
      term = divD(mul(term, r), n);
      sum = add(sum, term);
    }
    for (let i = 0; i < 12; i++) sum = mul(sum, sum);
    return scale2(sum, k);
  }

  // sin and cos of a: reduce mod 2pi, shrink by 2^-8, Taylor, then double the angle back.
  function sincos(a) {
    const k = Math.round(a[0] / TWO_PI[0]);
    const r = scale2(sub(a, mulD(TWO_PI, k)), -8);
    const r2 = mul(r, r);
    let s = r, c = ONE, ts = r, tc = ONE;
    for (let n = 1; n <= 7; n++) {
      ts = divD(mul(ts, r2), -(2 * n) * (2 * n + 1));
      s = add(s, ts);
      tc = divD(mul(tc, r2), -(2 * n - 1) * (2 * n));
      c = add(c, tc);
    }
    for (let i = 0; i < 8; i++) {
      const sc = mul(s, c);
      const c2 = sub(mul(c, c), mul(s, s));
      s = mulD(sc, 2);
      c = c2;
    }
    return [s, c];
  }

  return { ONE, ZERO, add, sub, neg, mul, mulD, div, divD, exp, sincos, scale2 };
})();

if (typeof module !== 'undefined') module.exports = DD;
if (typeof window !== 'undefined') window.DD = DD;
