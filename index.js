'use strict';

/**
 * ti84-stats-steps
 * Zero-dependency TI-84 style statistics distributions (normalcdf, invNorm, binompdf, binomcdf,
 * ZInterval, TInterval) with human-readable steps and the matching TI-84 Plus keystrokes.
 *
 * Live interactive calculator: https://mathaigpt.com/calculators/normalcdf-calculator
 * Powered by MathAI GPT: https://mathaigpt.com
 */

const TI_INFINITY = 1e99; // the TI-84 convention for an unbounded tail

function round(x, digits) {
  if (!Number.isFinite(x)) return x;
  const d = digits === undefined ? 4 : digits;
  const f = Math.pow(10, d);
  return Math.round((x + Number.EPSILON * Math.sign(x)) * f) / f;
}

function fmt(x, digits) {
  if (x >= TI_INFINITY) return '1E99';
  if (x <= -TI_INFINITY) return '-1E99';
  const r = round(x, digits === undefined ? 4 : digits);
  return String(r);
}

function assertFinite(name, v) {
  if (typeof v !== 'number' || Number.isNaN(v)) {
    throw new TypeError(name + ' must be a number');
  }
}

/** Standard normal density. */
function phi(z) {
  return Math.exp(-0.5 * z * z) / Math.sqrt(2 * Math.PI);
}

/**
 * Standard normal CDF via Marsaglia's (2004) Taylor series (absolute error ~1e-15),
 * with the upper tail computed by symmetry to keep tail precision.
 */
function standardNormalCdf(z) {
  if (z === Infinity || z >= 38) return 1;
  if (z === -Infinity || z <= -38) return 0;
  if (z > 0) return 1 - standardNormalCdf(-z);
  let sum = z;
  let term = z;
  const z2 = z * z;
  for (let i = 3; i < 2000; i += 2) {
    term = (term * z2) / i;
    const next = sum + term;
    if (next === sum) break;
    sum = next;
  }
  const v = 0.5 + sum * phi(z);
  return v < 0 ? 0 : v;
}

/** Inverse standard normal (Acklam's rational approximation + Halley refinement). */
function standardNormalInv(p) {
  if (!(p > 0 && p < 1)) {
    if (p === 0) return -Infinity;
    if (p === 1) return Infinity;
    throw new RangeError('area must be strictly between 0 and 1');
  }
  const a = [-3.969683028665376e1, 2.209460984245205e2, -2.759285104469687e2, 1.38357751867269e2, -3.066479806614716e1, 2.506628277459239];
  const b = [-5.447609879822406e1, 1.615858368580409e2, -1.556989798598866e2, 6.680131188771972e1, -1.328068155288572e1];
  const c = [-7.784894002430293e-3, -3.223964580411365e-1, -2.400758277161838, -2.549732539343734, 4.374664141464968, 2.938163982698783];
  const d = [7.784695709041462e-3, 3.224671290700398e-1, 2.445134137142996, 3.754408661907416];
  const plow = 0.02425;
  let x;
  if (p < plow) {
    const q = Math.sqrt(-2 * Math.log(p));
    x = (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1);
  } else if (p <= 1 - plow) {
    const q = p - 0.5;
    const r = q * q;
    x = ((((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q) / (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1);
  } else {
    const q = Math.sqrt(-2 * Math.log(1 - p));
    x = -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1);
  }
  for (let i = 0; i < 2; i += 1) {
    const e = standardNormalCdf(x) - p;
    const u = e * Math.sqrt(2 * Math.PI) * Math.exp((x * x) / 2);
    x = x - u / (1 + (x * u) / 2);
  }
  return x;
}

/** ln Gamma via Lanczos (g = 7, n = 9). */
function lnGamma(z) {
  const g = 7;
  const coef = [0.99999999999980993, 676.5203681218851, -1259.1392167224028, 771.32342877765313, -176.61502916214059, 12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7];
  if (z < 0.5) return Math.log(Math.PI / Math.sin(Math.PI * z)) - lnGamma(1 - z);
  z -= 1;
  let x = coef[0];
  for (let i = 1; i < g + 2; i += 1) x += coef[i] / (z + i);
  const t = z + g + 0.5;
  return 0.5 * Math.log(2 * Math.PI) + (z + 0.5) * Math.log(t) - t + Math.log(x);
}

/** Continued fraction for the regularized incomplete beta function (Numerical Recipes betacf). */
function betacf(a, b, x) {
  const MAXIT = 300;
  const EPS = 1e-15;
  const FPMIN = 1e-300;
  const qab = a + b;
  const qap = a + 1;
  const qam = a - 1;
  let c = 1;
  let d = 1 - (qab * x) / qap;
  if (Math.abs(d) < FPMIN) d = FPMIN;
  d = 1 / d;
  let h = d;
  for (let m = 1; m <= MAXIT; m += 1) {
    const m2 = 2 * m;
    let aa = (m * (b - m) * x) / ((qam + m2) * (a + m2));
    d = 1 + aa * d;
    if (Math.abs(d) < FPMIN) d = FPMIN;
    c = 1 + aa / c;
    if (Math.abs(c) < FPMIN) c = FPMIN;
    d = 1 / d;
    h *= d * c;
    aa = (-(a + m) * (qab + m) * x) / ((a + m2) * (qap + m2));
    d = 1 + aa * d;
    if (Math.abs(d) < FPMIN) d = FPMIN;
    c = 1 + aa / c;
    if (Math.abs(c) < FPMIN) c = FPMIN;
    d = 1 / d;
    const del = d * c;
    h *= del;
    if (Math.abs(del - 1) < EPS) break;
  }
  return h;
}

function regIncBeta(a, b, x) {
  if (x <= 0) return 0;
  if (x >= 1) return 1;
  const bt = Math.exp(lnGamma(a + b) - lnGamma(a) - lnGamma(b) + a * Math.log(x) + b * Math.log(1 - x));
  if (x < (a + 1) / (a + b + 2)) return (bt * betacf(a, b, x)) / a;
  return 1 - (bt * betacf(b, a, 1 - x)) / b;
}

/** Student-t CDF with df degrees of freedom. */
function studentTCdf(t, df) {
  const x = df / (df + t * t);
  const tail = 0.5 * regIncBeta(df / 2, 0.5, x);
  return t >= 0 ? 1 - tail : tail;
}

/** Inverse Student-t (like TI-84 invT): bracketed bisection + Newton polish. */
function studentTInv(p, df) {
  if (!(p > 0 && p < 1)) throw new RangeError('area must be strictly between 0 and 1');
  let lo = -1e3;
  let hi = 1e3;
  for (let i = 0; i < 200; i += 1) {
    const mid = (lo + hi) / 2;
    if (studentTCdf(mid, df) < p) lo = mid; else hi = mid;
    if (hi - lo < 1e-13) break;
  }
  return (lo + hi) / 2;
}

function normalizeLevel(level) {
  assertFinite('level', level);
  const c = level > 1 ? level / 100 : level;
  if (!(c > 0 && c < 1)) throw new RangeError('level must be between 0 and 1 (e.g. 0.95) or 0 and 100 (e.g. 95)');
  return c;
}

/**
 * normalcdf(lower, upper, mean = 0, sd = 1): area under a normal curve between two bounds.
 * Use -1e99 / 1e99 (or ±Infinity) for an unbounded tail, exactly like the TI-84.
 */
function normalcdf(lower, upper, mean, sd) {
  const mu = mean === undefined ? 0 : mean;
  const sigma = sd === undefined ? 1 : sd;
  assertFinite('lower', lower);
  assertFinite('upper', upper);
  assertFinite('mean', mu);
  assertFinite('sd', sigma);
  if (!(sigma > 0)) throw new RangeError('sd must be positive');
  let lo = lower;
  let hi = upper;
  let swapped = false;
  if (lo > hi) { const t = lo; lo = hi; hi = t; swapped = true; }
  const zLo = lo <= -TI_INFINITY ? -Infinity : (lo - mu) / sigma;
  const zHi = hi >= TI_INFINITY ? Infinity : (hi - mu) / sigma;
  let area;
  if (zLo >= 0) area = standardNormalCdf(-zLo) - standardNormalCdf(-zHi);
  else area = standardNormalCdf(zHi) - standardNormalCdf(zLo);
  if (area < 0) area = 0;
  const steps = [];
  steps.push('Identify the normal model: X ~ N(μ = ' + fmt(mu) + ', σ = ' + fmt(sigma) + ').');
  if (swapped) steps.push('The bounds were entered high-to-low, so they are swapped to lower = ' + fmt(lo) + ', upper = ' + fmt(hi) + '.');
  steps.push('Standardize each bound with z = (x − μ) / σ: z_lower = ' + (Number.isFinite(zLo) ? fmt(zLo) : '−∞') + ', z_upper = ' + (Number.isFinite(zHi) ? fmt(zHi) : '+∞') + '.');
  steps.push('Look up the cumulative areas: Φ(z_upper) = ' + (Number.isFinite(zHi) ? fmt(standardNormalCdf(zHi), 6) : '1') + ' and Φ(z_lower) = ' + (Number.isFinite(zLo) ? fmt(standardNormalCdf(zLo), 6) : '0') + '.');
  steps.push('Subtract: P(' + fmt(lo) + ' < X < ' + fmt(hi) + ') = Φ(z_upper) − Φ(z_lower) ≈ ' + fmt(area, 4) + '.');
  const ti84 = 'normalcdf(' + fmt(lo, 6) + ', ' + fmt(hi, 6) + ', ' + fmt(mu, 6) + ', ' + fmt(sigma, 6) + ')';
  return {
    value: area,
    rounded: round(area, 4),
    zLower: zLo,
    zUpper: zHi,
    steps,
    ti84,
    keystrokes: '[2nd] [VARS] (DISTR) → 2:normalcdf( → ' + ti84 + ' [ENTER]',
  };
}

/**
 * invNorm(area, mean = 0, sd = 1, tail = 'LEFT'): the x-value with the given area.
 * tail: 'LEFT' (area to the left), 'RIGHT' (area to the right) or 'CENTER' (middle area, returns both bounds).
 */
function invNorm(area, mean, sd, tail) {
  const mu = mean === undefined ? 0 : mean;
  const sigma = sd === undefined ? 1 : sd;
  const t = String(tail === undefined ? 'LEFT' : tail).toUpperCase();
  assertFinite('area', area);
  if (!(area > 0 && area < 1)) throw new RangeError('area must be strictly between 0 and 1');
  if (!(sigma > 0)) throw new RangeError('sd must be positive');
  if (t !== 'LEFT' && t !== 'RIGHT' && t !== 'CENTER') throw new RangeError("tail must be 'LEFT', 'RIGHT' or 'CENTER'");
  const steps = [];
  let leftArea;
  if (t === 'LEFT') { leftArea = area; steps.push('The area ' + fmt(area, 6) + ' lies to the LEFT of the cutoff, so use it directly.'); }
  else if (t === 'RIGHT') { leftArea = 1 - area; steps.push('The area ' + fmt(area, 6) + ' lies to the RIGHT, so the left-tail area is 1 − ' + fmt(area, 6) + ' = ' + fmt(leftArea, 6) + '.'); }
  else { leftArea = (1 + area) / 2; steps.push('The CENTER area ' + fmt(area, 6) + ' leaves (1 − ' + fmt(area, 6) + ') / 2 = ' + fmt((1 - area) / 2, 6) + ' in each tail, so the upper cutoff has left-tail area ' + fmt(leftArea, 6) + '.'); }
  const z = standardNormalInv(leftArea);
  const x = mu + z * sigma;
  steps.push('Find the standard z-score with Φ(z) = ' + fmt(leftArea, 6) + ': z ≈ ' + fmt(z, 4) + '.');
  steps.push('Convert back to the original scale: x = μ + zσ = ' + fmt(mu) + ' + (' + fmt(z, 4) + ')(' + fmt(sigma) + ') ≈ ' + fmt(x, 4) + '.');
  const result = { value: x, rounded: round(x, 4), z, tail: t, steps };
  if (t === 'CENTER') {
    const lowerX = mu - z * sigma;
    result.bounds = [lowerX, x];
    steps.push('By symmetry the lower cutoff is μ − zσ ≈ ' + fmt(lowerX, 4) + ', so the middle ' + fmt(area * 100, 4) + '% lies between ' + fmt(lowerX, 4) + ' and ' + fmt(x, 4) + '.');
  }
  result.ti84 = 'invNorm(' + fmt(area, 6) + ', ' + fmt(mu, 6) + ', ' + fmt(sigma, 6) + (t === 'LEFT' ? '' : ', ' + t) + ')';
  result.keystrokes = '[2nd] [VARS] (DISTR) → 3:invNorm( → ' + result.ti84 + ' [ENTER]' + (t === 'LEFT' ? '' : ' (the tail argument needs TI-84 Plus CE OS 5.3+; on older models enter the left-tail area ' + fmt(leftArea, 6) + ')');
  return result;
}

function checkBinomialArgs(n, p, k) {
  if (!Number.isInteger(n) || n < 0) throw new RangeError('n must be a non-negative integer');
  assertFinite('p', p);
  if (p < 0 || p > 1) throw new RangeError('p must be between 0 and 1');
  if (!Number.isInteger(k)) throw new RangeError('k must be an integer');
}

function binomialPmf(n, p, k) {
  if (k < 0 || k > n) return 0;
  if (p === 0) return k === 0 ? 1 : 0;
  if (p === 1) return k === n ? 1 : 0;
  const lnC = lnGamma(n + 1) - lnGamma(k + 1) - lnGamma(n - k + 1);
  return Math.exp(lnC + k * Math.log(p) + (n - k) * Math.log(1 - p));
}

function nCr(n, k) {
  if (k < 0 || k > n) return 0;
  let r = 1;
  const kk = Math.min(k, n - k);
  for (let i = 1; i <= kk; i += 1) r = (r * (n - kk + i)) / i;
  return Math.round(r);
}

/** binompdf(n, p, k): P(X = k) for X ~ Binomial(n, p). */
function binompdf(n, p, k) {
  checkBinomialArgs(n, p, k);
  const v = binomialPmf(n, p, k);
  const steps = [
    'Model: X ~ Binomial(n = ' + n + ', p = ' + fmt(p, 6) + '), so q = 1 − p = ' + fmt(1 - p, 6) + '.',
    'Use P(X = k) = C(n, k) · p^k · q^(n − k) with k = ' + k + '.',
    'C(' + n + ', ' + k + ') = ' + (n <= 1000 ? String(nCr(n, k)) : 'n! / (k!(n − k)!)') + '.',
    'P(X = ' + k + ') = C(' + n + ', ' + k + ') · ' + fmt(p, 6) + '^' + k + ' · ' + fmt(1 - p, 6) + '^' + (n - k) + ' ≈ ' + fmt(v, 4) + '.',
  ];
  const ti84 = 'binompdf(' + n + ', ' + fmt(p, 6) + ', ' + k + ')';
  return { value: v, rounded: round(v, 4), steps, ti84, keystrokes: '[2nd] [VARS] (DISTR) → A:binompdf( → ' + ti84 + ' [ENTER]' };
}

/** binomcdf(n, p, k): P(X ≤ k) for X ~ Binomial(n, p). */
function binomcdf(n, p, k) {
  checkBinomialArgs(n, p, k);
  let v = 0;
  const top = Math.min(k, n);
  for (let i = 0; i <= top; i += 1) v += binomialPmf(n, p, i);
  if (v > 1) v = 1;
  const steps = [
    'Model: X ~ Binomial(n = ' + n + ', p = ' + fmt(p, 6) + ').',
    'P(X ≤ ' + k + ') adds the individual probabilities P(X = 0) + P(X = 1) + … + P(X = ' + Math.max(top, 0) + ').',
    'Each term uses C(n, i) · p^i · (1 − p)^(n − i).',
    'Sum of the ' + Math.max(top + 1, 0) + ' terms: P(X ≤ ' + k + ') ≈ ' + fmt(v, 4) + '.',
    'Complement tip: P(X ≥ ' + (k + 1) + ') = 1 − P(X ≤ ' + k + ') ≈ ' + fmt(1 - v, 4) + '.',
  ];
  const ti84 = 'binomcdf(' + n + ', ' + fmt(p, 6) + ', ' + k + ')';
  return { value: v, rounded: round(v, 4), complement: 1 - v, steps, ti84, keystrokes: '[2nd] [VARS] (DISTR) → B:binomcdf( → ' + ti84 + ' [ENTER]' };
}

/** ZInterval: mean ± z* · sd / √n (σ known). */
function zConfidenceInterval(opts) {
  const o = opts || {};
  assertFinite('mean', o.mean);
  assertFinite('sd', o.sd);
  if (!(o.sd > 0)) throw new RangeError('sd must be positive');
  if (!Number.isInteger(o.n) || o.n < 1) throw new RangeError('n must be a positive integer');
  const c = normalizeLevel(o.level === undefined ? 0.95 : o.level);
  const zStar = standardNormalInv(1 - (1 - c) / 2);
  const se = o.sd / Math.sqrt(o.n);
  const me = zStar * se;
  const lower = o.mean - me;
  const upper = o.mean + me;
  const steps = [
    'Confidence level C = ' + fmt(c * 100, 4) + '%, so each tail holds α/2 = ' + fmt((1 - c) / 2, 6) + '.',
    'Critical value: z* = invNorm(' + fmt(1 - (1 - c) / 2, 6) + ') ≈ ' + fmt(zStar, 4) + '.',
    'Standard error: σ / √n = ' + fmt(o.sd) + ' / √' + o.n + ' ≈ ' + fmt(se, 4) + '.',
    'Margin of error: E = z* · σ/√n ≈ ' + fmt(zStar, 4) + ' × ' + fmt(se, 4) + ' ≈ ' + fmt(me, 4) + '.',
    'Interval: x̄ ± E = ' + fmt(o.mean) + ' ± ' + fmt(me, 4) + ' → (' + fmt(lower, 4) + ', ' + fmt(upper, 4) + ').',
  ];
  return {
    lower, upper, marginOfError: me, criticalValue: zStar, standardError: se, level: c, steps,
    ti84: 'ZInterval Stats: σ=' + fmt(o.sd, 6) + ', x̄=' + fmt(o.mean, 6) + ', n=' + o.n + ', C-Level=' + fmt(c, 6),
    keystrokes: '[STAT] → TESTS → 7:ZInterval → Inpt: Stats → σ: ' + fmt(o.sd, 6) + ', x̄: ' + fmt(o.mean, 6) + ', n: ' + o.n + ', C-Level: ' + fmt(c, 6) + ' → Calculate [ENTER]',
  };
}

/** TInterval: mean ± t* · s / √n with df = n − 1 (σ unknown). */
function tConfidenceInterval(opts) {
  const o = opts || {};
  assertFinite('mean', o.mean);
  assertFinite('s', o.s);
  if (!(o.s > 0)) throw new RangeError('s must be positive');
  if (!Number.isInteger(o.n) || o.n < 2) throw new RangeError('n must be an integer of at least 2');
  const c = normalizeLevel(o.level === undefined ? 0.95 : o.level);
  const df = o.n - 1;
  const tStar = studentTInv(1 - (1 - c) / 2, df);
  const se = o.s / Math.sqrt(o.n);
  const me = tStar * se;
  const lower = o.mean - me;
  const upper = o.mean + me;
  const steps = [
    'σ is unknown, so use Student-t with df = n − 1 = ' + df + '.',
    'Critical value: t* = invT(' + fmt(1 - (1 - c) / 2, 6) + ', ' + df + ') ≈ ' + fmt(tStar, 4) + '.',
    'Standard error: s / √n = ' + fmt(o.s) + ' / √' + o.n + ' ≈ ' + fmt(se, 4) + '.',
    'Margin of error: E = t* · s/√n ≈ ' + fmt(tStar, 4) + ' × ' + fmt(se, 4) + ' ≈ ' + fmt(me, 4) + '.',
    'Interval: x̄ ± E = ' + fmt(o.mean) + ' ± ' + fmt(me, 4) + ' → (' + fmt(lower, 4) + ', ' + fmt(upper, 4) + ').',
  ];
  return {
    lower, upper, marginOfError: me, criticalValue: tStar, standardError: se, df, level: c, steps,
    ti84: 'TInterval Stats: x̄=' + fmt(o.mean, 6) + ', Sx=' + fmt(o.s, 6) + ', n=' + o.n + ', C-Level=' + fmt(c, 6),
    keystrokes: '[STAT] → TESTS → 8:TInterval → Inpt: Stats → x̄: ' + fmt(o.mean, 6) + ', Sx: ' + fmt(o.s, 6) + ', n: ' + o.n + ', C-Level: ' + fmt(c, 6) + ' → Calculate [ENTER]',
  };
}

module.exports = {
  normalcdf,
  invNorm,
  binompdf,
  binomcdf,
  zConfidenceInterval,
  tConfidenceInterval,
  standardNormalCdf,
  standardNormalInv,
  studentTCdf,
  studentTInv,
  TI_INFINITY,
};
