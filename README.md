# ti84-stats-steps

Zero-dependency **TI-84 style statistics distributions** for Node.js, TypeScript and modern browsers: `normalcdf`, `invNorm` (LEFT / RIGHT / CENTER), `binompdf`, `binomcdf`, `ZInterval` and `TInterval`. Every function returns the exact numerical value **plus human-readable step-by-step working and the matching TI-84 Plus keystrokes**, so students can check homework and see how to reproduce it on their calculator.

- **Live Interactive Demo:** [TI-84 normalcdf Calculator with Steps — MathAI GPT](https://mathaigpt.com/calculators/normalcdf-calculator)
- **Inverse normal:** [invNorm Calculator](https://mathaigpt.com/calculators/invnorm-calculator)
- **Binomial:** [Binomial Distribution Calculator (binompdf / binomcdf)](https://mathaigpt.com/calculators/binomial-distribution-calculator)
- **Intervals:** [Confidence Interval Calculator (Z and Student-t)](https://mathaigpt.com/calculators/confidence-interval-calculator)
- **Full AI Math Tutor & Practice Studio:** [https://mathaigpt.com](https://mathaigpt.com)

---

## Features

- **Zero runtime dependencies** — pure JavaScript, CommonJS, ships its own TypeScript types.
- **normalcdf(lower, upper, μ, σ)** — Marsaglia series for Φ(z) (absolute error around 1e-15), with `-1E99` / `1E99` tails exactly like the TI-84.
- **invNorm(area, μ, σ, tail)** — Acklam's rational approximation refined with Halley steps; supports the TI-84 Plus CE `LEFT`, `RIGHT` and `CENTER` tail options.
- **binompdf / binomcdf** — log-gamma based probabilities that stay stable for large `n`, plus the `P(X ≥ k + 1)` complement.
- **ZInterval / TInterval** — critical values, standard error, margin of error and the interval, with Student-t quantiles from the regularized incomplete beta function.
- **Tested against SciPy** — `test.cjs` checks 50 values against `scipy.stats` reference outputs.

---

## Installation

This package is not published to the npm registry. Install it directly from GitHub:

```bash
npm install github:vaso81/ti84-stats-steps
```

Or clone the repository:

```bash
git clone https://github.com/vaso81/ti84-stats-steps.git
cd ti84-stats-steps
```

---

## Quick Start

```js
const { normalcdf, invNorm, binompdf, binomcdf, zConfidenceInterval, tConfidenceInterval } = require('ti84-stats-steps');

normalcdf(-1.96, 1.96).rounded;            // 0.95
normalcdf(85, 1e99, 70, 10).rounded;       // 0.0668  (P(X > 85) for N(70, 10))
normalcdf(-1.96, 1.96).keystrokes;
// "[2nd] [VARS] (DISTR) → 2:normalcdf( → normalcdf(-1.96, 1.96, 0, 1) [ENTER]"

invNorm(0.975).rounded;                    // 1.96
invNorm(0.05, 500, 100, 'RIGHT').rounded;  // 664.4854  (top 5% cutoff)
invNorm(0.95, 100, 15, 'CENTER').bounds;   // [70.6005…, 129.3995…]

binompdf(10, 0.5, 5).rounded;              // 0.2461
binomcdf(20, 0.3, 5).rounded;              // 0.4164

const z = zConfidenceInterval({ mean: 100, sd: 15, n: 36, level: 0.95 });
console.log(z.lower.toFixed(2), z.upper.toFixed(2)); // 95.10 104.90
console.log(z.steps);

const t = tConfidenceInterval({ mean: 50, s: 8, n: 16, level: 0.95 });
console.log(t.criticalValue.toFixed(4));   // 2.1314  (df = 15)
console.log(t.keystrokes);
// "[STAT] → TESTS → 8:TInterval → Inpt: Stats → x̄: 50, Sx: 8, n: 16, C-Level: 0.95 → Calculate [ENTER]"
```

Example `steps` output for `normalcdf(60, 75, 68, 4)`:

```
Identify the normal model: X ~ N(μ = 68, σ = 4).
Standardize each bound with z = (x − μ) / σ: z_lower = -2, z_upper = 1.75.
Look up the cumulative areas: Φ(z_upper) = 0.959941 and Φ(z_lower) = 0.02275.
Subtract: P(60 < X < 75) = Φ(z_upper) − Φ(z_lower) ≈ 0.9372.
```

---

## API

| Function | Returns |
|---|---|
| `normalcdf(lower, upper, mean = 0, sd = 1)` | `{ value, rounded, zLower, zUpper, steps, ti84, keystrokes }` |
| `invNorm(area, mean = 0, sd = 1, tail = 'LEFT')` | `{ value, rounded, z, tail, bounds?, steps, ti84, keystrokes }` |
| `binompdf(n, p, k)` | `{ value, rounded, steps, ti84, keystrokes }` — P(X = k) |
| `binomcdf(n, p, k)` | `{ value, rounded, complement, steps, ti84, keystrokes }` — P(X ≤ k) |
| `zConfidenceInterval({ mean, sd, n, level })` | `{ lower, upper, marginOfError, criticalValue, standardError, level, steps, ti84, keystrokes }` |
| `tConfidenceInterval({ mean, s, n, level })` | same as above plus `df = n − 1` |

`level` accepts either a proportion (`0.95`) or a percent (`95`). Invalid input throws a `RangeError` / `TypeError` with a readable message.

Low-level helpers are exported too: `standardNormalCdf(z)`, `standardNormalInv(p)`, `studentTCdf(t, df)`, `studentTInv(p, df)` and `TI_INFINITY` (`1e99`).

---

## TI-84 Plus keystroke reference

| Task | Keystrokes |
|---|---|
| normalcdf | `[2nd] [VARS]` (DISTR) → `2:normalcdf(` |
| invNorm | `[2nd] [VARS]` (DISTR) → `3:invNorm(` |
| binompdf | `[2nd] [VARS]` (DISTR) → `A:binompdf(` |
| binomcdf | `[2nd] [VARS]` (DISTR) → `B:binomcdf(` |
| ZInterval | `[STAT]` → TESTS → `7:ZInterval` |
| TInterval | `[STAT]` → TESTS → `8:TInterval` |

Want the shaded curve and every step on screen? Try the free [normalcdf calculator](https://mathaigpt.com/calculators/normalcdf-calculator), [invNorm calculator](https://mathaigpt.com/calculators/invnorm-calculator), [binomial distribution calculator](https://mathaigpt.com/calculators/binomial-distribution-calculator) and [confidence interval calculator](https://mathaigpt.com/calculators/confidence-interval-calculator) on MathAI GPT.

---

## Testing

```bash
npm test
# ti84-stats-steps: 50 assertions passed
```

## License

MIT © MathAI GPT — [https://mathaigpt.com](https://mathaigpt.com)
