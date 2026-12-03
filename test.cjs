'use strict';

const assert = require('node:assert/strict');
const {
  normalcdf, invNorm, binompdf, binomcdf, zConfidenceInterval, tConfidenceInterval, studentTCdf, studentTInv,
} = require('./index.js');

// Reference values were cross-checked against SciPy 1.18 (scipy.stats.norm / binom / t).
let assertions = 0;
function close(actual, expected, tol, label) {
  assertions += 1;
  assert.ok(Math.abs(actual - expected) <= tol, label + ': expected ' + expected + ', got ' + actual);
}
function ok(cond, label) {
  assertions += 1;
  assert.ok(cond, label);
}
function throws(fn, label) {
  assertions += 1;
  assert.throws(fn, undefined, label);
}

// normalcdf
close(normalcdf(-1.96, 1.96).value, 0.950004209703559, 1e-12, 'normalcdf(-1.96, 1.96)');
close(normalcdf(-1.96, 1.96).rounded, 0.95, 0, 'normalcdf(-1.96, 1.96) rounds to 0.9500');
close(normalcdf(-1e99, 1.645).value, 0.9500150944608786, 1e-12, 'left tail to 1.645');
close(normalcdf(85, 1e99, 70, 10).value, 0.06680720126885807, 1e-12, 'right tail N(70,10) above 85');
close(normalcdf(60, 75, 68, 4).value, 0.9371907111880037, 1e-12, 'normalcdf(60, 75, 68, 4)');
close(normalcdf(-1, 1).value, 0.6826894921370859, 1e-12, 'empirical rule 68%');
close(normalcdf(1.96, -1.96).value, 0.950004209703559, 1e-12, 'swapped bounds');
close(normalcdf(-1e99, 1e99).value, 1, 1e-15, 'whole curve');
ok(normalcdf(-1.96, 1.96).ti84 === 'normalcdf(-1.96, 1.96, 0, 1)', 'normalcdf TI-84 syntax');
ok(normalcdf(-1.96, 1.96).keystrokes.indexOf('2:normalcdf(') !== -1, 'normalcdf keystrokes');
ok(normalcdf(-1.96, 1.96).steps.length >= 4, 'normalcdf steps');
throws(() => normalcdf(0, 1, 0, 0), 'sd must be positive');

// invNorm
close(invNorm(0.975).value, 1.959963984540054, 1e-12, 'invNorm(0.975)');
close(invNorm(0.10).value, -1.2815515655446004, 1e-12, 'invNorm(0.10)');
close(invNorm(0.9, 70, 10).value, 82.815515655446, 1e-10, 'invNorm(0.9, 70, 10)');
close(invNorm(0.05, 500, 100, 'RIGHT').value, 664.4853626951472, 1e-9, 'invNorm RIGHT tail');
const center = invNorm(0.95, 100, 15, 'CENTER');
close(center.bounds[0], 70.60054023189917, 1e-9, 'invNorm CENTER lower');
close(center.bounds[1], 129.39945976810083, 1e-9, 'invNorm CENTER upper');
ok(invNorm(0.05, 500, 100, 'RIGHT').ti84 === 'invNorm(0.05, 500, 100, RIGHT)', 'invNorm TI-84 syntax with tail');
throws(() => invNorm(1.2), 'area out of range');

// binompdf / binomcdf
close(binompdf(10, 0.5, 5).value, 0.24609375000000003, 1e-13, 'binompdf(10, 0.5, 5)');
close(binompdf(12, 0.25, 3).value, 0.2581036090850829, 1e-12, 'binompdf(12, 0.25, 3)');
close(binompdf(50, 0.1, 0).value, 0.005153775207320111, 1e-13, 'binompdf(50, 0.1, 0)');
close(binompdf(5, 0.3, 7).value, 0, 0, 'k > n gives 0');
close(binomcdf(20, 0.3, 5).value, 0.4163708294474809, 1e-12, 'binomcdf(20, 0.3, 5)');
close(binomcdf(15, 0.6, 10).value, 0.782722294349824, 1e-12, 'binomcdf(15, 0.6, 10)');
close(binomcdf(15, 0.6, 10).complement, 1 - 0.782722294349824, 1e-12, 'binomcdf complement');
close(binomcdf(8, 0.4, 8).value, 1, 1e-12, 'binomcdf at k = n');
ok(binompdf(10, 0.5, 5).keystrokes.indexOf('A:binompdf(') !== -1, 'binompdf keystrokes');
ok(binomcdf(20, 0.3, 5).ti84 === 'binomcdf(20, 0.3, 5)', 'binomcdf TI-84 syntax');
throws(() => binompdf(10.5, 0.5, 2), 'n must be integer');

// Student t helpers
close(studentTCdf(2.0, 10), 0.9633059826146299, 1e-11, 'tcdf(2, 10)');
close(studentTInv(0.975, 15), 2.131449545559776, 1e-9, 'invT(0.975, 15)');
close(studentTInv(0.995, 4), 4.604094871349992, 1e-9, 'invT(0.995, 4)');
close(studentTInv(0.95, 9), 1.833112932656237, 1e-9, 'invT(0.95, 9)');

// ZInterval
const z95 = zConfidenceInterval({ mean: 100, sd: 15, n: 36, level: 0.95 });
close(z95.criticalValue, 1.959963984540054, 1e-12, 'z* at 95%');
close(z95.marginOfError, 1.959963984540054 * 2.5, 1e-10, 'z ME');
close(z95.lower, 100 - 1.959963984540054 * 2.5, 1e-10, 'z lower');
close(z95.upper, 100 + 1.959963984540054 * 2.5, 1e-10, 'z upper');
close(zConfidenceInterval({ mean: 50, sd: 10, n: 25, level: 99 }).criticalValue, 2.5758293035489004, 1e-11, 'level 99 accepted as percent');
close(zConfidenceInterval({ mean: 50, sd: 10, n: 25, level: 0.90 }).criticalValue, 1.6448536269514722, 1e-11, 'z* at 90%');
ok(z95.keystrokes.indexOf('7:ZInterval') !== -1, 'ZInterval keystrokes');

// TInterval
const t95 = tConfidenceInterval({ mean: 50, s: 8, n: 16, level: 0.95 });
close(t95.df, 15, 0, 't df');
close(t95.criticalValue, 2.131449545559776, 1e-9, 't* df 15');
close(t95.lower, 50 - 2.131449545559776 * 2, 1e-8, 't lower');
close(t95.upper, 50 + 2.131449545559776 * 2, 1e-8, 't upper');
close(tConfidenceInterval({ mean: 12, s: 3, n: 30, level: 0.95 }).criticalValue, 2.045229642132703, 1e-9, 't* df 29');
close(tConfidenceInterval({ mean: 12, s: 3, n: 25, level: 0.99 }).criticalValue, 2.796939504774456, 1e-9, 't* df 24 at 99%');
ok(t95.keystrokes.indexOf('8:TInterval') !== -1, 'TInterval keystrokes');
throws(() => tConfidenceInterval({ mean: 1, s: 1, n: 1, level: 0.95 }), 'n >= 2 for t');

console.log('ti84-stats-steps: ' + assertions + ' assertions passed');
