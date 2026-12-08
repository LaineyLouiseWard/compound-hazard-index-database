// The calculations of the visualiser. No drawing and no page state: every function is given what it needs.
// The data (OBS) come from data.js, written by prep_era5.py.
//
// The four stages are those of the paper's figure of an index's calculation:
//   1  variables                         values()
//   2  hazard indicators and thresholds  indicator(), one entry of QUANTIFY for each of the eight categories
//   3  combination                       combine(), one entry of FAMILY for each family
//   4  outputs                           the page (steps/index.html)
//
// A set-up S holds the choices: st (grid cell), hx and hy (the two hazards), catx and caty (their categories),
// qx and qy (their thresholds as percentiles, 0 to 1), ux and uy (their thresholds as values in the variable's own
// units, for the categories that use one), fam (the family), ref (first and last year of the reference period),
// acc (days in the precipitation total for drought), lag (days between the two periods of a daily variable)
// jp ('and' or 'or', the event of the joint probability) and reg (the grid cells of the region, the chosen cell first).
// Sum of area shares works on the region (at least 5 grid cells); the other seven families on the chosen cell.

// ---- the days and the data
const N = OBS.days, DAY_MS = 864e5, FIRST_DAY = Date.parse(OBS.start + 'T00:00:00Z');
const YEAR = new Int16Array(N), MONTH = new Int8Array(N);
for (let i = 0; i < N; i++) { const d = new Date(FIRST_DAY + i * DAY_MS); YEAR[i] = d.getUTCFullYear(); MONTH[i] = d.getUTCMonth(); }
// The calendar day of each day, 0 to 365: 59 is 29 February, so in other years every day from 1 March on is one higher
// and each date keeps one number. MIDJULY is 15 July, the day whose reference values the pictures of step 2 draw.
const DOY = new Int16Array(N), MIDJULY = 196, WIN = 2;  // WIN: the days either side of a calendar day in its reference values (a 5-day window, as the ETCCDI indices)
for (let i = 0; i < N; i++) { const d = new Date(FIRST_DAY + i * DAY_MS), y = d.getUTCFullYear(), k = Math.round((d - Date.UTC(y, 0, 1)) / DAY_MS), leap = (y % 4 === 0 && y % 100 !== 0) || y % 400 === 0; DOY[i] = !leap && k >= 59 ? k + 1 : k; }
const Y0 = YEAR[0], Y1 = YEAR[N - 1];
// A grid cell's series arrive when the cell is first chosen: cells/c<k>.js calls CELL(k, series), in whole tenths.
function CELL(k, series) { Object.assign(OBS.cells[k], series); }
// the same series in the variable's own units, worked out once for each cell
const RAW = [];
const raw = st => RAW[st] || (RAW[st] = Object.fromEntries(['rain', 'tmax', 'tmin', 'wind'].map(k => [k, Float64Array.from(OBS.cells[st][k], v => v / 10)])));

// ---- the hazards, the categories and the families
// v: the variable. low: the hazard is at the low end of its variable. dist: the distribution of the fitted category, where one is offered.
const HAZ = {
  drought: { label: 'Drought', v: 'rain', low: true, unit: 'mm', dist: 'gamma', what: a => `${a}-day precipitation total` },
  rain: { label: 'Rain', v: 'rain', low: false, unit: 'mm', dist: 'gamma', what: () => 'daily precipitation' },
  heat: { label: 'Heatwave', v: 'tmax', low: false, unit: '°C', what: () => 'daily maximum temperature' },
  cold: { label: 'Cold wave', v: 'tmin', low: true, unit: '°C', what: () => 'daily minimum temperature' },
  wind: { label: 'Wind', v: 'wind', low: false, unit: 'm/s', dist: 'gamma', what: () => 'daily mean wind speed' },
};
// q: the threshold is a percentile. u: the threshold is a value in the variable's own units.
const CAT = {
  percentile: { label: 'Percentile threshold', q: 1 }, fitted: { label: 'Fitted distribution', q: 1 }, zscore: { label: 'Z-score', q: 1 },
  empirical: { label: 'Empirical distribution', q: 1 }, fixed: { label: 'Fixed threshold', u: 1 }, weighted: { label: 'Weighted sum', q: 1 },
  fixedpct: { label: 'Fixed and percentile thresholds', q: 1, u: 1 }, anomaly: { label: 'Anomaly', u: 1 },
};
const FAM = {
  te: ['Threshold exceedance', '(X past x) ∧ (Y past y)'], jp: ['Joint probability', 'P(X and Y at least this extreme)'],
  diff: ['Difference between periods', 'X later − X earlier'], ratio: ['Ratio of values', 'X / Y'], area: ['Sum of area shares', 'sₓ + sᵧ, shares of grid cells'],
  sum: ['Sum of values', '0.5 X + 0.5 Y'], prod: ['Product of values', 'X × Y'], occ: ['Sum of hazard occurrences', '1(X) + 1(Y), by year'],
};

// ---- numbers
// the error function (Abramowitz and Stegun 7.1.26) and the standard normal distribution function
function erf(x) {
  const t = 1 / (1 + 0.3275911 * Math.abs(x));
  const y = 1 - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-x * x);
  return x < 0 ? -y : y;
}
const Phi = z => 0.5 * (1 + erf(z / Math.SQRT2));
// the inverse of the standard normal distribution function (Acklam's rational approximation), for p from 0.0005 to 0.9995
function PhiInv(p) {
  p = Math.min(0.9995, Math.max(0.0005, p));
  const a = [-39.69683028665376, 220.9460984245205, -275.9285104469687, 138.357751867269, -30.66479806614716, 2.506628277459239];
  const b = [-54.47609879822406, 161.5858368580409, -155.6989798598866, 66.80131188771972, -13.28068155288572];
  const c = [-0.007784894002430293, -0.3223964580411365, -2.400758277161838, -2.549732539343734, 4.374664141464968, 2.938163982698783];
  const d = [0.007784695709041462, 0.3224671290700398, 2.445134137142996, 3.754408661907416];
  if (p < 0.02425) { const q = Math.sqrt(-2 * Math.log(p)); return (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) / ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1); }
  if (p > 1 - 0.02425) return -PhiInv(1 - p);
  const q = p - 0.5, r = q * q;
  return (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q / (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1);
}
// the logarithm of the gamma function (Lanczos)
function lgamma(x) {
  const g = [76.18009172947146, -86.50532032941677, 24.01409824083091, -1.231739572450155, 0.001208650973866179, -0.000005395239384953];
  let y = x, t = x + 5.5, s = 1.000000000190015;
  t -= (x + 0.5) * Math.log(t);
  for (const c of g) s += c / ++y;
  return -t + Math.log(2.5066282746310005 * s / x);
}
// the regularised lower incomplete gamma function: a series below a + 1, a continued fraction above
function gammaP(a, x) {
  if (x <= 0) return 0;
  if (x < a + 1) {
    let s = 1 / a, t = s;
    for (let n = 1; n < 300; n++) { t *= x / (a + n); s += t; if (t < s * 1e-10) break; }
    return s * Math.exp(-x + a * Math.log(x) - lgamma(a));
  }
  let b = x + 1 - a, c = 1e300, d = 1 / b, h = d;
  for (let n = 1; n < 300; n++) {
    const an = -n * (n - a); b += 2;
    d = an * d + b; if (Math.abs(d) < 1e-300) d = 1e-300;
    c = b + an / c; if (Math.abs(c) < 1e-300) c = 1e-300;
    d = 1 / d; const dl = d * c; h *= dl;
    if (Math.abs(dl - 1) < 1e-10) break;
  }
  return 1 - h * Math.exp(-x + a * Math.log(x) - lgamma(a));
}
// in a sorted list: the number of values below v, and the number at or below v
const lowerBound = (a, v) => { let lo = 0, hi = a.length; while (lo < hi) { const m = (lo + hi) >> 1; a[m] < v ? lo = m + 1 : hi = m; } return lo; };
const upperBound = (a, v) => { let lo = 0, hi = a.length; while (lo < hi) { const m = (lo + hi) >> 1; a[m] <= v ? lo = m + 1 : hi = m; } return lo; };
// the q-th quantile of a sorted list, by linear interpolation between the two nearest values
const quantile = (a, q) => { const h = (a.length - 1) * q, i = Math.floor(h); return a[i] + (h - i) * ((a[Math.min(i + 1, a.length - 1)]) - a[i]); };
// a probability kept away from 0 and 1, so that its standard normal value is finite
const clamp = p => Math.min(0.9995, Math.max(0.0005, p));
const inYears = (i, ref) => YEAR[i] >= ref[0] && YEAR[i] <= ref[1];

// ---- stage 1: a hazard's variable on each day
// The total, or the mean, of the n days that end on each day; not a number until n days are in hand.
// The sum is kept in whole tenths, so that two equal totals are equal exactly, and is divided once at the end.
function trailing(tenths, n, mean) {
  const out = new Float64Array(N).fill(NaN); let s = 0;
  for (let i = 0; i < N; i++) {
    s += tenths[i];
    if (i >= n) s -= tenths[i - n];
    if (i >= n - 1) out[i] = mean ? s / (10 * n) : s / 10;
  }
  return out;
}
// Drought is the precipitation total of the acc days that end on the day; every other hazard is the day's own value.
// wide: the second, longer window of the weighted sum (three times as long).
function values(st, hz, acc, wide) {
  const v = HAZ[hz].v;
  if (hz === 'drought') return trailing(OBS.cells[st][v], wide ? 3 * acc : acc, false);
  return wide ? trailing(OBS.cells[st][v], 3, true) : raw(st)[v];
}

// ---- stage 2: the hazard indicator and its threshold
// The reference values of each calendar day: the days of the reference period within WIN days of that calendar day
// (a 5-day window), sorted, with their mean, their standard deviation, the share of zeros (q0) and a gamma distribution
// fitted to the values above zero (Thom's estimate of the shape).
function reference(v, ref) {
  const pool = Array.from({ length: 366 }, () => []);
  for (let i = 0; i < N; i++) if (inYears(i, ref) && !Number.isNaN(v[i])) for (let k = -WIN; k <= WIN; k++) pool[(DOY[i] + k + 366) % 366].push(v[i]);
  return pool.map(p => {
    const a = Float64Array.from(p).sort(), n = a.length;
    const mean = a.reduce((s, x) => s + x, 0) / n, sd = Math.sqrt(a.reduce((s, x) => s + (x - mean) ** 2, 0) / (n - 1));
    const pos = a.filter(x => x > 0), q0 = 1 - pos.length / n, m = pos.reduce((s, x) => s + x, 0) / pos.length;
    const A = Math.log(m) - pos.reduce((s, x) => s + Math.log(x), 0) / pos.length, shape = (1 + Math.sqrt(1 + 4 * A / 3)) / (4 * A);
    return { a, n, mean, sd, q0, shape, scale: m / shape };
  });
}
// the cumulative probability of x among the reference values: Gringorten's plotting position, equal values at their mean rank
const cdfEmp = (r, x) => ((lowerBound(r.a, x) + upperBound(r.a, x) + 1) / 2 - 0.44) / (r.n + 0.12);
// the cumulative probability of x under the fitted gamma distribution, with the zeros kept apart
const cdfFit = (r, x) => x <= 0 ? r.q0 : r.q0 + (1 - r.q0) * gammaP(r.shape, x / r.scale);

// The eight categories. Each is given one day d and returns p, how unusual the day is (a probability, larger for
// more of the hazard), and met, whether the day is beyond the threshold.
//   d.x      the day's value, and d.r the reference values of its calendar day
//   d.sign   -1 where the hazard is at the low end of its variable, 1 otherwise
//   d.rank   the day's empirical probability among the reference values, turned so that larger is more of the hazard
//   d.q      the threshold as a percentile, and d.zq its standard normal value;  d.u  the threshold in the variable's units
//   d.beyondPercentile, d.beyondValue   the day against its calendar day's percentile, and against d.u
// The four categories that test a threshold on the variable itself carry the rank into the combination step.
const QUANTIFY = {
  percentile: d => ({ p: d.rank, met: d.beyondPercentile }),
  fixed: d => ({ p: d.rank, met: d.beyondValue }),
  fixedpct: d => ({ p: d.rank, met: d.beyondPercentile && d.beyondValue }),
  // the departure from the calendar-day mean, in the variable's own units
  anomaly: d => ({ p: d.rank, met: d.sign * (d.x - d.r.mean) >= d.u }),
  // the rank as a standard normal value
  empirical: d => ({ p: d.rank, met: PhiInv(d.rank) >= d.zq }),
  // the departure from the calendar-day mean in standard deviations, read as a normal probability
  zscore: d => { const p = Phi(d.sign * (d.x - d.r.mean) / d.r.sd); return { p, met: p >= d.q }; },
  // the probability under the gamma distribution fitted to the calendar day's reference values (precipitation and wind;
  // for temperature the fitted normal distribution is the z-score, so the page does not offer this category there)
  fitted: d => { const F = cdfFit(d.r, d.x), p = d.low ? 1 - F : F; return { p, met: p >= d.q }; },
  // half the z-score of the variable plus half its z-score over the longer window (d.x2, d.r2)
  weighted: d => { const p = Phi(d.sign * (0.5 * (d.x - d.r.mean) / d.r.sd + 0.5 * (d.x2 - d.r2.mean) / d.r2.sd)); return { p, met: p >= d.q }; },
};

// One hazard at one grid cell under one category. For each day: met (beyond the threshold), p (how unusual, 0.0005 to
// 0.9995) and n (p as a standard normal value). Also v (the variable), R (the reference values), thr (each month's
// percentile threshold), share (the share of reference days beyond the threshold) and pt (the threshold as a
// probability, for the families that combine values).
function quantify(st, hz, cat, q, u, S) {
  const H = HAZ[hz], v = values(st, hz, S.acc), R = reference(v, S.ref), sign = H.low ? -1 : 1, zq = PhiInv(q);
  let v2, R2; if (cat === 'weighted') { v2 = values(st, hz, S.acc, true); R2 = reference(v2, S.ref); }
  const thr = R.map(r => quantile(r.a, H.low ? 1 - q : q));
  const met = new Uint8Array(N), p = new Float64Array(N).fill(NaN), n = new Float64Array(N).fill(NaN);
  for (let i = 0; i < N; i++) {
    const x = v[i]; if (Number.isNaN(x)) continue;
    const m = DOY[i], r = R[m], d = { x, r, sign, low: H.low, q, zq, u };
    d.rank = H.low ? 1 - cdfEmp(r, x) : cdfEmp(r, x);
    d.beyondPercentile = H.low ? x <= thr[m] : x >= thr[m];
    d.beyondValue = H.low ? x <= u : x >= u;
    if (cat === 'weighted') { d.x2 = v2[i]; if (Number.isNaN(d.x2)) continue; d.r2 = R2[m]; }
    const day = QUANTIFY[cat](d);
    p[i] = clamp(day.p); n[i] = PhiInv(p[i]); met[i] = day.met ? 1 : 0;
  }
  let days = 0, beyond = 0;
  for (let i = 0; i < N; i++) if (!Number.isNaN(p[i]) && inYears(i, S.ref)) { days++; beyond += met[i]; }
  const share = beyond / days;
  // a category whose threshold is a percentile of the indicator itself has that percentile as its threshold;
  // for the others it is the share of reference days that are not beyond the threshold
  const pt = CAT[cat].q && cat !== 'fixedpct' && cat !== 'percentile' ? q : 1 - share;
  return { v, R, thr, met, p, n, share, pt };
}
// quantify(), kept: a hazard is worked out once for a grid cell, category and threshold and reused by every family
const KEPT = new Map();
function indicator(st, hz, cat, q, u, S) {
  const key = [st, hz, cat, q.toFixed(3), u, S.acc, S.ref].join('|');
  let r = KEPT.get(key);
  if (!r) { if (KEPT.size > 320) KEPT.clear(); r = quantify(st, hz, cat, q, u, S); KEPT.set(key, r); }
  return r;
}
// A threshold in the variable's own units that matches the percentile S.qx or S.qy over the whole reference period
// (for the anomaly, the same percentile of the departures from the calendar-month means). which: 'x' or 'y'.
function defaultUnit(S, which) {
  const hz = S['h' + which], cat = S['cat' + which], q = S['q' + which], H = HAZ[hz], v = values(S.st, hz, S.acc), a = [];
  if (cat === 'anomaly') {
    const R = reference(v, S.ref);
    for (let i = 0; i < N; i++) if (inYears(i, S.ref) && !Number.isNaN(v[i])) a.push((H.low ? -1 : 1) * (v[i] - R[DOY[i]].mean));
    a.sort((x, y) => x - y); return quantile(a, q);
  }
  for (let i = 0; i < N; i++) if (inYears(i, S.ref) && !Number.isNaN(v[i])) a.push(v[i]);
  a.sort((x, y) => x - y); return quantile(a, H.low ? 1 - q : q);
}

// ---- stage 3: the combination step
// The eight families. Each is given c, the two hazards day by day:
//   c.X, c.Y   the two hazards from indicator()
//   c.ok       1 on a day when both hazards have a value
//   c.ax, c.ay each hazard's p on that day;  c.both  1 when both hazards are beyond their thresholds;
//   c.any      1 when at least one hazard is beyond its threshold
// and fills c.found, 1 on an event day, and c.limit, the threshold of the index value.
// The five families that give a value (sum, product, ratio, joint probability, difference between periods) take
// their threshold in one of two places, S.cut:
//   'hazards'   a value at least as extreme as that of a day with both hazards exactly at their thresholds (X.pt, Y.pt);
//   'combined'  a value among the most extreme 1 - S.qc of the reference-period days, so the two hazards' own
//               thresholds only say which hazards are extreme on an event day.
const VALUE = ['sum', 'prod', 'ratio', 'jp', 'diff'];
// the index value at percentile S.qc of the reference-period days with a value (high: a larger value is more extreme)
function combinedLimit(c, S, v, high) {
  const a = []; for (let i = 0; i < N; i++) if (c.ok[i] && inYears(i, S.ref) && !Number.isNaN(v[i])) a.push(v[i]);
  a.sort((x, y) => x - y); return quantile(a, high ? S.qc : 1 - S.qc);
}
function atLeastTheLimit(c, S, value) {
  const v = new Float64Array(N).fill(NaN); for (let i = 0; i < N; i++) if (c.ok[i]) v[i] = value(c.ax[i], c.ay[i]);
  c.limit = S.cut === 'combined' ? combinedLimit(c, S, v, true) : value(c.X.pt, c.Y.pt);
  for (let i = 0; i < N; i++) if (c.ok[i]) c.found[i] = v[i] >= c.limit ? 1 : 0;
}
const FAMILY = {
  // both hazards beyond their thresholds on the same day
  te(c) { for (let i = 0; i < N; i++) c.found[i] = c.both[i]; },

  // half the first hazard's standard normal value plus half the second's
  sum(c, S) { atLeastTheLimit(c, S, (a, b) => 0.5 * PhiInv(a) + 0.5 * PhiInv(b)); },
  // the product of the two probabilities
  prod(c, S) { atLeastTheLimit(c, S, (a, b) => a * b); },
  // the second hazard's probability divided by one minus the first's
  ratio(c, S) { atLeastTheLimit(c, S, (a, b) => b / Math.max(1 - a, 0.0005)); },

  // The share of reference-period days at least as extreme in both hazards ('and'), or in at least one ('or').
  // Days are placed in bins of 0.02 in standard normal value from -3.4 to 3.4. An event day has a share no larger
  // than that of a day with both hazards at their thresholds.
  jp(c, S) {
    const B = 340, W = B + 1, bin = z => Math.min(B - 1, Math.max(0, Math.floor((z + 3.4) / 6.8 * B)));
    const C = new Float64Array(W * W), ex = new Float64Array(W), ey = new Float64Array(W); let n = 0;
    for (let i = 0; i < N; i++) if (c.ok[i] && inYears(i, S.ref)) { C[bin(c.X.n[i]) * W + bin(c.Y.n[i])]++; n++; }
    // from the number of days in each bin to the number at least as extreme in both
    for (let a = B - 1; a >= 0; a--) for (let b = B - 1; b >= 0; b--) C[a * W + b] += C[(a + 1) * W + b] + C[a * W + b + 1] - C[(a + 1) * W + b + 1];
    for (let a = 0; a <= B; a++) { ex[a] = C[a * W]; ey[a] = C[a]; }
    // in whole numbers of days, then divided once, so that two days with the same number of days at least as extreme tie exactly
    const P = (a, b) => { const and = C[a * W + b]; return (S.jp === 'and' ? and : ex[a] + ey[b] - and) / n; };
    const v = new Float64Array(N).fill(NaN); for (let i = 0; i < N; i++) if (c.ok[i]) v[i] = P(bin(c.X.n[i]), bin(c.Y.n[i]));
    const limit = c.limit = S.cut === 'combined' ? combinedLimit(c, S, v, false) : P(bin(PhiInv(c.X.pt)), bin(PhiInv(c.Y.pt)));
    for (let i = 0; i < N; i++) if (c.ok[i]) c.found[i] = v[i] <= limit ? 1 : 0;
    c.inside = (za, zb) => P(bin(za), bin(zb)) <= limit;  // the same rule for any pair of standard normal values, for the page's picture
  },

  // The first hazard's standard normal value minus its value L days later; the second hazard is not used.
  // L is the length of the precipitation total for drought, and S.lag days for a daily variable.
  // An event day has a difference at least that of a day at its threshold followed by a day equally far the other way.
  diff(c, S) {
    const X = c.X, L = S.hx === 'drought' ? S.acc : S.lag, v = new Float64Array(N).fill(NaN);
    c.axis = [`${HAZ[S.hx].label}, earlier`, `Opposite, ${L} days later`]; c.both = new Uint8Array(N); c.any = new Uint8Array(N);
    for (let i = 0; i < N; i++) {
      c.ok[i] = 0; c.ax[i] = c.ay[i] = NaN;
      if (i + L >= N || Number.isNaN(X.p[i]) || Number.isNaN(X.p[i + L])) continue;
      c.ok[i] = 1; c.ax[i] = X.p[i]; c.ay[i] = 1 - X.p[i + L]; v[i] = X.n[i] - X.n[i + L];
      c.both[i] = (X.p[i] >= X.pt && c.ay[i] >= X.pt) ? 1 : 0; c.any[i] = (X.p[i] >= X.pt || c.ay[i] >= X.pt) ? 1 : 0;
    }
    c.limit = S.cut === 'combined' ? combinedLimit(c, S, v, true) : 2 * PhiInv(X.pt);
    for (let i = 0; i < N; i++) if (c.ok[i]) c.found[i] = v[i] >= c.limit ? 1 : 0;
  },

  // On each day, among the region's grid cells where both hazards have a value (at least 5), the share with each hazard
  // beyond its threshold; an event day is a day whose two shares add to 1 or more, as when each hazard covers half the
  // region. Every cell takes the chosen cell's choices and thresholds. c.vx and c.vy: each hazard's most extreme value
  // among those cells, the day's value of the region.
  area(c, S) {
    const I = S.reg.map(k => [withRuns(indicator(k, S.hx, S.catx, S.qx, S.ux, S), S.hx, S), withRuns(indicator(k, S.hy, S.caty, S.qy, S.uy, S), S.hy, S)]), lx = HAZ[S.hx].low, ly = HAZ[S.hy].low;
    c.vx = new Float64Array(N).fill(NaN); c.vy = new Float64Array(N).fill(NaN);
    c.axis = [`${HAZ[S.hx].label}, share of the marked grid cells`, `${HAZ[S.hy].label}, share of the marked grid cells`];
    for (let i = 0; i < N; i++) {
      let k = 0, a = 0, b = 0, vx = NaN, vy = NaN;
      for (const [X, Y] of I) {
        if (Number.isNaN(X.p[i]) || Number.isNaN(Y.p[i])) continue;
        k++; a += X.met[i]; b += Y.met[i];
        if (!(lx ? X.v[i] >= vx : X.v[i] <= vx)) vx = X.v[i];
        if (!(ly ? Y.v[i] >= vy : Y.v[i] <= vy)) vy = Y.v[i];
      }
      c.ok[i] = k >= 5 ? 1 : 0; c.found[i] = c.both[i] = 0; c.ax[i] = c.ay[i] = NaN;
      if (!c.ok[i]) continue;
      c.ax[i] = a / k; c.ay[i] = b / k; c.vx[i] = vx; c.vy[i] = vy;
      c.found[i] = a / k + b / k >= 1 - 1e-9 ? 1 : 0; c.both[i] = a > 0 && b > 0 ? 1 : 0; c.any[i] = a > 0 || b > 0 ? 1 : 0;
    }
  },

  // By year: a hazard occurs in a year with more days beyond its threshold than three in four reference years had.
  // c.years holds, for each year, the number of hazards that occur (0, 1 or 2).
  occ(c, S) {
    const years = Y1 - Y0 + 1;
    const occurs = [c.X, c.Y].map(I => {
      const days = new Float64Array(years);
      for (let i = 0; i < N; i++) if (c.ok[i]) days[YEAR[i] - Y0] += I.met[i];
      const limit = quantile(Float64Array.from(days.slice(S.ref[0] - Y0, S.ref[1] - Y0 + 1)).sort(), 0.75);
      return Array.from(days, d => d > limit ? 1 : 0);
    });
    c.years = occurs[0].map((x, k) => x + occurs[1][k]);
  },
};
// Minimum duration (S.mindur, 3 days when the page opens) applies to the heatwave and the cold wave: a day of either counts as
// beyond its threshold only inside a run of at least S.mindur such days. The other hazards take no minimum duration.
// day: each day beyond the threshold on its own, before the minimum duration, which step 2's picture draws.
const RUN_HZ = ['heat', 'cold'];
function inRuns(met, m) {
  const out = Uint8Array.from(met); if (m <= 1) return out;
  for (let i = 0, n = met.length; i < n;) { if (!met[i]) { i++; continue; } let j = i; while (j < n && met[j]) j++; if (j - i < m) out.fill(0, i, j); i = j; }
  return out;
}
const withRuns = (I, hz, S) => S.mindur > 1 && RUN_HZ.includes(hz) ? { ...I, met: inRuns(I.met, S.mindur), day: I.met } : I;
// The two hazards of a set-up S, combined by its family.
function combine(S) {
  const X = withRuns(indicator(S.st, S.hx, S.catx, S.qx, S.ux, S), S.hx, S), Y = withRuns(indicator(S.st, S.hy, S.caty, S.qy, S.uy, S), S.hy, S);
  const c = { X, Y, ok: new Uint8Array(N), found: new Uint8Array(N), both: new Uint8Array(N), any: new Uint8Array(N), ax: new Float64Array(N).fill(NaN), ay: new Float64Array(N).fill(NaN),
    axis: [`${HAZ[S.hx].label} (cumulative probability)`, `${HAZ[S.hy].label} (cumulative probability)`] };
  for (let i = 0; i < N; i++) if (!Number.isNaN(X.p[i]) && !Number.isNaN(Y.p[i])) { c.ok[i] = 1; c.ax[i] = X.p[i]; c.ay[i] = Y.p[i]; c.both[i] = X.met[i] & Y.met[i]; c.any[i] = X.met[i] | Y.met[i]; }
  FAMILY[S.fam](c, S);
  return c;
}
