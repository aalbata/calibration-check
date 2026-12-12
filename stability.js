/*
 * Optional assessment of how stable a decision of the calibration check is. It is
 * exploratory: it is not part of the decision procedure of the article, it was not
 * evaluated there, and it leaves the result of TC.analyze unchanged. It resamples the
 * development periods and the first deployment period to show what sampling variation
 * can do to each answer, and repeats the procedure under small changes of its inputs.
 * Needs calibration.js. Runs in a browser (global Stability) and in Node (module.exports).
 */
(function (root, factory) {
  if (typeof module === "object" && module.exports) {
    module.exports = factory(require("./calibration.js"));
  } else {
    root.Stability = factory(root.TC);
  }
})(typeof self !== "undefined" ? self : this, function (TC) {
  "use strict";

  // Number of resamples and seed of the bootstrap in the article.
  var RESAMPLES = 2000, SEED = 20260829;
  // Error allowed on each side of a 95% interval.
  var SIDE = 0.025;
  // Fewest independent samples of each class that a compared period needs.
  var FEWEST = 10;
  // A warning appears when a class of a compared period counts as fewer than FEW independent
  // samples, or when at most RARE of them lie in bins that mostly hold the other class.
  var FEW = 20, RARE = 10;
  // Grid of log temperatures for the refits in the resamples, over the range of
  // TC.fitTemperature.
  var LOG_T_BOUND = 3, GRID_STEPS = 172;
  // Penalty of TC.fitLogistic, 1 / C.
  var RIDGE = 1e-6;

  /* Whole numbers from 0 to 2^32 - 1 from the generator sfc32. */
  function generator(seed) {
    var a = 0x9e3779b9 | 0, b = 0x243f6a88 | 0, c = seed | 0, d = 1;
    function next() {
      var t = (((a + b) | 0) + d) | 0;
      d = (d + 1) | 0;
      a = b ^ (b >>> 9);
      b = (c + (c << 3)) | 0;
      c = (((c << 21) | (c >>> 11)) + t) | 0;
      return t >>> 0;
    }
    for (var i = 0; i < 20; i++) next();
    return next;
  }

  /*
   * Cluster names of the rows of a CSV file, or null when the file has neither a cluster
   * nor a family column. The column takes the place of the role column in a second pass of
   * TC.parseCsv, so that both passes keep the same rows. An empty cell leaves a sample on
   * its own, and so does a family name of a benign sample, as in the article.
   */
  function readClusters(text) {
    var body = text.replace(/\r\n?/g, "\n").replace(/^\s*\n/, "");
    var end = body.indexOf("\n"), head = end < 0 ? body : body.slice(0, end);
    var sep = head.indexOf("\t") >= 0 ? "\t" : head.indexOf(";") >= 0 && head.indexOf(",") < 0 ? ";" : ",";
    var cells = [""], quoted = false;
    for (var i = 0; i < head.length; i++) {
      if (head[i] === '"') quoted = !quoted;
      if (head[i] === sep && !quoted) cells.push(""); else cells[cells.length - 1] += head[i];
    }
    var names = cells.map(function (c) { return c.trim().replace(/^"(.*)"$/, "$1").trim().toLowerCase(); });
    var column = names.indexOf("cluster") >= 0 ? "cluster" : "family", at = names.indexOf(column);
    if (at < 0) return null;
    names.forEach(function (n, i) { if (n === "role") cells[i] = "unused"; });
    cells[at] = "role";
    var periods = new Map();
    TC.parseCsv(cells.join(sep) + body.slice(head.length)).rows.forEach(function (r) {
      if (!periods.has(r.period)) periods.set(r.period, []);
      periods.get(r.period).push(column === "family" && r.y === 0 ? "" : r.role);
    });
    return { column: column, periods: periods };
  }

  /* Output of a calibration map at a score, with the operations of TC.fitMap. */
  function output(name, params, z) {
    return TC.clip(TC.expit(name === "temperature" ? z / params.T
      : name === "platt" ? params.slope * z + params.intercept : z));
  }

  /*
   * For each of count periods, the position of the period on which the map in force was
   * refitted, or -1 for the deployed map, under the schedule of TC.runCadence.
   */
  function inForce(count, cadence, delta) {
    var out = [], current = -1;
    for (var k = 0; k < count; k++) {
      var j = k - 1 - delta;
      if (cadence > 0 && j >= 0 && k % cadence === 0) current = j;
      out.push(current);
    }
    return out;
  }

  /*
   * One period in score order, with the ends of its groups of tied outputs. Rounding can
   * exchange the outputs of two neighboring scores in their last digit, so the samples are
   * put in the order of the outputs of the deployed map and only then in that of the scores.
   */
  function sortPeriod(slot, name, params, number) {
    var n = slot.y.length, order = new Uint32Array(n), out = new Float64Array(n), i, sign = params.slope < 0 ? -1 : 1;
    for (i = 0; i < n; i++) { order[i] = i; out[i] = output(name, params, slot.z[i]); }
    order.sort(function (a, b) { return sign * (out[a] - out[b]) || slot.z[a] - slot.z[b]; });
    var P = { label: slot.label, n: n, z: new Float64Array(n), y: new Uint8Array(n), id: new Uint32Array(n),
              end: new Uint8Array(n), w: new Uint32Array(n).fill(1), falling: params.slope < 0,
              cw: new Float64Array(n + 1), cp: new Float64Array(n + 1), auc: NaN, prevalence: NaN };
    for (i = 0; i < n; i++) {
      P.z[i] = slot.z[order[i]];
      P.y[i] = slot.y[order[i]];
      P.id[i] = number(order[i]);
    }
    for (i = 0; i < n; i++) P.end[i] = i + 1 < n && out[order[i + 1]] === out[order[i]] ? 0 : 1;
    return P;
  }

  /*
   * Cumulative weights of a period in score order, its weighted AUC and malware share. A
   * group of tied outputs adds its malware weight times the benign weight below it and half
   * of the benign weight within it.
   */
  function accumulate(P) {
    var n = P.n, y = P.y, w = P.w, end = P.end, cw = P.cw, cp = P.cp;
    var all = 0, pos = 0, posBefore = 0, negBefore = 0, pairs = 0;
    for (var i = 0; i < n; i++) {
      all += w[i];
      pos += w[i] * y[i];
      cw[i + 1] = all;
      cp[i + 1] = pos;
      if (end[i]) {
        pairs += (pos - posBefore) * 0.5 * (negBefore + all - pos);
        posBefore = pos;
        negBefore = all - pos;
      }
    }
    P.prevalence = pos / all;
    P.auc = pairs / (pos * (all - pos));
    if (P.falling) P.auc = 1 - P.auc;
    return pos > 0 && pos < all;
  }

  /*
   * First and last position of every bin in the score order of a period. All maps are
   * monotone in the score, so the samples of a bin are neighbors.
   */
  function binRanges(P, name, params, edges) {
    var last = edges.length, falling = params.slope < 0;
    var lo = new Uint32Array(last + 1), hi = new Uint32Array(last + 1);
    for (var e = 0; e < last; e++) {
      var a = 0, b = P.n;
      while (a < b) {
        var m = (a + b) >> 1;
        if ((output(name, params, P.z[m]) <= edges[e]) !== falling) a = m + 1; else b = m;
      }
      if (falling) { lo[e] = a; hi[e + 1] = a; } else { hi[e] = a; lo[e + 1] = a; }
    }
    if (falling) hi[0] = P.n; else hi[last] = P.n;
    return { lo: lo, hi: hi };
  }

  /* Debiased squared calibration error of TC.dsce before flooring, from cumulative weights. */
  function weightedDsce(P, ranges, values) {
    var all = P.cw[P.n], sum = 0;
    for (var b = 0; b < values.length; b++) {
      var c = P.cw[ranges.hi[b]] - P.cw[ranges.lo[b]];
      if (c <= 1) continue;
      var yb = (P.cp[ranges.hi[b]] - P.cp[ranges.lo[b]]) / c, gap = values[b] - yb;
      sum += c / all * (gap * gap - yb * (1 - yb) / (c - 1));
    }
    return sum;
  }

  /*
   * Temperature fitted to the weighted samples of a period with the golden-section search of
   * TC.fitTemperature, read at the nearest points of a grid until the bracket is short. The
   * lowest grid point nearby is then refined by a parabola through its two neighbors. The
   * log loss of every sample is tabulated once for each grid point that a search reaches.
   */
  function refitTemperature(P) {
    var step = 2 * LOG_T_BOUND / GRID_STEPS, sums = [];
    P.loss = P.loss || [];
    function sum(g) {
      var i;
      if (sums[g] !== undefined) return sums[g];
      if (!P.loss[g]) {
        var params = { T: Math.exp(g * step - LOG_T_BOUND) }, column = new Float32Array(P.n);
        for (i = 0; i < P.n; i++) {
          var p = output("temperature", params, P.z[i]);
          column[i] = -Math.log(P.y[i] ? p : 1 - p);
        }
        P.loss[g] = column;
      }
      var loss = P.loss[g], s = 0;
      for (i = 0; i < P.n; i++) s += P.w[i] * loss[i];
      sums[g] = s;
      return s;
    }
    var gr = (Math.sqrt(5) - 1) / 2, lo = 0, hi = GRID_STEPS, c = hi - gr * (hi - lo), d = lo + gr * (hi - lo);
    while (hi - lo > 4) {
      if (sum(Math.round(c)) < sum(Math.round(d))) { hi = d; d = c; c = hi - gr * (hi - lo); }
      else { lo = c; c = d; d = lo + gr * (hi - lo); }
    }
    var best = Math.round((lo + hi) / 2), shift = 0;
    while (best > 0 && sum(best - 1) < sum(best)) best -= 1;
    while (best < GRID_STEPS && sum(best + 1) < sum(best)) best += 1;
    if (best > 0 && best < GRID_STEPS) {
      var left = sum(best - 1), right = sum(best + 1), bend = left - 2 * sum(best) + right;
      if (bend > 0) shift = 0.5 * (left - right) / bend;
    }
    return { T: Math.exp((best + shift) * step - LOG_T_BOUND) };
  }

  /* Weighted form of TC.fitLogistic, started from the fit on the original samples. */
  function refitPlatt(P, start) {
    var a0 = start.slope, b0 = start.intercept, da = 0, db = 0, lowest = Infinity;
    for (var it = 0; it < 100; it++) {
      var a = a0 - da, b = b0 - db;
      var loss = 0.5 * RIDGE * a * a, ga = RIDGE * a, gb = 0, haa = RIDGE, hab = 0, hbb = 0;
      for (var i = 0; i < P.n; i++) {
        var w = P.w[i];
        if (!w) continue;
        var x = P.z[i], t = a * x + b, e = Math.exp(-Math.abs(t)), p = t >= 0 ? 1 / (1 + e) : e / (1 + e);
        loss += w * ((t > 0 ? t : 0) + Math.log1p(e) - P.y[i] * t);
        var res = w * (p - P.y[i]), v = w * p * (1 - p);
        ga += res * x; gb += res;
        haa += v * x * x; hab += v * x; hbb += v;
      }
      if (loss > lowest) { da /= 2; db /= 2; if (Math.abs(da) + Math.abs(db) < 1e-12) break; continue; }
      var gain = lowest - loss, det = haa * hbb - hab * hab;
      a0 = a; b0 = b; lowest = loss;
      if (!(det > 0) || gain < 1e-12 * (1 + loss)) break;
      da = (hbb * ga - hab * gb) / det;
      db = (haa * gb - hab * ga) / det;
    }
    return { slope: a0, intercept: b0 };
  }

  /*
   * Interval for the largest of several differences. The lower limit uses limits that hold
   * for all differences at once. The upper limit needs no such allowance, because the
   * largest difference lies below a value only when every difference does. errors(m, out)
   * writes the resampled minus the original difference m to out, one value per resample.
   */
  function largestDifference(count, estimate, errors, total, lowSide, highSide) {
    var one = new Float64Array(total), top = new Float64Array(total).fill(-Infinity), scale = [];
    var low = -Infinity, high = -Infinity, m, r, v;
    for (m = 0; m < count; m++) {
      var ss = 0, least = Infinity;
      errors(m, one);
      for (r = 0; r < total; r++) {
        v = one[r];
        ss += v * v;
        if (v < least) least = v;
      }
      scale.push(Math.sqrt(ss / (total - 1)));
      if (scale[m] > 0) for (r = 0; r < total; r++) {
        v = one[r] / scale[m];
        if (v > top[r]) top[r] = v;
      }
      // The quantile is at least the smallest error, so most differences need no sorting.
      if (estimate(m) - least > high) high = Math.max(high, estimate(m) - TC.quantile(one.sort(), highSide));
    }
    top.sort();
    var factor = top[0] === -Infinity ? 0 : TC.quantile(top, 1 - lowSide);
    for (m = 0; m < count; m++) low = Math.max(low, estimate(m) - factor * scale[m]);
    return { low: low, high: high };
  }

  /* Interval for the smallest of several differences, with the roles of the sides exchanged. */
  function smallestDifference(count, estimate, errors, total, lowSide, highSide) {
    var r = largestDifference(count, function (m) { return -estimate(m); }, function (m, out) {
      errors(m, out);
      for (var i = 0; i < total; i++) out[i] = -out[i];
    }, total, highSide, lowSide);
    return { low: -r.high, high: -r.low };
  }

  /* Writes a minus b to out, one value per resample. */
  function subtract(out, a, b) {
    for (var r = 0; r < out.length; r++) out[r] = a[r] - b[r];
  }

  /* Deviations of the resampled values from their mean. */
  function centered(list) {
    var mean = 0, r;
    for (r = 0; r < list.length; r++) mean += list[r] / list.length;
    return list.map(function (v) { return v - mean; });
  }

  /*
   * Interval for the AUC of the last period minus the lowest AUC of the others. auc holds the
   * original values, draws the resampled values, and sizes the number of samples, with one
   * entry for each period. The limits are calculated from the AUC values and from their
   * log-odds, and the wider ones apply. The former can be too narrow when a class has few
   * samples, and the latter when the last AUC is the higher one. For the log-odds, an AUC is
   * kept away from 0 and 1 by the weight of half a sample.
   */
  function aucLimits(auc, draws, sizes) {
    var K = auc.length - 1;
    function limits(value, sample) {
      var error = sample.map(centered);
      return largestDifference(K, function (k) { return value[K] - value[k]; },
        function (k, out) { subtract(out, error[K], error[k]); }, draws[0].length, SIDE, SIDE);
    }
    function odds(t) {
      var margin = 0.5 / sizes[t];
      return function (v) { return TC.logit(Math.min(Math.max(v, margin), 1 - margin)); };
    }
    var scaled = auc.map(function (v, t) { return odds(t)(v); });
    var lowest = Math.min.apply(null, scaled.slice(0, K));
    function back(difference) { return TC.expit(lowest + difference) - TC.expit(lowest); }
    var usual = limits(auc, draws), other = limits(scaled, draws.map(function (d, t) { return d.map(odds(t)); }));
    other = { low: back(other.low), high: back(other.high) };
    return { low: Math.min(usual.low, other.low), high: Math.max(usual.high, other.high), fromValues: usual, fromOdds: other };
  }

  /*
   * Independent samples or clusters of one class in a period, and the number of clusters of
   * equal size that they count as, which is smaller when some clusters hold more samples.
   */
  function unitsOf(P, y) {
    var size = new Map(), n = 0, squares = 0;
    for (var i = 0; i < P.n; i++) {
      if (P.y[i] !== y) continue;
      n += 1;
      size.set(P.id[i], (size.get(P.id[i]) || 0) + 1);
    }
    size.forEach(function (v) { squares += v * v; });
    return { label: P.label, className: y ? "malware" : "benign", units: size.size, effective: n * n / squares };
  }

  /* Independent samples or clusters of a period in the bins that mostly hold the other class. */
  function rareUnits(P, ranges) {
    var ids = new Set();
    ranges.lo.forEach(function (lo, b) {
      var hi = ranges.hi[b], pos = 0, i;
      for (i = lo; i < hi; i++) pos += P.y[i];
      var rare = 2 * pos < hi - lo ? 1 : 0;
      for (i = lo; i < hi; i++) if (P.y[i] === rare) ids.add(P.id[i]);
    });
    return ids.size;
  }

  /*
   * Lowest average development DSCE of the schedules that refit at least once. A schedule
   * without a refit within the development periods repeats the value of no refits. Without
   * any refit this is the value of no refits itself.
   */
  function lowestWithRefits(result) {
    var list = result.backtest.filter(function (b) { return b.refits > 0; });
    return list.length ? Math.min.apply(null, list.map(function (b) { return b.devAutDsce; })) : result.devAutDsce;
  }

  /* Why a result cannot be assessed, or an empty string. */
  function unavailable(result) {
    var action = result.decision.action;
    if (!result.dep.length || action === "insufficient") {
      return "The procedure did not reach a recommended action with these data, so there is no decision to assess.";
    }
    return "";
  }

  /*
   * The same data with the scores negated and the classes exchanged. The AUC, the calibration
   * errors and the distances in log-odds keep their values, except that a sample on a bin edge
   * moves to the bin on the other side of the edge.
   */
  function mirrored(data) {
    function turn(s) {
      return { label: s.label, z: s.z.map(function (v) { return -v; }), y: s.y.map(function (v) { return 1 - v; }) };
    }
    return { calib: turn(data.calib), dev: data.dev.map(turn), dep: data.dep.slice(0, 1).map(turn) };
  }

  /*
   * Prepares the assessment of one result of TC.analyze. options = { smallSpread, auto,
   * clusters, resamples, seed }, where auto states that the map was chosen on the
   * development data and clusters comes from readClusters. The returned job draws resamples
   * in step(milliseconds) until done() is true; finish() gives the summary. original, draws
   * and sizes hold the compared values and the samples of each compared period for checks.
   */
  function start(data, result, options) {
    options = options || {};
    var reason = unavailable(result);
    if (reason) throw new Error(reason);
    var total = options.resamples || RESAMPLES, seed = options.seed == null ? SEED : options.seed;
    var next = generator(seed), cut = options.smallSpread, delta = result.delta;
    var name = result.selected, refittable = result.refittable, K = data.dev.length;
    var slots = data.dev.concat(data.dep.slice(0, 1)), clusters = options.clusters || null;
    var all = slots.map(function (s, t) { return t; }), dev = all.slice(0, K);

    // Cluster numbers: one for each named cluster and one for each sample without a name.
    var numbers = 0, named = new Map();
    function numberer(label) {
      var names = clusters ? clusters.periods.get(label) : null;
      return function (row) {
        if (!names || !names[row]) return numbers++;
        if (!named.has(names[row])) named.set(names[row], numbers++);
        return named.get(names[row]);
      };
    }

    // Deployed maps of the three families, each with the bins of its own fit-window outputs.
    var maps = {};
    (options.auto ? TC.FAMILIES : [name]).forEach(function (f) {
      var map = TC.fitMap(f, data.calib.z, data.calib.y);
      maps[f] = { params: map.params, bins: TC.makeBinning(map.predict(data.calib.z), 15) };
    });
    var edges = maps[name].bins.edges, values = maps[name].bins.values;
    var periods = slots.map(function (s) { return sortPeriod(s, name, maps[name].params, numberer(s.label)); });
    var units = [], sizes = periods.map(function (P) { return P.n; });
    periods.forEach(function (P) { units.push(unitsOf(P, 1), unitsOf(P, 0)); });
    var short = units.filter(function (u) { return u.units < FEWEST; });
    if (short.length) {
      var grouped = clusters && (short[0].className === "malware" || clusters.column === "cluster");
      throw new Error("Resampling needs at least " + FEWEST + " independent samples of each class in every development " +
        "period and in the first deployment period. Period " + short[0].label + " has " +
        counted(short[0].units, "independent " + short[0].className + " sample") +
        (grouped ? ", where the samples of one group count as one" : "") + ".");
    }

    // Bins of every period under the deployed maps and under the refits on earlier periods.
    var devRanges = {};
    Object.keys(maps).forEach(function (f) {
      devRanges[f] = periods.map(function (P) { return binRanges(P, f, maps[f].params, maps[f].bins.edges); });
    });
    var fits = [], pairs = [], pairAt = new Map();
    [1, 2, 3].forEach(function (c) {
      inForce(K, refittable ? c : 0, delta).forEach(function (j, k) {
        if (j < 0 || pairAt.has(k * K + j)) return;
        pairAt.set(k * K + j, pairs.length);
        pairs.push({ k: k, j: j });
        if (!fits[j]) fits[j] = TC.fitMap(name, data.dev[j].z, data.dev[j].y).params;
      });
    });

    // Values on the original samples.
    periods.forEach(accumulate);
    var base = {
      auc: periods.map(function (P) { return P.auc; }),
      odds: periods.map(function (P) { return TC.logit(P.prevalence); }),
      share: periods.map(function (P) { return P.prevalence; }),
      dsce: periods.map(function (P, t) { return weightedDsce(P, devRanges[name][t], values); }),
      refit: new Map(), choice: {}
    };
    function baseRefit(k, j) {
      if (!base.refit.has(k * K + j)) {
        base.refit.set(k * K + j, weightedDsce(periods[k], binRanges(periods[k], name, fits[j], edges), values));
      }
      return base.refit.get(k * K + j);
    }
    Object.keys(maps).forEach(function (f) {
      base.choice[f] = dev.map(function (k) { return weightedDsce(periods[k], devRanges[f][k], maps[f].bins.values); });
    });

    /* Average development DSCE for each refit interval, 0 for no refits, over the kept periods. */
    function averages(keep, dsce, refit, floor) {
      return [0, 1, 2, 3].map(function (c) {
        var force = inForce(keep.length, refittable ? c : 0, delta);
        return TC.aut(keep.map(function (k, i) {
          var v = force[i] < 0 ? dsce(k) : refit(k, keep[force[i]]);
          return floor ? Math.max(v, 0) : v;
        }));
      });
    }

    /* The published rule, TC.decide, applied to given values of the compared quantities. */
    function decide(keep, auc, share, dsce, refit) {
      var average = averages(keep, dsce, refit, true), best = 1;
      [2, 3].forEach(function (c) { if (average[c] < average[best]) best = c; });
      function row(t) {
        return { label: slots[t].label, auc: auc(t), prevalence: share(t), dsce: Math.max(dsce(t), 0), estimable: true };
      }
      return { average: average, best: best, decision: TC.decide({
        delta: delta, selected: name, calib: { prevalence: result.calib.prevalence }, backtest: [],
        dev: keep.map(row), dep: [row(K)], devAutDsce: average[0], cStar: best, cStarDevAutDsce: average[best]
      }, { smallSpread: cut }) };
    }
    function at(list) { return function (t) { return list[t]; }; }
    function decideOriginal(keep) { return decide(keep, at(base.auc), at(base.share), at(base.dsce), baseRefit); }

    // The values on the original samples must be those of TC.analyze.
    var same = decideOriginal(dev), largest = 0;
    function compare(a, b) { largest = Math.max(largest, Math.abs(a - b)); }
    result.dev.concat(result.dep[0]).forEach(function (d, t) {
      compare(d.auc, base.auc[t]); compare(d.dsce, Math.max(base.dsce[t], 0)); compare(d.prevalence, base.share[t]);
    });
    compare(result.devAutDsce, same.average[0]);
    compare(result.cStarDevAutDsce, same.average[same.best]);
    if (!(largest < 1e-9) || same.decision.action !== result.decision.action) {
      throw new Error("The values shown above could not be reproduced, so no stability results are shown.");
    }

    // The procedure with one development period left out at a time.
    var leftOut = K < 2 ? [] : dev.map(function (omit) {
      var d = decideOriginal(dev.filter(function (k) { return k !== omit; })).decision;
      return { label: slots[omit].label, action: d.action };
    });

    // Resampled values, one array for each compared quantity.
    function store() { return new Float64Array(total); }
    var draws = { auc: all.map(store), odds: all.map(store), dsce: all.map(store), refit: pairs.map(store), choice: {} };
    Object.keys(maps).forEach(function (f) { if (f !== name) draws.choice[f] = dev.map(store); });
    var weight = new Uint32Array(numbers), made = 0, redrawn = 0;

    function resample(r) {
      var usable = false;
      while (!usable) {
        weight.fill(0);
        for (var i = 0; i < numbers; i++) weight[Math.floor(next() * numbers / 4294967296)] += 1;
        usable = true;
        for (var t = 0; t < periods.length; t++) {
          var P = periods[t], w = P.w, id = P.id;
          for (var s = 0; s < P.n; s++) w[s] = weight[id[s]];
          usable = accumulate(P) && usable;
        }
        if (!usable) redrawn += 1;
      }
      periods.forEach(function (P, k) {
        draws.auc[k][r] = P.auc;
        draws.odds[k][r] = TC.logit(P.prevalence);
        draws.dsce[k][r] = weightedDsce(P, devRanges[name][k], values);
        if (k < K) Object.keys(draws.choice).forEach(function (f) {
          draws.choice[f][k][r] = weightedDsce(P, devRanges[f][k], maps[f].bins.values);
        });
      });
      var refits = fits.map(function (p, j) {
        return name === "platt" ? refitPlatt(periods[j], p) : refitTemperature(periods[j]);
      });
      pairs.forEach(function (q, m) {
        draws.refit[m][r] = weightedDsce(periods[q.k], binRanges(periods[q.k], name, refits[q.j], edges), values);
      });
    }

    function step(milliseconds) {
      var until = Date.now() + milliseconds;
      do {
        if (made < total) { resample(made); made += 1; }
      } while (made < total && Date.now() < until);
      return made;
    }

    function finish() {
      if (made < total) throw new Error("The resamples are not complete.");
      var err = { auc: draws.auc.map(centered), odds: draws.odds.map(centered), dsce: draws.dsce.map(centered),
                  refit: draws.refit.map(centered), choice: {} };
      Object.keys(draws.choice).forEach(function (f) { err.choice[f] = draws.choice[f].map(centered); });

      /* Recommended action and chosen map in every resample. */
      var actions = new Map(), chosen = 0;
      for (var r = 0; r < total; r++) {
        var shifted = function (list, e) { return function (t) { return list[t] + e[t][r]; }; };
        var d = decide(dev, shifted(base.auc, err.auc), function (t) { return TC.expit(base.odds[t] + err.odds[t][r]); },
          shifted(base.dsce, err.dsce),
          function (k, j) { return baseRefit(k, j) + err.refit[pairAt.get(k * K + j)][r]; }).decision;
        if (!actions.has(d.action)) actions.set(d.action, { action: d.action, count: 0 });
        actions.get(d.action).count += 1;
        if (options.auto) {
          var lowest = Infinity, pick = null;
          TC.FAMILIES.forEach(function (f) {
            var e = f === name ? err.dsce : err.choice[f];
            var v = TC.aut(dev.map(function (k) { return Math.max(base.choice[f][k] + e[k][r], 0); }));
            if (v < lowest) { lowest = v; pick = f; }
          });
          if (pick === name) chosen += 1;
        }
      }
      var shares = Array.from(actions.values()).map(function (a) {
        return { action: a.action, count: a.count, same: a.action === result.decision.action };
      }).sort(function (a, b) { return b.count - a.count; });

      var questions = readQuestions(err);
      var turned = TC.analyze(mirrored(data), { delta: delta, family: name, smallSpread: cut });
      var onEdge = 0, compared = 0;
      periods.forEach(function (P) {
        compared += P.n;
        for (var i = 0; i < P.n; i++) if (edges.indexOf(output(name, maps[name].params, P.z[i])) >= 0) onEdge += 1;
      });
      return {
        seed: seed, resamples: total, redrawn: redrawn, action: result.decision.action, developmentPeriods: K,
        resolved: questions.every(function (q) { return q.resolved; }),
        questions: questions, shares: shares, leftOut: leftOut,
        refits: pairs.length > 0,
        edgeRule: { action: turned.decision.action, onEdge: onEdge / compared,
                    gain: turned.devAutDsce - lowestWithRefits(turned), usualGain: result.devAutDsce - lowestWithRefits(result) },
        mapChoice: options.auto ? { selected: name, count: chosen } : null,
        clusters: { column: clusters ? clusters.column : null, named: named.size, single: numbers - named.size },
        warnings: warnings()
      };
    }

    /* Conditions under which the intervals can be too narrow. */
    function warnings() {
      var out = [];
      function add(text, items) {
        if (items.length) {
          out.push("In these periods " + text + ": " + items.slice(0, 5).join(", ") +
            (items.length > 5 ? " and " + (items.length - 5) + " more" : "") + ".");
        }
      }
      function label(P) { return P.label; }
      function apart(P, t) { return base.auc[t] === 0 || base.auc[t] === 1; }
      add("the scores separate the classes completely, so the AUC is the same in every resample",
        periods.filter(apart).map(label));
      add("at most " + RARE + " independent samples lie in bins that mostly hold the other class, so the resamples show " +
        "little of the possible variation", periods.filter(function (P, t) {
          return !apart(P, t) && rareUnits(P, devRanges[name][t]) <= RARE;
        }).map(label));
      add("a class counts as fewer than " + FEW + " independent samples, because it is small or because a few groups hold " +
        "most of it", units.filter(function (u) { return u.effective < FEW; }).map(function (u) {
          return u.label + " (" + u.className + ", " + TC.fmt(u.effective, 1) + ")";
        }));
      return out;
    }

    /* The comparisons behind each question that the published procedure reached. */
    function readQuestions(err) {
      var out = [], first = result.dep[0], steps = result.decision.steps;
      // The interval is widened to hold the printed difference, which can lie outside it when
      // an estimated calibration error below zero is printed as zero.
      function part(id, names, left, right, digits, interval) {
        return { id: id, names: names, left: left, right: right, digits: digits, difference: left - right,
                 low: Math.min(interval.low, left - right), high: Math.max(interval.high, left - right),
                 nearTie: TC.fmt(left, digits) === TC.fmt(right, digits) };
      }
      function add(answer, resolved, parts) {
        out.push({ number: out.length + 1, question: steps[out.length].question, answer: answer,
                   resolved: resolved, parts: parts });
      }

      // Question 1: first deployment period against the lowest development period.
      var minAuc = Math.min.apply(null, dev.map(at(base.auc)));
      var q1 = part("auc", ["AUC of " + first.label, "the lowest development AUC"], first.auc, minAuc, 4,
        aucLimits(base.auc, draws.auc, sizes));
      add(steps[0].answer, steps[0].answer ? q1.high < 0 : q1.low >= 0, [q1]);
      if (steps.length < 2) return out;

      // Question 2: refit gain on the development periods, or an error above their range.
      var parts = [], refits = [1, 2, 3].filter(function (c) {
        return refittable && inForce(K, c, delta).some(function (j) { return j >= 0; });
      });
      if (refits.length) {
        var plain = averages(dev, at(base.dsce), baseRefit, false);
        var spread = refits.map(function (c) {
          var force = inForce(K, c, delta), out = new Float64Array(total);
          for (var r = 0; r < total; r++) {
            out[r] = TC.aut(dev.map(function (k) {
              return force[k] < 0 ? 0 : err.dsce[k][r] - err.refit[pairAt.get(k * K + force[k])][r];
            }));
          }
          return out;
        });
        parts.push(part("gain", ["average development DSCE without refits", "the lowest average with refits"],
          result.devAutDsce, lowestWithRefits(result), 5,
          largestDifference(refits.length, function (m) { return plain[0] - plain[refits[m]]; },
            function (m, out) { out.set(spread[m]); }, total, SIDE, SIDE)));
      }
      var maxDsce = Math.max.apply(null, result.dev.map(function (d) { return d.dsce; }));
      parts.push(part("level", ["DSCE of " + first.label, "the highest development DSCE"], first.dsce, maxDsce, 5,
        smallestDifference(K, function (k) { return base.dsce[K] - base.dsce[k]; },
          function (k, out) { subtract(out, err.dsce[K], err.dsce[k]); }, total, SIDE, SIDE)));
      add(steps[1].answer, steps[1].answer
        ? parts.some(function (p) { return p.low > 0; })
        : parts.every(function (p) { return p.high <= 0; }), parts);
      if (steps.length < 3) return out;

      // Question 3: prevalence gap to the calibration window against the development spread.
      var calibOdds = TC.logit(result.calib.prevalence), gap = base.odds[K] - calibOdds, ordered = [];
      dev.forEach(function (a) { dev.forEach(function (b) { if (a !== b) ordered.push([a, b]); }); });
      if (!ordered.length) ordered.push([0, 0]);
      var side = [1, -1].map(function (sign) {
        return smallestDifference(ordered.length,
          function (m) { return sign * gap - (base.odds[ordered[m][0]] - base.odds[ordered[m][1]]); },
          function (m, out) {
            var own = err.odds[K];
            subtract(out, err.odds[ordered[m][1]], err.odds[ordered[m][0]]);
            for (var r = 0; r < total; r++) out[r] += sign * own[r];
          }, total, SIDE / 2, SIDE);
      });
      var devOdds = dev.map(at(base.odds));
      var q3 = part("gap", ["log-odds gap between the calibration window and " + first.label, "the development spread"],
        Math.abs(gap), Math.max.apply(null, devOdds) - Math.min.apply(null, devOdds), 2,
        { low: Math.max(side[0].low, side[1].low), high: Math.max(side[0].high, side[1].high) });
      add(steps[2].answer, steps[2].answer ? q3.low > 0 : q3.high <= 0, [q3]);
      if (steps.length < 4 || steps[3].answer === null) return out;

      // Question 4: prevalence spread over all compared periods against the cut point.
      var every = [];
      all.forEach(function (a) { all.forEach(function (b) { if (a !== b) every.push([a, b]); }); });
      var range = largestDifference(every.length,
        function (m) { return base.odds[every[m][0]] - base.odds[every[m][1]]; },
        function (m, out) { subtract(out, err.odds[every[m][0]], err.odds[every[m][1]]); }, total, SIDE, SIDE);
      var q4 = part("spread", ["log-odds spread over the development periods and " + first.label, "the cut point"],
        Math.max.apply(null, base.odds) - Math.min.apply(null, base.odds), cut, 2,
        { low: range.low - cut, high: range.high - cut });
      add(steps[3].answer, steps[3].answer ? q4.high <= 0 : q4.low > 0, [q4]);
      return out;
    }

    return { total: total, step: step, done: function () { return made >= total; }, finish: finish,
             original: base, draws: draws, sizes: sizes };
  }

  /* The whole assessment in one call. */
  function assess(data, result, options) {
    var job = start(data, result, options);
    while (!job.done()) job.step(1000);
    return job.finish();
  }

  var ACTION_NAME = {
    "retrain": "retrain the scorer", "none": "no routine refresh", "refit-selected": "refit the selected map",
    "no-map": "refit called for, but no map is fitted", "undetermined": "no action, because the cut point is missing",
    "refit-intercept": "refit the intercept", "slope-only": "slope-only refits"
  };

  function whole(n) { return n.toLocaleString("en-US"); }
  function counted(n, noun) { return whole(n) + " " + noun + (n === 1 ? "" : "s"); }

  /* A value with the digits of the page, or with two significant digits when it prints as zero. */
  function show(x, digits) {
    var s = TC.fmt(x, digits);
    return Number(s) === 0 && x !== 0 ? x.toPrecision(2) : s;
  }

  /* "a", "a and b" or "a, b and c". */
  function inWords(list) {
    return list.length < 2 ? list.join("") : list.slice(0, -1).join(", ") + " and " + list[list.length - 1];
  }

  /* The summary of finish() in words, for the page. */
  function describe(s) {
    var open = s.questions.filter(function (q) { return !q.resolved; }).map(function (q) { return q.number; });
    var same = s.shares.filter(function (a) { return a.same; }).reduce(function (n, a) { return n + a.count; }, 0);
    var stopped = s.action === "undetermined" ? ["The procedure stopped at the missing cut point in ",
        ", so no action is recommended and the last question is not assessed. "]
      : s.action === "no-map" ? ["The procedure called for a refit, although no map is fitted, in ", ", so no action is recommended. "]
      : null;
    var warnings = s.warnings.slice(), word = stopped ? "outcome" : "action";
    if (!s.clusters.column) {
      warnings.unshift("The data name no malware families or other groups, so every sample was resampled on its own. " +
        "Samples of one malware family often resemble each other, and the variation can then be several times larger than shown.");
    }
    var reading = (stopped ? stopped[0] : "The recommended action was the same in ") + whole(same) + " of " + whole(s.resamples) +
      " resamples" + (stopped ? stopped[1] : ". ") + (open.length
        ? (open.length > 1 ? "The answers to questions " + inWords(open) + " are" : "The answer to question " + open[0] + " is") +
          " unresolved, so another sample of the same size could lead to a different " + word + "."
        : "Every answer that leads to this " + word + " is resolved, " + (s.warnings.length
          ? "but the intervals may be too narrow for the reasons given below."
          : s.clusters.column ? "so sampling variation alone is unlikely to change it."
          : "provided that the samples are independent of each other."));
    var questions = s.questions.map(function (q) {
      return { question: q.number + ". " + q.question, answer: q.answer, resolved: q.resolved, lines: q.parts.map(function (p) {
        var line = p.names[0] + " (" + TC.fmt(p.left, p.digits) + ") against " + p.names[1] + " (" + TC.fmt(p.right, p.digits) +
          "): difference " + show(p.difference, p.digits) + ", 95% interval " + show(p.low, p.digits) + " to " + show(p.high, p.digits);
        return line.charAt(0).toUpperCase() + line.slice(1) + ".";
      }) };
    });

    var changes = [], moved = s.leftOut.filter(function (l) { return l.action !== s.action; });
    changes.push(["One development period left out at a time",
      !s.leftOut.length ? "Not possible with a single development period."
        : !moved.length ? "Same outcome for each of the " + s.leftOut.length + " periods."
        : "Different outcome without " + inWords(moved.slice(0, 5).map(function (l) {
            return l.label + " (" + ACTION_NAME[l.action] + ")";
          })) + (moved.length > 5 ? ", and without " + (moved.length - 5) + " more" : "") + "."]);
    var compared = s.questions.some(function (q) { return q.parts.some(function (p) { return p.id === "gain"; }); });
    var gains = [s.edgeRule.usualGain, s.edgeRule.gain].map(function (g) { return show(g, 5); });
    changes.push(["Samples on a bin edge counted in the bin above the edge",
      (s.edgeRule.action === s.action ? "Same outcome. " : "Different outcome (" + ACTION_NAME[s.edgeRule.action] + "). ") +
      TC.fmt(100 * s.edgeRule.onEdge, 1) + "% of the compared samples lie on an edge" + (!compared ? "."
        : ". The difference made by refits in question 2 " + (gains[0] === gains[1] ? "stays at " + gains[0]
          : "is " + gains[1] + " instead of " + gains[0]) + ".")]);
    var ties = [];
    s.questions.forEach(function (q) { q.parts.forEach(function (p) { if (p.nearTie) ties.push(p); }); });
    changes.push(["Near ties at the printed precision", ties.length ? ties.map(function (p) {
      var line = p.names[0] + " and " + p.names[1] + (p.difference === 0 ? " are equal (" + TC.fmt(p.left, p.digits) + ")."
        : " both print as " + TC.fmt(p.left, p.digits) + " and differ by " + show(Math.abs(p.difference), p.digits) +
          ". The procedure compares the unrounded values.");
      return line.charAt(0).toUpperCase() + line.slice(1);
    }).join(" ") : "None of the compared values print alike."]);
    if (s.mapChoice) {
      changes.push(["Map chosen again in every resample", "Same map in " + whole(s.mapChoice.count) + " of " +
        whole(s.resamples) + " resamples. All other results keep the chosen map."]);
    }

    var notes = [whole(s.resamples) + " resamples with the fixed seed " + s.seed + ", so the same data give the same results " +
      "again. " + (s.refits ? "Every resample repeats the delayed refits. " : "") +
      "The calibration window, the deployed map and its bins stay fixed."];
    if (s.redrawn) notes.push("Resamples drawn again because a period held one class only: " + whole(s.redrawn) + ".");
    if (s.clusters.column) {
      notes.push((s.clusters.column === "family" ? "Malware samples" : "Samples") + " with the same value in the column " +
        s.clusters.column + " were resampled together (" + counted(s.clusters.named, "named group") + " and " +
        counted(s.clusters.single, "single sample") + ").");
    }
    if (s.questions[0].answer) {
      notes.push("If the periods did not differ at all, the first deployment period would still have the lowest AUC in about " +
        "one case in " + (s.developmentPeriods + 1) + ".");
    }
    notes.push("Intervals and counts describe sampling variation in the compared periods only. They do not cover label errors or " +
      "later changes in the population, and a count is not the probability that the action is right.");
    return {
      reading: reading, settled: !open.length && !stopped && !warnings.length, warnings: warnings,
      questions: questions, changes: changes, notes: notes,
      shares: s.shares.map(function (a) {
        return [ACTION_NAME[a.action] + (a.same ? " (as above)" : ""), whole(a.count), TC.fmt(100 * a.count / s.resamples, 2) + "%"];
      })
    };
  }

  /* Lines of the CSV export of a summary. */
  function exportLines(s) {
    function text(v) { return '"' + String(v).replace(/"/g, '""') + '"'; }
    var lines = ["assessment," + text("exploratory, not part of the procedure in the article and not evaluated there"),
                 "outcome," + s.action, "resolved," + (s.resolved ? 1 : 0), "resamples," + s.resamples, "seed," + s.seed,
                 "group_column," + (s.clusters.column || "none")];
    describe(s).warnings.forEach(function (w) { lines.push("warning," + text(w)); });
    lines.push("", "question,answer,resolved,value,reference,first,second,difference,interval_low,interval_high,near_tie");
    s.questions.forEach(function (q) {
      q.parts.forEach(function (p) {
        lines.push([q.number, q.answer ? "yes" : "no", q.resolved ? 1 : 0, text(p.names[0]), text(p.names[1]),
                    p.left, p.right, p.difference, p.low, p.high, p.nearTie ? 1 : 0].join(","));
      });
    });
    lines.push("", "outcome,resamples");
    s.shares.forEach(function (a) { lines.push(a.action + "," + a.count); });
    lines.push("", "development_period_left_out,outcome");
    s.leftOut.forEach(function (l) { lines.push(text(l.label) + "," + l.action); });
    lines.push("", "outcome_with_edges_in_the_bin_above," + s.edgeRule.action);
    if (s.refits) {
      lines.push("refit_gain," + s.edgeRule.usualGain, "refit_gain_with_edges_in_the_bin_above," + s.edgeRule.gain);
    }
    if (s.mapChoice) lines.push("resamples_choosing_" + s.mapChoice.selected + "," + s.mapChoice.count);
    return lines;
  }

  return {
    RESAMPLES: RESAMPLES, SEED: SEED, readClusters: readClusters, unavailable: unavailable,
    start: start, assess: assess, describe: describe, exportLines: exportLines,
    // Building blocks, used directly by the checks and the simulations only.
    parts: { sortPeriod: sortPeriod, refitTemperature: refitTemperature, refitPlatt: refitPlatt, aucLimits: aucLimits }
  };
});
