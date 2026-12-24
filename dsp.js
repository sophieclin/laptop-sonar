// Pure signal-processing helpers for the laptop sonar. No browser APIs in here,
// so it can be tested in node with synthetic spectra.
(function (root) {
  const C = 343; // speed of sound, m/s

  // Index of the strongest bin within +-half bins of `center`.
  function findPeak(db, center, half) {
    let best = center, bestV = -Infinity;
    for (let i = center - half; i <= center + half; i++) {
      if (db[i] > bestV) { bestV = db[i]; best = i; }
    }
    return best;
  }

  // Median of db[lo..hi], skipping bins within `skip` of `skipCenter`.
  function medianExcluding(db, lo, hi, skipCenter, skip) {
    const vals = [];
    for (let i = lo; i <= hi; i++) {
      if (Math.abs(i - skipCenter) > skip) vals.push(db[i]);
    }
    vals.sort((a, b) => a - b);
    return vals[vals.length >> 1];
  }

  // Doppler shift (Hz) -> radial speed (m/s). Positive = toward the laptop.
  function shiftToSpeed(deltaHz, carrierHz) {
    return (deltaHz * C) / (2 * carrierHz);
  }

  // Compare the live spectrum to a "nothing is moving" baseline.
  // Any bin outside the carrier guard that rose by >= thresh dB is treated as
  // an echo from something moving; its offset from the carrier is the Doppler shift.
  //
  //   db, base : Float32Array of dB per FFT bin (same length)
  //   lo, hi   : bin range to look at (a window around the carrier)
  //   peak     : bin index of the carrier right now
  //   opt      : { guard (bins), thresh (dB) }
  function detect(db, base, lo, hi, peak, binHz, carrierHz, opt) {
    const points = [];
    let pToward = 0, wToward = 0, pAway = 0, wAway = 0, maxRise = 0;
    for (let i = lo; i <= hi; i++) {
      const off = i - peak;
      if (Math.abs(off) <= opt.guard) continue;
      const rise = db[i] - base[i];
      if (rise < opt.thresh) continue;
      const v = shiftToSpeed(off * binHz, carrierHz);
      const w = Math.pow(10, rise / 10);
      points.push({ v, rise });
      if (rise > maxRise) maxRise = rise;
      if (off > 0) { pToward += w; wToward += w * v; }
      else { pAway += w; wAway += w * v; }
    }
    if (!points.length) return { v: null, points, maxRise: 0 };
    // Take whichever side has more energy (hand moves one way at a time).
    const v = pToward >= pAway ? wToward / pToward : wAway / pAway;
    return { v, points, maxRise };
  }

  // ---------------------------------------------------------------------
  // Range (chirp) processing
  // ---------------------------------------------------------------------

  // In-place radix-2 FFT. `inverse` also divides by n.
  function fft(re, im, inverse) {
    const n = re.length;
    for (let i = 1, j = 0; i < n; i++) {
      let bit = n >> 1;
      for (; j & bit; bit >>= 1) j ^= bit;
      j ^= bit;
      if (i < j) {
        let t = re[i]; re[i] = re[j]; re[j] = t;
        t = im[i]; im[i] = im[j]; im[j] = t;
      }
    }
    for (let len = 2; len <= n; len <<= 1) {
      const ang = (2 * Math.PI / len) * (inverse ? 1 : -1);
      const wr = Math.cos(ang), wi = Math.sin(ang), half = len >> 1;
      for (let i = 0; i < n; i += len) {
        let cr = 1, ci = 0;
        for (let k = 0; k < half; k++) {
          const a = i + k, b = a + half;
          const tr = re[b] * cr - im[b] * ci, ti = re[b] * ci + im[b] * cr;
          re[b] = re[a] - tr; im[b] = im[a] - ti;
          re[a] += tr; im[a] += ti;
          const ncr = cr * wr - ci * wi; ci = cr * wi + ci * wr; cr = ncr;
        }
      }
    }
    if (inverse) for (let i = 0; i < n; i++) { re[i] /= n; im[i] /= n; }
  }

  // One period (P samples) of the signal we play on repeat: a linear sweep
  // f1 -> f2 lasting L samples (soft-edged so it doesn't click), then silence.
  function makeChirp(sr, f1, f2, L, P, taper) {
    taper = taper === undefined ? 0.25 : taper;
    const out = new Float32Array(P), T = L / sr, k = (f2 - f1) / T;
    const edge = Math.floor(L * taper / 2);
    for (let n = 0; n < L; n++) {
      const t = n / sr;
      let w = 1;
      if (n < edge) w = 0.5 * (1 - Math.cos(Math.PI * n / edge));
      else if (n >= L - edge) w = 0.5 * (1 - Math.cos(Math.PI * (L - 1 - n) / edge));
      out[n] = w * Math.sin(2 * Math.PI * (f1 * t + 0.5 * k * t * t));
    }
    return out;
  }

  // Precompute conj(FFT(chirp)) once; reused every frame.
  function makeTemplate(chirp) {
    const re = Float64Array.from(chirp), im = new Float64Array(chirp.length);
    fft(re, im, false);
    for (let i = 0; i < im.length; i++) im[i] = -im[i];
    return { re, im };
  }

  // Average the last K periods of `buf` into one period. The signal repeats
  // every P samples, so echoes add up while random noise averages down.
  function foldSignal(buf, P, K) {
    const out = new Float64Array(P), start = buf.length - K * P;
    for (let i = 0; i < K * P; i++) out[i % P] += buf[start + i] / K;
    return out;
  }

  // Matched filter: circular cross-correlation of the folded signal with the
  // chirp, returned as an envelope (magnitude of the analytic signal).
  // env[n] is large when something arrives n samples after the period start.
  function envelope(fold, tpl) {
    const P = fold.length, re = Float64Array.from(fold), im = new Float64Array(P);
    fft(re, im, false);
    for (let k = 0; k < P; k++) {
      const yr = re[k] * tpl.re[k] - im[k] * tpl.im[k];
      const yi = re[k] * tpl.im[k] + im[k] * tpl.re[k];
      const g = (k === 0 || k === P / 2) ? 1 : (k < P / 2 ? 2 : 0);  // keep positive freqs only
      re[k] = yr * g; im[k] = yi * g;
    }
    fft(re, im, true);
    const env = new Float32Array(P);
    for (let i = 0; i < P; i++) env[i] = Math.hypot(re[i], im[i]);
    return env;
  }

  // Re-express the envelope relative to the speaker->mic direct path (the
  // loudest arrival), in dB, for the first M lags. Everything downstream is
  // then immune to the unknown audio-system latency.
  function profile(env, M) {
    let direct = 0;
    for (let i = 1; i < env.length; i++) if (env[i] > env[direct]) direct = i;
    const prof = new Float32Array(M);
    for (let n = 0; n < M; n++) prof[n] = 20 * Math.log10(env[(direct + n) % env.length] + 1e-9);
    return { direct, prof };
  }

  // Extra lag of an echo -> one-way distance in metres.
  function lagToMeters(lag, sr) { return (lag * C) / (2 * sr); }

  // Bins where the profile rose >= thresh dB over the empty-room baseline.
  // A real echo is a smooth peak many bins wide; random noise makes isolated
  // spikes. Only runs of >= minRun adjacent bins count.
  function detectRange(prof, base, minLag, thresh, sr, minRun) {
    minRun = minRun || 8;
    const points = []; let best = null, run = [];
    const flush = () => {
      if (run.length >= minRun) {
        for (const p of run) {
          points.push(p);
          // Pick the loudest bin, not the biggest rise: rise is largest on the
          // quiet skirts of a peak, where the baseline happens to be lowest.
          if (!best || p.level > best.level) best = p;
        }
      }
      run = [];
    };
    for (let n = minLag; n < prof.length; n++) {
      const rise = prof[n] - base[n];
      if (rise >= thresh) run.push({ d: lagToMeters(n, sr), rise, level: prof[n] });
      else flush();
    }
    flush();
    return { best, points };
  }

  // Strongest steady reflector in the empty-room baseline (walls, desk...).
  // A reflector is a *peak that stands out from both sides*; the decaying tail
  // of the direct speaker->mic signal is not, so it is ignored.
  function strongestStatic(base, minLag, minAbove, sr) {
    const W = 80;
    let bi = -1, bestProm = -Infinity;
    for (let n = minLag; n < base.length; n++) {
      let isMax = true;
      for (let k = Math.max(0, n - 5); k <= Math.min(base.length - 1, n + 5); k++) {
        if (base[k] > base[n]) { isMax = false; break; }
      }
      if (!isMax) continue;
      let left = Infinity, right = Infinity;
      for (let k = Math.max(0, n - W); k <= n; k++) left = Math.min(left, base[k]);
      for (let k = n; k <= Math.min(base.length - 1, n + W); k++) right = Math.min(right, base[k]);
      const prom = base[n] - Math.max(left, right);
      if (prom > bestProm) { bestProm = prom; bi = n; }
    }
    return bestProm >= minAbove ? lagToMeters(bi, sr) : null;
  }

  const api = { C, findPeak, medianExcluding, shiftToSpeed, detect,
    fft, makeChirp, makeTemplate, foldSignal, envelope, profile,
    lagToMeters, detectRange, strongestStatic };
  if (typeof module !== 'undefined' && module.exports) module.exports = api;
  else root.SonarDSP = api;
})(typeof self !== 'undefined' ? self : this);
