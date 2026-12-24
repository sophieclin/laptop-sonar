const assert = require('assert');
const D = require('./dsp.js');

const N = 8192, sr = 48000, fftSize = 16384, binHz = sr / fftSize;
const fc = 19000, carrier = Math.round(fc / binHz);
const opt = { guard: 4, thresh: 10 };

function quiet() {
  const a = new Float32Array(N);
  for (let i = 0; i < N; i++) a[i] = -100 + Math.sin(i) * 2;
  a[carrier] = -30; a[carrier - 1] = -45; a[carrier + 1] = -45;
  return a;
}
const base = quiet();
const lo = carrier - 300, hi = carrier + 300;

// 1. nothing moving -> no detection
let r = D.detect(quiet(), base, lo, hi, carrier, binHz, fc, opt);
assert.strictEqual(r.v, null, 'quiet room should detect nothing');

// 2. hand moving toward: energy 20 bins above carrier
const toward = quiet();
for (let k = -1; k <= 1; k++) toward[carrier + 20 + k] = -70 - Math.abs(k) * 5;
r = D.detect(toward, base, lo, hi, carrier, binHz, fc, opt);
const expected = D.shiftToSpeed(20 * binHz, fc);
console.log('toward v =', r.v.toFixed(3), 'expected ~', expected.toFixed(3));
assert(r.v > 0 && Math.abs(r.v - expected) < 0.02, 'toward speed');

// 3. moving away: negative sign
const away = quiet();
for (let k = -1; k <= 1; k++) away[carrier - 12 + k] = -70 - Math.abs(k) * 5;
r = D.detect(away, base, lo, hi, carrier, binHz, fc, opt);
console.log('away v =', r.v.toFixed(3));
assert(r.v < 0, 'away is negative');

// 4. carrier leakage inside the guard must not count
const leak = quiet();
leak[carrier + 3] = -40;
r = D.detect(leak, base, lo, hi, carrier, binHz, fc, opt);
assert.strictEqual(r.v, null, 'guard band ignored');

// 5. sanity: 1 m/s at 19 kHz is ~111 Hz
assert(Math.abs(D.shiftToSpeed(111, 19000) - 1) < 0.01);

// ---------------- range ----------------
{
  const sr = 48000, P = 2048, L = 1024, K = 8, M = 1200;
  const chirp = D.makeChirp(sr, 19000, 21000, L, P);
  const tpl = D.makeTemplate(chirp);

  // What the mic hears: the repeating chirp, delayed, plus noise.
  function mic(echoMeters, latency, seed0, echoAmp) {
    const buf = new Float32Array(16384);
    const echoLag = Math.round(echoMeters * 2 / D.C * sr);
    let seed = seed0 || 1;
    const rnd = () => ((seed = (seed * 16807) % 2147483647) / 2147483647 - 0.5);
    for (let i = 0; i < buf.length; i++) {
      let s = 0.002 * rnd();                                   // room noise
      s += chirp[((i - latency) % P + P) % P];                 // direct path
      if (echoMeters) s += (echoAmp || 0.01) * chirp[((i - latency - echoLag) % P + P) % P];  // echo, 40 dB down
      buf[i] = s;
    }
    return buf;
  }
  const run = (m, lat, seed, amp) => D.profile(D.envelope(D.foldSignal(mic(m, lat, seed, amp), P, K), tpl), M);

  // Baseline like the page builds it: average power over many empty frames.
  function averagedBaseline(m, lat, frames) {
    const acc = new Float64Array(M);
    for (let f = 0; f < frames; f++) {
      const p = run(m, lat, 100 + f * 7919).prof;
      for (let n = 0; n < M; n++) acc[n] += Math.pow(10, p[n] / 10) / frames;
    }
    return Float32Array.from(acc, v => 10 * Math.log10(v) + 3);   // +3 dB margin, as in the page
  }
  const empty = { prof: averagedBaseline(0, 300, 20) };
  // direct path found regardless of latency
  assert(Math.abs(run(0, 777).direct - 777) <= 2, 'direct path located');

  const withEcho = run(1.5, 300);
  const res = D.detectRange(withEcho.prof, empty.prof, 56, 10, sr);
  console.log('range echo at 1.5 m ->', res.best.d.toFixed(2), 'm, +' + res.best.rise.toFixed(0), 'dB');
  assert(Math.abs(res.best.d - 1.5) < 0.1, 'range within 10 cm');

  // same echo but system latency changed between baseline and measurement
  const shifted = run(1.5, 911);
  const res2 = D.detectRange(shifted.prof, empty.prof, 56, 10, sr);
  assert(Math.abs(res2.best.d - 1.5) < 0.1, 'latency-independent');

  // nothing changed -> nothing detected
  let falseAlarms = 0;
  for (let s = 0; s < 200; s++) {
    if (D.detectRange(run(0, 411, 5000 + s * 31).prof, empty.prof, 56, 10, sr).best) falseAlarms++;
  }
  console.log('false alarms in 200 empty frames:', falseAlarms);
  assert(falseAlarms <= 2, 'empty room stays (almost always) empty');

  // static wall in the baseline is found
  const wallBase = run(2.9, 300, 1, 0.05);   // a wall reflects strongly (-26 dB)
  const wall = D.strongestStatic(wallBase.prof, 150, 12, sr);
  console.log('static reflector at', wall && wall.toFixed(2), 'm');
  assert(wall && Math.abs(wall - 2.9) < 0.1, 'wall estimate');
}

console.log('all dsp tests passed');
