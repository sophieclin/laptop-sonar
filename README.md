# laptop sonar

Turn a laptop into a sonar using only its built-in speaker and microphone. Inspired by a LinkedIn post by Zaid Khan.

The speaker plays near-ultrasonic sound (18–22 kHz). The mic listens to what bounces back.

- **Doppler tab:** a steady tone. A moving hand shifts the echo's pitch, which gives speed and direction (toward or away).
- **Range tab:** repeating chirps. Matching the echo against the chirp gives distance (roughly 9–13 cm resolution, up to 4 m). The empty room is measured first and subtracted, so only things that changed show up.
- **Calibration:** on start it sweeps 17–22 kHz to find which frequencies your speaker and mic handle best.

Status: experimental. Doppler works. Range is new and still being tuned. Breathing, presence, gestures and the other ideas are not built yet.

## Run it

The mic needs `localhost` or https, so serve the folder:

```
python3 -m http.server 8791 --bind 127.0.0.1
```

Open http://127.0.0.1:8791/index.html in **Chrome**, press start, and allow the microphone. Turn the volume to about 60% and stay still while it measures the empty room.

## Files

- `index.html`: the UI, audio setup and drawing.
- `dsp.js`: the signal processing (Doppler detection, chirp matched filter, range detection). No browser APIs, so it runs in node.
- `test-dsp.js`: tests on synthetic spectra and echoes. Run with `node test-dsp.js`.

## Notes

- Echo cancellation, noise suppression and auto gain are switched off for the mic, because they would remove the tone.
- Laptop speakers vary a lot at high frequencies. Some people can hear the chirp. Lower the "chirp volume" slider if so.
- Nothing is recorded or uploaded. Everything runs in the page.
