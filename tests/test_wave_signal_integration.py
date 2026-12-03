"""End-to-end waveform → scientific signal processing regression."""
import json
import math
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from seqlib import signal
from seqlib.wave import sample_wave


class WaveSignalIntegration(unittest.TestCase):
    def test_wave_filters_spectrum_and_pcm(self):
        rate = 8000
        record = sample_wave([{"frequency_hz": 440, "amplitude": .5,
                               "phase_rad": math.pi / 2}],
                             sample_rate_hz=rate, samples=5120)
        samples = [record["values"]]
        self.assertAlmostEqual(samples[0][0], .5)
        self.assertAlmostEqual(signal.dominant_frequency(samples, rate=rate), 440, delta=2)
        low = signal.lowpass(samples, rate=rate, cutoff=800)
        high = signal.highpass(samples, rate=rate, cutoff=2000)
        self.assertGreater(signal.rms_amplitude(low), 4 * signal.rms_amplitude(high))
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "tone.wav"
            signal.write_wav(path, samples, rate=rate)
            wav = signal.read_wav(path)
            self.assertEqual(wav["rate"], rate)
            self.assertEqual(len(wav["samples"][0]), 5120)
            self.assertLessEqual(max(abs(a-b) for a,b in zip(wav["samples"][0], samples[0])), 1/32768)
            result = subprocess.run([sys.executable, "-S", "-m", "seqlib.signal", "wav-info", str(path)],
                                    cwd=Path(__file__).resolve().parents[1],
                                    capture_output=True, text=True, check=True)
            self.assertEqual(json.loads(result.stdout)["frames"], 5120)

    def test_invalid_nyquist_and_nonfinite(self):
        with self.assertRaises(ValueError):
            sample_wave([{"frequency_hz": 4000, "amplitude": 1}], sample_rate_hz=8000, samples=8)
        with self.assertRaises(ValueError):
            signal.lowpass([[0.0]], rate=8000, cutoff=4000)
        with self.assertRaises(ValueError):
            signal.magnitude_spectrum([[float("nan")]])

    def test_shared_compact_spectrum_and_noise(self):
        rate = 8000
        wave = sample_wave([{"frequency_hz": 440, "amplitude": .5,
                             "phase_rad": math.pi / 2}],
                           sample_rate_hz=rate, samples=5120)["values"]
        values = signal.compact_spectrum([wave], rate=rate, n_fft=256)
        freqs = signal.spectrum_frequencies(rate=rate, n_fft=256)
        self.assertEqual(len(values), 129)
        self.assertAlmostEqual(freqs[max((i for i, v in enumerate(values) if v is not None),
                                         key=lambda i: values[i])], 440, delta=rate/256)
        self.assertEqual(signal.compact_spectrum([[0.0]*64], rate=rate, n_fft=256), [None]*129)
        self.assertEqual(signal.spectrum_chunk([.5]*64, rate=rate, n_fft=256), [.5]*64+[0.0]*192)
        self.assertEqual(signal.fit_pcm([[.5, 2.0, -2.0]]), [[.25, 1.0, -1.0]])
        import random
        rng = random.Random(20261130)
        self.assertEqual(signal.uniform_noise(samples=16, seed=20261130, amplitude=.4),
                         [rng.uniform(-.4,.4) for _ in range(16)])
