"""無音検出と WAV CLI（wav-info / levels / spectrum / silence）。stdlib のみ。

    python3 -S -m unittest tests.test_signal_cli
"""
from __future__ import annotations

import contextlib
import io
import json
import math
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from seqlib import signal  # noqa: E402


RATE = 10
THRESHOLD = -40.0
MIN_DURATION = 0.3  # 3 frames at RATE=10


def _amp(dbfs):
    return 10 ** (dbfs / 20.0)


class DetectTrimTests(unittest.TestCase):
    def test_zero_frames_are_empty(self):
        samples = [[]]
        self.assertEqual(signal.detect_silence(samples, rate=RATE, min_duration=0), [])
        self.assertEqual(signal.trim_silence(samples, rate=RATE, min_duration=0), [[]])

    def test_complete_silence_covers_the_whole_recording(self):
        samples = [[0.0] * 10]
        self.assertEqual(signal.detect_silence(samples, rate=RATE, min_duration=0.1), [{"start": 0, "end": 10}])
        self.assertEqual(signal.trim_silence(samples, rate=RATE, min_duration=0.1), [[]])

    def test_complete_silence_shorter_than_min_duration_is_ignored(self):
        samples = [[0.0] * 2]
        self.assertEqual(signal.detect_silence(samples, rate=RATE, min_duration=MIN_DURATION), [])
        self.assertEqual(signal.trim_silence(samples, rate=RATE, min_duration=MIN_DURATION), [[0.0, 0.0]])

    def test_threshold_matches_peak_dbfs(self):
        quiet = _amp(-40.0)
        loud = _amp(-20.0)
        # A 1-frame slice is silent iff peak_dbfs is None or strictly below threshold.
        below = [[quiet * 0.5]]
        exact = [[quiet]]
        above = [[loud]]
        none = [[0.0]]
        self.assertTrue(signal.peak_dbfs(below) < THRESHOLD)
        self.assertEqual(signal.detect_silence(below, rate=1, min_duration=0), [{"start": 0, "end": 1}])
        self.assertGreaterEqual(signal.peak_dbfs(exact), THRESHOLD)
        self.assertEqual(signal.detect_silence(exact, rate=1, min_duration=0), [])
        self.assertGreater(signal.peak_dbfs(above), THRESHOLD)
        self.assertEqual(signal.detect_silence(above, rate=1, min_duration=0), [])
        self.assertIsNone(signal.peak_dbfs(none))
        self.assertEqual(signal.detect_silence(none, rate=1, min_duration=0), [{"start": 0, "end": 1}])

    def test_stereo_uses_peak_across_channels(self):
        # Left is silent, right is loud: the frame is not silent.
        samples = [[0.0, 0.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.5, 0.0, 0.0]]
        self.assertEqual(
            signal.detect_silence(samples, rate=RATE, min_duration=0.2),
            [{"start": 0, "end": 2}, {"start": 3, "end": 5}],
        )

    def test_leading_trailing_and_internal_silence(self):
        # 3 silent, 2 loud, 3 silent, 2 loud, 4 silent (RATE=10, min 0.3s = 3 frames)
        loud = 0.5
        samples = [[0.0, 0.0, 0.0, loud, loud, 0.0, 0.0, 0.0, loud, loud, 0.0, 0.0, 0.0, 0.0]]
        intervals = signal.detect_silence(samples, rate=RATE, min_duration=MIN_DURATION)
        self.assertEqual(intervals, [{"start": 0, "end": 3}, {"start": 5, "end": 8}, {"start": 10, "end": 14}])
        trimmed = signal.trim_silence(samples, rate=RATE, min_duration=MIN_DURATION)
        self.assertEqual(trimmed, [samples[0][3:10]])

    def test_internal_silence_is_not_trimmed(self):
        loud = 0.5
        samples = [[loud, 0.0, 0.0, 0.0, loud]]
        self.assertEqual(signal.detect_silence(samples, rate=RATE, min_duration=MIN_DURATION), [{"start": 1, "end": 4}])
        self.assertEqual(signal.trim_silence(samples, rate=RATE, min_duration=MIN_DURATION), [samples[0][:]])

    def test_only_trailing_silence_is_trimmed(self):
        samples = [[0.5, 0.5, 0.0, 0.0, 0.0]]
        self.assertEqual(signal.trim_silence(samples, rate=RATE, min_duration=MIN_DURATION), [[0.5, 0.5]])

    def test_rejects_bad_parameters(self):
        samples = [[0.0]]
        for bad in (0, -1, True, 1.5, float("nan")):
            with self.subTest(rate=bad):
                with self.assertRaises(ValueError):
                    signal.detect_silence(samples, rate=bad)
        for bad in (True, float("nan"), float("inf")):
            with self.subTest(threshold=bad):
                with self.assertRaises(ValueError):
                    signal.detect_silence(samples, rate=RATE, threshold=bad)
        for bad in (True, -0.1, float("nan"), float("inf")):
            with self.subTest(min_duration=bad):
                with self.assertRaises(ValueError):
                    signal.trim_silence(samples, rate=RATE, min_duration=bad)
        with self.assertRaises(ValueError):
            signal.detect_silence([], rate=RATE)


class AudioCliTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        target = Path(self.temp.name) / "tool"
        target.mkdir()
        shutil.copy2(ROOT / "seqlib" / "signal.py", target / "signal.py")
        self.script = target / "signal.py"
        self.dir = Path(self.temp.name)

    def run_cli(self, *args):
        return subprocess.run([sys.executable, "-I", str(self.script), *args], cwd=self.temp.name, capture_output=True, text=True)

    def call(self, *args):
        result = self.run_cli(*args)
        self.assertEqual(result.returncode, 0, result.stderr)
        json.dumps(json.loads(result.stdout), allow_nan=False)
        return json.loads(result.stdout)

    def _write(self, name, samples, *, rate=RATE, sampwidth=2):
        path = self.dir / name
        signal.write_wav(path, samples, rate=rate, sampwidth=sampwidth)
        return path

    def test_wav_info(self):
        path = self._write("tone.wav", [[0.5, -0.5, 0.25, -0.25]], rate=8)
        data = self.call("wav-info", str(path))
        self.assertEqual(data, {"rate": 8, "sampwidth": 2, "channels": 1, "frames": 4, "duration": 0.5})

    def test_wav_info_zero_frames(self):
        path = self._write("empty.wav", [[]], rate=8)
        data = self.call("wav-info", str(path))
        self.assertEqual(data["frames"], 0)
        self.assertEqual(data["duration"], 0.0)

    def test_levels_tone_and_silence(self):
        tone = self._write("levels.wav", [[0.5, -0.5]])
        data = self.call("levels", str(tone))
        self.assertAlmostEqual(data["peak_amplitude"], 0.5)
        self.assertIsInstance(data["peak_dbfs"], float)
        self.assertIsInstance(data["rms_dbfs"], float)
        quiet = self._write("quiet.wav", [[0.0, 0.0]])
        silent = self.call("levels", str(quiet))
        self.assertEqual(silent["peak_amplitude"], 0.0)
        self.assertIsNone(silent["peak_dbfs"])
        self.assertIsNone(silent["rms_dbfs"])

    def test_spectrum_default_is_small_and_has_no_full_stft(self):
        nframes = 44100
        freq = 441.0
        samples = [[0.5 * math.sin(2 * math.pi * freq * index / 44100) for index in range(nframes)]]
        path = self._write("long.wav", samples, rate=44100)
        result = self.run_cli("spectrum", str(path))
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertLess(len(result.stdout), 32 * 1024)
        data = json.loads(result.stdout)
        json.dumps(data, allow_nan=False)
        self.assertNotIn("stft", data)
        self.assertIsInstance(data["dominant_frequency"], float)
        self.assertAlmostEqual(data["dominant_frequency"], freq, delta=1.0)
        self.assertEqual(data["frames"], nframes)
        self.assertEqual(len(data["frequency"]), data["n_fft"] // 2 + 1)
        self.assertEqual(len(data["mean_magnitude"]), len(data["frequency"]))

    def test_spectrum_stft_option_includes_full_data(self):
        path = self._write("short.wav", [[0.5, 0.0, -0.5, 0.0]], rate=8)
        default = self.call("spectrum", str(path))
        full = self.call("spectrum", "--stft", str(path))
        self.assertNotIn("stft", default)
        self.assertIn("stft", full)
        self.assertEqual(full["stft"]["rate"], 8)
        self.assertIn("magnitude", full["stft"])
        self.assertGreater(len(json.dumps(full, allow_nan=False)), len(json.dumps(default, allow_nan=False)))

    def test_spectrum_silence_dominant_frequency_is_none(self):
        path = self._write("silent.wav", [[0.0] * 8], rate=8)
        data = self.call("spectrum", str(path))
        self.assertIsNone(data["dominant_frequency"])

    def test_spectrum_zero_frames_mean_magnitude_is_empty(self):
        path = self._write("no-frames.wav", [[]], rate=8)
        data = self.call("spectrum", str(path))
        self.assertIsNone(data["dominant_frequency"])
        self.assertEqual(data["mean_magnitude"], [])
        self.assertEqual(data["frames"], 0)

    def test_silence_detects_and_summarizes_trim(self):
        loud = 0.5
        samples = [[0.0, 0.0, 0.0, loud, loud, 0.0, 0.0, 0.0]]
        path = self._write("gap.wav", samples, rate=RATE)
        data = self.call("silence", "--min-duration", "0.3", "--threshold", "-40", str(path))
        self.assertEqual(data["threshold"], -40.0)
        self.assertEqual(data["min_duration"], 0.3)
        self.assertEqual(
            data["intervals"],
            [
                {"start": 0, "end": 3, "start_sec": 0.0, "end_sec": 0.3},
                {"start": 5, "end": 8, "start_sec": 0.5, "end_sec": 0.8},
            ],
        )
        self.assertEqual(data["trimmed"], {"start": 3, "end": 5, "frames": 2, "duration": 0.2})

    def test_silence_complete_and_zero_frames(self):
        complete = self.call("silence", "--min-duration", "0.1", str(self._write("all-quiet.wav", [[0.0] * 10], rate=RATE)))
        self.assertEqual(complete["intervals"], [{"start": 0, "end": 10, "start_sec": 0.0, "end_sec": 1.0}])
        self.assertEqual(complete["trimmed"], {"start": 10, "end": 10, "frames": 0, "duration": 0.0})
        empty = self.call("silence", str(self._write("zero.wav", [[]], rate=RATE)))
        self.assertEqual(empty["intervals"], [])
        self.assertEqual(empty["trimmed"], {"start": 0, "end": 0, "frames": 0, "duration": 0.0})

    def test_errors(self):
        missing = self.run_cli("wav-info", str(self.dir / "missing.wav"))
        self.assertEqual(missing.returncode, 2)
        bad = self.dir / "bad.wav"
        bad.write_text("not a wav", encoding="utf-8")
        self.assertEqual(self.run_cli("levels", str(bad)).returncode, 2)
        path = self._write("ok.wav", [[0.0]])
        self.assertEqual(self.run_cli("silence", "--threshold", "nan", str(path)).returncode, 2)
        self.assertEqual(self.run_cli("silence", "--min-duration", "-1", str(path)).returncode, 2)




class InProcessCliTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.dir = Path(self.temp.name)

    def _write(self, name, samples, *, rate=RATE, sampwidth=2):
        path = self.dir / name
        signal.write_wav(path, samples, rate=rate, sampwidth=sampwidth)
        return path

    def call(self, *args):
        stdout = io.StringIO()
        stderr = io.StringIO()
        with contextlib.redirect_stdout(stdout), contextlib.redirect_stderr(stderr):
            try:
                code = signal.main(list(args))
            except SystemExit as exc:
                code = exc.code
        self.assertEqual(code, 0, stderr.getvalue())
        payload = stdout.getvalue()
        data = json.loads(payload)
        json.dumps(data, allow_nan=False)
        return data

    def fail_cli(self, *args):
        stdout = io.StringIO()
        stderr = io.StringIO()
        with contextlib.redirect_stdout(stdout), contextlib.redirect_stderr(stderr):
            try:
                code = signal.main(list(args))
            except SystemExit as exc:
                code = exc.code
        self.assertEqual(code, 2)
        return stderr.getvalue()

    def test_inprocess_wav_commands(self):
        tone = self._write("tone.wav", [[0.5, -0.5, 0.25, -0.25]], rate=8)
        info = self.call("wav-info", str(tone))
        self.assertEqual(info["frames"], 4)
        self.assertEqual(info["duration"], 0.5)
        levels = self.call("levels", str(tone))
        self.assertAlmostEqual(levels["peak_amplitude"], 0.5)
        spectrum = self.call("spectrum", str(tone))
        self.assertNotIn("stft", spectrum)
        full = self.call("spectrum", "--stft", str(tone))
        self.assertIn("stft", full)
        silent = self.call("spectrum", str(self._write("quiet.wav", [[0.0] * 4], rate=8)))
        self.assertIsNone(silent["dominant_frequency"])
        empty = self.call("spectrum", str(self._write("empty.wav", [[]], rate=8)))
        self.assertEqual(empty["mean_magnitude"], [])
        data = self.call("silence", "--min-duration", "0", str(self._write("gap.wav", [[0.0, 0.5, 0.0]], rate=8)))
        self.assertEqual(data["intervals"][0]["start"], 0)

    def test_inprocess_errors(self):
        self.fail_cli("wav-info", str(self.dir / "missing.wav"))
        path = self._write("ok.wav", [[0.0]])
        self.fail_cli("silence", "--threshold", "inf", str(path))
        self.fail_cli("silence", "--min-duration", "nan", str(path))

if __name__ == "__main__":
    unittest.main()
