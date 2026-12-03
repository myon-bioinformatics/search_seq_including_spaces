"""Spectrum and filter helpers in seqlib/signal.py (stdlib only; collected by pytest too).

    python3 -S -m unittest tests/test_audio_spectrum.py
"""
from __future__ import annotations

import json, math, sys, unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from seqlib import signal  # noqa: E402


RATE = 8000


def _sine(nframes, *, rate=RATE, freq=250, amp=0.5, channels=1, phase=0.0):
    out = []
    for _ in range(channels):
        out.append([
            amp * math.sin(2 * math.pi * freq * index / rate + phase)
            for index in range(nframes)
        ])
    return out


def _impulse(nframes, *, at=0, amp=1.0, channels=1):
    out = [[0.0] * nframes for _ in range(channels)]
    for channel in out:
        channel[at] = amp
    return out


def _silence(nframes, *, channels=1):
    return [[0.0] * nframes for _ in range(channels)]


def _rms(channel, start=0):
    values = channel[start:]
    return math.sqrt(sum(value * value for value in values) / len(values))


def _json_roundtrip(value):
    return json.loads(json.dumps(value, allow_nan=False))


class AudioSpectrumTests(unittest.TestCase):
    def test_fft_impulse_is_flat(self):
        bins = signal.fft(_impulse(8)[0])
        self.assertEqual(bins, [[1.0, 0.0]] * 8)
        self.assertEqual(_json_roundtrip(bins), bins)

    def test_fft_dc_and_length_one(self):
        bins = signal.fft([0.25, 0.25, 0.25, 0.25])
        self.assertEqual(bins[0], [1.0, 0.0])
        for real, imag in bins[1:]:
            self.assertAlmostEqual(real, 0.0, places=12)
            self.assertAlmostEqual(imag, 0.0, places=12)
        self.assertEqual(signal.fft([2.5]), [[2.5, 0.0]])

    def test_fft_sine_peak_bin_and_conjugate_symmetry(self):
        length, bin_index, amp = 64, 8, 0.5
        values = _sine(length, freq=bin_index * RATE / length, amp=amp)[0]
        bins = signal.fft(values)
        magnitudes = [math.hypot(real, imag) for real, imag in bins]
        peak = max(range(len(magnitudes)), key=magnitudes.__getitem__)
        self.assertEqual(peak, bin_index)
        self.assertAlmostEqual(magnitudes[bin_index], amp * length / 2, places=10)
        self.assertAlmostEqual(magnitudes[length - bin_index], amp * length / 2, places=10)
        # 前向き DFT: sin のピークビンの虚部は負（逆符号のツイドルとは区別する）
        self.assertAlmostEqual(bins[bin_index][0], 0.0, places=10)
        self.assertAlmostEqual(bins[bin_index][1], -amp * length / 2, places=10)
        for index in range(1, length):
            real, imag = bins[index]
            mirrored_real, mirrored_imag = bins[length - index]
            self.assertAlmostEqual(real, mirrored_real, places=12)
            self.assertAlmostEqual(imag, -mirrored_imag, places=12)

    def test_fft_parseval(self):
        values = [0.2, -0.5, 0.1, 0.7, -0.3, 0.0, 0.4, -0.1]
        bins = signal.fft(values)
        time_energy = sum(value * value for value in values)
        freq_energy = sum(real * real + imag * imag for real, imag in bins) / len(values)
        self.assertAlmostEqual(time_energy, freq_energy, places=12)

    def test_fft_rejects_non_power_of_two_and_bad_values(self):
        cases = (
            [],
            [1.0, 2.0, 3.0],
            [1.0, 2.0, 3.0, 4.0, 5.0],
            [float("nan"), 0.0, 0.0, 0.0],
            [float("inf"), 0.0, 0.0, 0.0],
            [float("-inf"), 0.0, 0.0, 0.0],
            [True, False, 0.0, 0.0],
            "abcd",
            0,
            None,
        )
        for values in cases:
            with self.subTest(values=values):
                with self.assertRaises(ValueError):
                    signal.fft(values)

    def test_fft_rejects_overflowing_result(self):
        with self.assertRaises(ValueError):
            signal.fft([1e308, 1e308])
        with self.assertRaises(ValueError):
            signal.fft([0.0, 1e308, 0.0, -1e308])
        # 実入力では中間結果が先に実部で溢れるので、虚部の検査は複素入力で確認する
        with self.assertRaises(ValueError):
            signal._fft_parts([0.0, 0.0], [1e308, 1e308])

    def test_magnitude_spectrum_sine_dc_impulse_and_stereo(self):
        length, bin_index, amp = 64, 8, 0.5
        freq = bin_index * RATE / length
        sine = _sine(length, freq=freq, amp=amp)
        mags = signal.magnitude_spectrum(sine)
        self.assertEqual(len(mags), 1)
        self.assertEqual(len(mags[0]), length // 2 + 1)
        self.assertEqual(mags[0].index(max(mags[0])), bin_index)
        self.assertAlmostEqual(mags[0][bin_index], amp * length / 2, places=10)

        dc = signal.magnitude_spectrum([[0.25] * 16])
        self.assertAlmostEqual(dc[0][0], 4.0, places=12)
        for value in dc[0][1:]:
            self.assertAlmostEqual(value, 0.0, places=12)

        impulse = signal.magnitude_spectrum(_impulse(8))
        self.assertEqual(impulse, [[1.0] * 5])

        left = _sine(length, freq=freq, amp=amp)[0]
        right = _sine(length, freq=4 * RATE / length, amp=1.0)[0]
        stereo = signal.magnitude_spectrum([left, right])
        self.assertEqual(stereo[0].index(max(stereo[0])), bin_index)
        self.assertEqual(stereo[1].index(max(stereo[1])), 4)
        self.assertEqual(_json_roundtrip(stereo), json.loads(json.dumps(stereo, allow_nan=False)))

    def test_magnitude_spectrum_rejects_non_power_of_two_and_overflow(self):
        with self.assertRaises(ValueError):
            signal.magnitude_spectrum([[0.0, 1.0, 0.0]])
        with self.assertRaises(ValueError):
            signal.magnitude_spectrum([[]])
        with self.assertRaises(ValueError):
            signal.magnitude_spectrum([[0.7e308, -0.7e308, -0.7e308, 0.7e308]])

    def test_stft_sine_peak_is_stable_across_frames(self):
        freq = 1000
        n_fft = 256
        samples = _sine(4096, freq=freq, amp=0.8)
        result = signal.stft(samples, rate=RATE, n_fft=n_fft, hop=64)
        self.assertEqual(result["rate"], RATE)
        self.assertEqual(result["n_fft"], n_fft)
        self.assertEqual(result["hop"], 64)
        self.assertEqual(result["window"], "hann")
        expected_bin = freq * n_fft / RATE
        self.assertEqual(expected_bin, 32)
        self.assertEqual(result["frequency"][32], freq)
        self.assertEqual(len(result["time"]), len(result["magnitude"][0]))
        self.assertEqual(result["time"][0], 0.0)
        self.assertEqual(result["time"][1], 64 / RATE)
        peaks = [frame.index(max(frame)) for frame in result["magnitude"][0]]
        self.assertTrue(peaks)
        self.assertEqual(set(peaks), {32})
        self.assertEqual(_json_roundtrip(result), json.loads(json.dumps(result, allow_nan=False)))

    def test_stft_empty_short_default_hop_and_stereo(self):
        empty = signal.stft([[], []], rate=RATE, n_fft=8)
        self.assertEqual(empty["hop"], 2)
        self.assertEqual(empty["time"], [])
        self.assertEqual(empty["magnitude"], [[], []])
        self.assertEqual(len(empty["frequency"]), 5)
        self.assertEqual(empty["frequency"][1], RATE / 8)

        short = signal.stft([[1.0, 0.0, 0.0]], rate=RATE, n_fft=8, hop=8)
        self.assertEqual(len(short["time"]), 1)
        self.assertEqual(len(short["magnitude"][0][0]), 5)

        two = signal.stft(_impulse(2, at=0), rate=RATE, n_fft=2)
        self.assertEqual(two["hop"], 1)
        self.assertEqual(len(two["magnitude"][0]), 2)

        stereo = signal.stft(
            [_sine(32, freq=1000)[0], _sine(32, freq=2000)[0]],
            rate=RATE,
            n_fft=16,
            hop=16,
        )
        self.assertEqual(len(stereo["magnitude"]), 2)
        self.assertEqual(len(stereo["magnitude"][0]), 2)

    def test_stft_does_not_mutate_input_and_rejects_bad_params(self):
        samples = _sine(16, freq=500)
        snapshot = [channel[:] for channel in samples]
        signal.stft(samples, rate=RATE, n_fft=8, hop=4)
        self.assertEqual(samples, snapshot)
        with self.assertRaises(ValueError):
            signal.stft(samples, rate=0, n_fft=8)
        for n_fft in (0, 1, 3, 8.0, True, False, -2, 5):
            with self.subTest(n_fft=n_fft):
                with self.assertRaises(ValueError):
                    signal.stft(samples, rate=RATE, n_fft=n_fft)
        for hop in (0, -1, 1.5, True, False):
            with self.subTest(hop=hop):
                with self.assertRaises(ValueError):
                    signal.stft(samples, rate=RATE, n_fft=8, hop=hop)
        for window in ("Hanning", "hamming", "", None, "Hann"):
            with self.subTest(window=window):
                with self.assertRaises(ValueError):
                    signal.stft(samples, rate=RATE, n_fft=8, window=window)

    def test_dominant_frequency_sine_dc_silence_and_padding(self):
        length, bin_index = 64, 8
        freq = bin_index * RATE / length
        self.assertEqual(
            signal.dominant_frequency(_sine(length, freq=freq, amp=0.5), rate=RATE),
            freq,
        )
        self.assertEqual(signal.dominant_frequency([[0.4] * 16], rate=RATE), 0.0)
        self.assertIsNone(signal.dominant_frequency(_silence(32), rate=RATE))
        self.assertIsNone(signal.dominant_frequency([[]], rate=RATE))
        self.assertIsNone(signal.dominant_frequency([[0.0, 0.0], [0.0, 0.0]], rate=RATE))
        # 非 2 の冪でも零埋めして測れる。5 周期の 250 Hz を 64 点に揃えたときと同じ周波数。
        padded = signal.dominant_frequency(_sine(80, freq=250, amp=0.8), rate=RATE)
        self.assertAlmostEqual(padded, 250.0, delta=RATE / 128)
        stereo = [_sine(64, freq=freq, amp=0.5)[0], _sine(64, freq=freq, amp=0.5)[0]]
        self.assertEqual(signal.dominant_frequency(stereo, rate=RATE), freq)
        self.assertEqual(signal.dominant_frequency([[1.0]], rate=RATE), 0.0)
        # インパルスは全ビン同位なので、同点は低い周波数（DC）を取る
        self.assertEqual(signal.dominant_frequency(_impulse(8), rate=RATE), 0.0)
        self.assertIsNone(_json_roundtrip(signal.dominant_frequency(_silence(4), rate=RATE)))
        self.assertEqual(_json_roundtrip(freq), freq)
        with self.assertRaises(ValueError):
            signal.dominant_frequency(_sine(16, freq=250), rate=True)
        with self.assertRaises(ValueError):
            signal.dominant_frequency(_sine(16, freq=250), rate=8000.0)

    def test_filter_passband_vs_stopband(self):
        nframes = 4096
        skip = 1024
        low = _sine(nframes, freq=100, amp=0.8)
        mid = _sine(nframes, freq=1000, amp=0.8)
        high = _sine(nframes, freq=2000, amp=0.8)
        lowpass_low = signal.lowpass(low, rate=RATE, cutoff=500)
        lowpass_high = signal.lowpass(high, rate=RATE, cutoff=500)
        self.assertGreater(_rms(lowpass_low[0], skip) / _rms(low[0], skip), 0.9)
        self.assertLess(_rms(lowpass_high[0], skip) / _rms(high[0], skip), 0.1)
        highpass_high = signal.highpass(high, rate=RATE, cutoff=500)
        highpass_low = signal.highpass(low, rate=RATE, cutoff=500)
        self.assertGreater(_rms(highpass_high[0], skip) / _rms(high[0], skip), 0.9)
        self.assertLess(_rms(highpass_low[0], skip) / _rms(low[0], skip), 0.1)
        band_mid = signal.bandpass(mid, rate=RATE, cutoff=1000, q=2)
        band_low = signal.bandpass(low, rate=RATE, cutoff=1000, q=2)
        self.assertGreater(_rms(band_mid[0], skip) / _rms(mid[0], skip), 0.9)
        self.assertLess(_rms(band_low[0], skip) / _rms(low[0], skip), 0.1)
        self.assertEqual(_json_roundtrip(lowpass_low[0][skip:skip + 4]), json.loads(json.dumps(lowpass_low[0][skip:skip + 4], allow_nan=False)))

    def test_filter_impulse_is_stable_and_finite(self):
        impulse = _impulse(512, at=0)
        for name, output in (
            ("lowpass", signal.lowpass(impulse, rate=RATE, cutoff=500)),
            ("highpass", signal.highpass(impulse, rate=RATE, cutoff=500)),
            ("bandpass", signal.bandpass(impulse, rate=RATE, cutoff=1000, q=2)),
        ):
            with self.subTest(name=name):
                values = output[0]
                self.assertTrue(all(math.isfinite(value) for value in values))
                self.assertGreater(max(abs(value) for value in values), 0.0)
                tail = _rms(values, 256)
                head = _rms(values, 0) * math.sqrt(512 / 256)
                # 頭部の実効値（全体）より尾部は十分小さい
                self.assertLess(tail, 0.05)
                self.assertLess(tail, head)

    def test_filter_silence_empty_stereo_and_no_mutation(self):
        self.assertEqual(signal.lowpass(_silence(8), rate=RATE, cutoff=500), _silence(8))
        self.assertEqual(signal.highpass([[], []], rate=RATE, cutoff=500), [[], []])
        left = _sine(64, freq=200, amp=0.6)[0]
        right = _sine(64, freq=2000, amp=0.6)[0]
        source = [left[:], right[:]]
        filtered = signal.lowpass(source, rate=RATE, cutoff=400)
        self.assertEqual(source, [left, right])
        only_left = signal.lowpass([left], rate=RATE, cutoff=400)
        only_right = signal.lowpass([right], rate=RATE, cutoff=400)
        self.assertEqual(filtered[0], only_left[0])
        self.assertEqual(filtered[1], only_right[0])
        # 既定の Q でも同じ経路を通す
        self.assertEqual(len(signal.lowpass([left], rate=RATE, cutoff=400)[0]), 64)
        self.assertEqual(len(signal.bandpass([left], rate=RATE, cutoff=400)[0]), 64)

    def test_filter_rejects_bad_cutoff_q_and_rate(self):
        samples = _sine(16, freq=250)
        for cutoff in (0, -1, 0.0, RATE / 2, RATE / 2 + 1, RATE, float("nan"), float("inf"), True, False, "500"):
            with self.subTest(cutoff=cutoff):
                with self.assertRaises(ValueError):
                    signal.lowpass(samples, rate=RATE, cutoff=cutoff)
        for q in (0, -1, 0.0, float("nan"), float("inf"), True, False, "1"):
            with self.subTest(q=q):
                with self.assertRaises(ValueError):
                    signal.highpass(samples, rate=RATE, cutoff=500, q=q)
        for rate in (0, -1, 8000.0, True, False, "8000"):
            with self.subTest(rate=rate):
                with self.assertRaises(ValueError):
                    signal.bandpass(samples, rate=rate, cutoff=500)
        # 係数や出力が非有限になる極端な値も ValueError
        with self.assertRaises(ValueError):
            signal.lowpass(samples, rate=RATE, cutoff=500, q=1e-320)
        with self.assertRaises(ValueError):
            signal.highpass([[1e308] * 8], rate=RATE, cutoff=100)
        # ナイキスト未満のカットオフは受け入れる
        edge = signal.lowpass(samples, rate=RATE, cutoff=3999)
        self.assertEqual(len(edge[0]), 16)
        self.assertTrue(all(math.isfinite(value) for value in edge[0]))

    def test_samples_structure_errors_shared_with_existing_helpers(self):
        cases = (
            [],
            "mono",
            b"xx",
            0,
            None,
            [0.5],
            ["abc"],
            [[0.0], [0.0, 1.0]],
            [[float("nan")]],
            [[float("inf")]],
            [[True]],
        )
        for samples in cases:
            with self.subTest(samples=samples):
                with self.assertRaises(ValueError):
                    signal.magnitude_spectrum(samples)
                with self.assertRaises(ValueError):
                    signal.dominant_frequency(samples, rate=RATE)
                with self.assertRaises(ValueError):
                    signal.lowpass(samples, rate=RATE, cutoff=500)

    def test_window_shape_keyword_only_rate_and_padding_length(self):
        self.assertEqual(len(signal._hann_periodic(4)), 4)
        self.assertAlmostEqual(signal._hann_periodic(4)[0], 0.0, places=12)
        self.assertAlmostEqual(signal._hann_periodic(4)[1], 0.5, places=12)
        self.assertAlmostEqual(signal._hann_periodic(4)[2], 1.0, places=12)
        self.assertAlmostEqual(signal._hann_periodic(4)[3], 0.5, places=12)

        samples = _sine(16, freq=250)
        with self.assertRaises(TypeError):
            signal.stft(samples, RATE, n_fft=8)
        with self.assertRaises(TypeError):
            signal.dominant_frequency(samples, RATE)
        with self.assertRaises(TypeError):
            signal.lowpass(samples, RATE, cutoff=500)
        with self.assertRaises(TypeError):
            signal.highpass(samples, RATE, cutoff=500)
        with self.assertRaises(TypeError):
            signal.bandpass(samples, RATE, cutoff=500)

        with self.assertRaises(ValueError) as ctx:
            signal.stft(samples, rate=RATE, n_fft=8, hop=0)
        self.assertIn("hop", str(ctx.exception))

        one = signal.stft([[1.0]], rate=RATE, n_fft=4)
        self.assertEqual(len(one["time"]), 1)
        self.assertEqual(len(one["magnitude"][0]), 1)
        four = signal.stft([[1.0, 0.0, 0.0, 0.0]], rate=RATE, n_fft=4, hop=4)
        self.assertEqual(len(four["time"]), 1)

        two = signal.dominant_frequency([[1.0, -1.0]], rate=RATE)
        self.assertEqual(two, 4000.0)
        # 5 標本・1 周期は次の 2 の冪 8 に零埋めし、1000 Hz が立つ（16 にすると 1500 Hz）
        five = [math.sin(2 * math.pi * index / 5) for index in range(5)]
        self.assertEqual(signal.dominant_frequency([five], rate=RATE), 1000.0)

    def test_defaults_rate_one_and_rbj_coefficients(self):

        samples = _sine(512, freq=250, amp=0.5)
        default_stft = signal.stft(samples, rate=RATE)
        self.assertEqual(default_stft["n_fft"], 256)
        self.assertEqual(default_stft["hop"], 64)
        self.assertEqual(len(default_stft["frequency"]), 129)
        short = signal.stft(_sine(64, freq=250), rate=RATE, n_fft=16)
        self.assertEqual(short["hop"], 4)
        self.assertEqual(len(short["time"]), 16)
        hop_one = signal.stft(_impulse(8), rate=RATE, n_fft=4, hop=1)
        self.assertEqual(hop_one["hop"], 1)
        self.assertEqual(len(hop_one["time"]), 8)

        self.assertEqual(
            signal.lowpass(samples, rate=RATE, cutoff=400),
            signal.lowpass(samples, rate=RATE, cutoff=400, q=1 / math.sqrt(2)),
        )
        self.assertEqual(
            signal.highpass(samples, rate=RATE, cutoff=400),
            signal.highpass(samples, rate=RATE, cutoff=400, q=1 / math.sqrt(2)),
        )
        self.assertEqual(
            signal.bandpass(samples, rate=RATE, cutoff=400),
            signal.bandpass(samples, rate=RATE, cutoff=400, q=1.0),
        )

        rate_one = [[0.25, -0.25, 0.25, -0.25]]
        self.assertIsInstance(signal.dominant_frequency(rate_one, rate=1), float)
        self.assertEqual(signal.stft(rate_one, rate=1, n_fft=4)["rate"], 1)
        self.assertEqual(len(signal.lowpass(rate_one, rate=1, cutoff=0.25)[0]), 4)

        # RBJ cookbook at fs=8000, f0=1000 (π/4), Q=1/√2: alpha = 1/2.
        cutoff, q = 1000, 1 / math.sqrt(2)
        low = signal._rbj_biquad_coeffs("lowpass", RATE, cutoff, q)
        high = signal._rbj_biquad_coeffs("highpass", RATE, cutoff, q)
        band = signal._rbj_biquad_coeffs("bandpass", RATE, cutoff, q)
        self.assertAlmostEqual(low[0], 0.09763107293781748, places=12)
        self.assertAlmostEqual(low[1], 0.19526214587563495, places=12)
        self.assertAlmostEqual(low[2], 0.09763107293781748, places=12)
        self.assertAlmostEqual(low[3], -0.9428090415820635, places=12)
        self.assertAlmostEqual(low[4], 1 / 3, places=12)
        self.assertAlmostEqual(high[0], 0.5690355937288492, places=12)
        self.assertAlmostEqual(high[1], -1.1380711874576983, places=12)
        self.assertAlmostEqual(high[2], 0.5690355937288492, places=12)
        self.assertAlmostEqual(high[3], -0.9428090415820635, places=12)
        self.assertAlmostEqual(high[4], 1 / 3, places=12)
        self.assertAlmostEqual(band[0], 1 / 3, places=12)
        self.assertAlmostEqual(band[1], 0.0, places=12)
        self.assertAlmostEqual(band[2], -1 / 3, places=12)
        self.assertAlmostEqual(band[3], -0.9428090415820635, places=12)
        self.assertAlmostEqual(band[4], 1 / 3, places=12)
        band_q1 = signal._rbj_biquad_coeffs("bandpass", RATE, cutoff, 1.0)
        self.assertAlmostEqual(band_q1[0], 0.2612038749637414, places=12)
        self.assertAlmostEqual(band_q1[2], -0.2612038749637414, places=12)

        constant = [[0.5] * 2048]
        low_dc = signal.lowpass(constant, rate=RATE, cutoff=500)
        high_dc = signal.highpass(constant, rate=RATE, cutoff=500)
        band_dc = signal.bandpass(constant, rate=RATE, cutoff=500)
        self.assertAlmostEqual(low_dc[0][-1], 0.5, places=6)
        self.assertAlmostEqual(high_dc[0][-1], 0.0, places=6)
        self.assertAlmostEqual(band_dc[0][-1], 0.0, places=6)

    def test_new_functions_do_not_call_log_scale(self):

        source = (ROOT / "seqlib" / "signal.py").read_text(encoding="utf-8")
        start = source.index("def _is_power_of_two")
        end = source.index("def main(argv=None):")
        self.assertNotIn("log_scale", source[start:end])

    def test_feature_list_names_the_new_functions(self):
        doc = signal.__doc__
        for name in ("fft", "magnitude_spectrum", "stft", "dominant_frequency", "lowpass", "highpass", "bandpass"):
            self.assertIn(name, doc)


if __name__ == "__main__":
    unittest.main()
