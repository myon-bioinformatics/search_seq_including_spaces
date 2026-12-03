"""WAV I/O and level helpers in seqlib/signal.py (stdlib only; collected by pytest too).

    python3 -S -m unittest tests/test_audio_io.py
"""
from __future__ import annotations

import io, math, struct, sys, tempfile, tracemalloc, unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from seqlib import signal  # noqa: E402


SAMPWIDTHS = (1, 2, 3, 4)
RATE = 8000


def _sine(nframes, *, rate=RATE, freq=250, amp=0.5, channels=1):
    out = []
    for _ in range(channels):
        out.append([amp * math.sin(2 * math.pi * freq * index / rate) for index in range(nframes)])
    return out


def _impulse(nframes, *, at=0, amp=1.0, channels=1):
    out = [[0.0] * nframes for _ in range(channels)]
    for channel in out:
        channel[at] = amp
    return out


def _silence(nframes, *, channels=1):
    return [[0.0] * nframes for _ in range(channels)]


def _quantize(samples, sampwidth):
    scale = 1 << (8 * sampwidth - 1)
    quantized = []
    for channel in samples:
        frames = []
        for value in channel:
            integer = round(value * scale)
            if integer == scale:
                integer = scale - 1
            frames.append(integer / scale)
        quantized.append(frames)
    return quantized


def _extensible_wav_bytes(*, pcm=True, bits=16, valid_bits=None, data=b"\x00\x00"):
    if valid_bits is None:
        valid_bits = bits
    subtype = bytes.fromhex("0100000000001000800000aa00389b71" if pcm else "0300000000001000800000aa00389b71")
    extra = struct.pack("<HHL", 22, valid_bits, 0) + subtype
    return _pcm_wav_bytes(fmt=0xFFFE, bits=bits, data=data, fmt_extra=extra)


def _pcm_wav_bytes(*, fmt=1, channels=1, rate=RATE, bits=16, data=b"\x00\x00", fmt_extra=b"", data_size=None):
    blockalign = max((bits + 7) // 8, 1) * max(channels, 0)
    byterate = (rate * blockalign) if rate > 0 else 0
    fmt_core = struct.pack("<HHIIHH", fmt, channels, rate, byterate, blockalign, bits) + fmt_extra
    declared = len(data) if data_size is None else data_size
    fmt_pad = b"\x00" if len(fmt_core) % 2 else b""
    data_pad = b"\x00" if data_size is None and declared % 2 else b""
    riff_size = 4 + (8 + len(fmt_core) + len(fmt_pad)) + (8 + declared + len(data_pad))
    return (
        b"RIFF" + struct.pack("<I", riff_size) + b"WAVE"
        + b"fmt " + struct.pack("<I", len(fmt_core)) + fmt_core + fmt_pad
        + b"data" + struct.pack("<I", declared) + data + data_pad
    )


class _NonSeekable:
    def __init__(self, data):
        self._buf = io.BytesIO(data)

    def read(self, n=-1):
        return self._buf.read(n)

    def tell(self):
        raise OSError("not seekable")

    def seek(self, *args, **kwargs):
        raise OSError("not seekable")


def _huge_declared_wav(chunk, size, *, with_fmt=False):
    parts = [b"RIFF", struct.pack("<I", 0xFFFFFFFF), b"WAVE"]
    if with_fmt:
        fmt = struct.pack("<HHIIHH", 1, 1, RATE, RATE * 2, 2, 16)
        parts.append(b"fmt " + struct.pack("<I", 16) + fmt)
    parts.append(chunk + struct.pack("<I", size))
    return b"".join(parts)


def _wav_data_payload(path):
    blob = Path(path).read_bytes()
    offset = 12
    while offset + 8 <= len(blob):
        name = blob[offset:offset + 4]
        size = int.from_bytes(blob[offset + 4:offset + 8], "little")
        start = offset + 8
        if name == b"data":
            return blob[start:start + size]
        offset = start + size + (size % 2)
    raise AssertionError("data chunk not found")


class AudioIoTests(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self._tmp.name)

    def tearDown(self):
        self._tmp.cleanup()

    def _path(self, name="t.wav"):
        return self.dir / name

    def _roundtrip(self, samples, *, sampwidth, rate=RATE, name="t.wav"):
        path = self._path(name)
        signal.write_wav(path, samples, rate=rate, sampwidth=sampwidth)
        data = signal.read_wav(path)
        self.assertEqual(data["rate"], rate)
        self.assertEqual(data["sampwidth"], sampwidth)
        self.assertEqual(data["channels"], len(samples))
        expected = _quantize(samples, sampwidth)
        self.assertEqual(len(data["samples"]), len(expected))
        for got, want in zip(data["samples"], expected):
            self.assertEqual(len(got), len(want))
            for left, right in zip(got, want):
                self.assertEqual(left, right)
        return data

    def test_roundtrip_sine_silence_impulse_all_widths(self):
        sine = _sine(64)
        silence = _silence(64)
        impulse = _impulse(64, at=3, amp=1.0)
        for sampwidth in SAMPWIDTHS:
            with self.subTest(sampwidth=sampwidth, kind="sine"):
                self._roundtrip(sine, sampwidth=sampwidth, name=f"sine-{sampwidth}.wav")
            with self.subTest(sampwidth=sampwidth, kind="silence"):
                data = self._roundtrip(silence, sampwidth=sampwidth, name=f"silence-{sampwidth}.wav")
                self.assertEqual(data["samples"], silence)
            with self.subTest(sampwidth=sampwidth, kind="impulse"):
                self._roundtrip(impulse, sampwidth=sampwidth, name=f"impulse-{sampwidth}.wav")

    def test_roundtrip_stereo_all_widths(self):
        samples = [[0.5, -1.0, 0.0, 1.0], [-0.25, 0.0, 0.5, -0.5]]
        for sampwidth in SAMPWIDTHS:
            with self.subTest(sampwidth=sampwidth):
                self._roundtrip(samples, sampwidth=sampwidth, name=f"stereo-{sampwidth}.wav")

    def test_write_full_scale_maps_to_pcm_max(self):
        samples = [[-1.0, 0.0, 1.0]]
        expected = {
            1: bytes([0, 128, 255]),
            2: bytes([0x00, 0x80, 0x00, 0x00, 0xFF, 0x7F]),
            3: bytes([0x00, 0x00, 0x80, 0x00, 0x00, 0x00, 0xFF, 0xFF, 0x7F]),
            4: bytes([0x00, 0x00, 0x00, 0x80, 0x00, 0x00, 0x00, 0x00, 0xFF, 0xFF, 0xFF, 0x7F]),
        }
        for sampwidth in SAMPWIDTHS:
            with self.subTest(sampwidth=sampwidth):
                path = self._path(f"full-{sampwidth}.wav")
                signal.write_wav(path, samples, rate=RATE, sampwidth=sampwidth)
                self.assertEqual(_wav_data_payload(path), expected[sampwidth])
                data = signal.read_wav(path)
                scale = 1 << (8 * sampwidth - 1)
                self.assertEqual(data["samples"][0][0], -1.0)
                self.assertEqual(data["samples"][0][1], 0.0)
                self.assertEqual(data["samples"][0][2], (scale - 1) / scale)

    def test_default_sampwidth_is_16bit(self):
        path = self._path()
        signal.write_wav(path, [[0.0, -1.0]], rate=RATE)
        data = signal.read_wav(path)
        self.assertEqual(data["sampwidth"], 2)
        self.assertEqual(data["samples"], [[0.0, -1.0]])

    def test_zero_frames_roundtrip(self):
        path = self._path()
        signal.write_wav(path, [[], []], rate=RATE, sampwidth=2)
        data = signal.read_wav(path)
        self.assertEqual(data["channels"], 2)
        self.assertEqual(data["samples"], [[], []])
        self.assertEqual(signal.peak_amplitude(data["samples"]), 0.0)
        self.assertEqual(signal.rms_amplitude(data["samples"]), 0.0)
        self.assertIsNone(signal.peak_dbfs(data["samples"]))
        self.assertIsNone(signal.rms_dbfs(data["samples"]))
        self.assertEqual(signal.normalize(data["samples"]), [[], []])
        self.assertEqual(signal.mix_mono(data["samples"]), [[]])

    def test_mix_mono_stereo_and_three_channels(self):
        stereo = [[1.0, 0.0, -1.0], [1.0, 1.0, 1.0]]
        self.assertEqual(signal.mix_mono(stereo), [[1.0, 0.5, 0.0]])
        triple = [[1.0, 0.0], [0.0, 1.0], [0.5, 0.5]]
        mixed = signal.mix_mono(triple)
        self.assertEqual(len(mixed), 1)
        self.assertEqual(mixed[0][0], (1.0 + 0.0 + 0.5) / 3)
        self.assertEqual(mixed[0][1], (0.0 + 1.0 + 0.5) / 3)

    def test_mix_mono_one_channel_is_a_copy(self):
        source = [[0.5, -0.25]]
        mixed = signal.mix_mono(source)
        self.assertEqual(mixed, source)
        source[0][0] = 0.0
        self.assertEqual(mixed[0][0], 0.5)

    def test_normalize_scales_to_peak_and_leaves_silence(self):
        scaled = signal.normalize([[0.5, -0.25], [0.1, 0.0]], peak=1.0)
        self.assertEqual(scaled, [[1.0, -0.5], [0.2, 0.0]])
        half = signal.normalize([[1.0, -0.5]], peak=0.5)
        self.assertEqual(half, [[0.5, -0.25]])
        silence = [[0.0, 0.0], [0.0, 0.0]]
        out = signal.normalize(silence, peak=0.8)
        self.assertEqual(out, silence)
        silence[0][0] = 1.0
        self.assertEqual(out[0][0], 0.0)

    def test_normalize_rejects_bad_peak(self):
        samples = [[0.5]]
        for peak in (0, -1, 0.0, True, False, float("inf"), float("nan"), "1"):
            with self.subTest(peak=peak):
                with self.assertRaises(ValueError):
                    signal.normalize(samples, peak=peak)

    def test_peak_and_rms_use_all_channels(self):
        samples = [[-0.5, 0.25], [0.75, -1.0]]
        self.assertEqual(signal.peak_amplitude(samples), 1.0)
        # mean of squares = (0.25 + 0.0625 + 0.5625 + 1.0) / 4 = 1.875 / 4
        self.assertEqual(signal.rms_amplitude(samples), math.sqrt(1.875 / 4))
        self.assertEqual(signal.peak_dbfs(samples), 20 * math.log10(1.0))
        self.assertEqual(signal.rms_dbfs(samples), 20 * math.log10(math.sqrt(1.875 / 4)))
        half = [[0.5, -0.5]]
        self.assertEqual(signal.peak_dbfs(half), 20 * math.log10(0.5))
        self.assertEqual(signal.rms_dbfs(half), 20 * math.log10(0.5))

    def test_silence_dbfs_is_none(self):
        silence = [[0.0, 0.0]]
        self.assertEqual(signal.peak_amplitude(silence), 0.0)
        self.assertEqual(signal.rms_amplitude(silence), 0.0)
        self.assertIsNone(signal.peak_dbfs(silence))
        self.assertIsNone(signal.rms_dbfs(silence))
        empty = [[]]
        self.assertEqual(signal.peak_amplitude(empty), 0.0)
        self.assertEqual(signal.rms_amplitude(empty), 0.0)
        self.assertIsNone(signal.peak_dbfs(empty))
        self.assertIsNone(signal.rms_dbfs(empty))

    def test_impulse_levels(self):
        impulse = _impulse(4, at=1, amp=1.0)
        self.assertEqual(signal.peak_amplitude(impulse), 1.0)
        self.assertEqual(signal.rms_amplitude(impulse), math.sqrt(1.0 / 4))
        self.assertEqual(signal.peak_dbfs(impulse), 0.0)
        self.assertEqual(signal.rms_dbfs(impulse), 20 * math.log10(math.sqrt(1.0 / 4)))

    def test_write_rejects_values_outside_unit_range(self):
        path = self._path()
        with self.assertRaises(ValueError):
            signal.write_wav(path, [[1.0000000000000002]], rate=RATE)
        with self.assertRaises(ValueError):
            signal.write_wav(path, [[-1.01]], rate=RATE)
        self.assertFalse(path.exists())

    def test_write_rejects_bad_rate_and_sampwidth(self):
        samples = [[0.0]]
        path = self._path()
        for rate in (0, -1, 44100.0, True, False, "8000"):
            with self.subTest(rate=rate):
                with self.assertRaises(ValueError):
                    signal.write_wav(path, samples, rate=rate)
        for sampwidth in (0, 5, -1, 1.0, True, False, None):
            with self.subTest(sampwidth=sampwidth):
                with self.assertRaises(ValueError):
                    signal.write_wav(path, samples, rate=RATE, sampwidth=sampwidth)

    def test_samples_structure_errors(self):
        path = self._path()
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
            [[float("-inf")]],
            [[True]],
            [[False]],
        )
        for samples in cases:
            with self.subTest(samples=samples):
                with self.assertRaises(ValueError):
                    signal.peak_amplitude(samples)
                with self.assertRaises(ValueError):
                    signal.write_wav(path, samples, rate=RATE)

    def test_integers_in_range_are_accepted(self):
        data = self._roundtrip([[-1, 0, 1]], sampwidth=2, name="ints.wav")
        self.assertEqual(data["samples"][0][0], -1.0)
        self.assertEqual(data["samples"][0][1], 0.0)
        self.assertEqual(data["samples"][0][2], 32767 / 32768)

    def test_read_rejects_non_pcm_and_invalid_headers(self):
        cases = {
            "ieee.wav": _pcm_wav_bytes(fmt=3, bits=32, data=b"\x00\x00\x00\x00"),
            "extensible-float.wav": _extensible_wav_bytes(pcm=False, bits=32, data=b"\x00\x00\x00\x00"),
            "extensible-short.wav": _pcm_wav_bytes(fmt=0xFFFE, bits=16, data=b"\x00\x00"),
            "alaw.wav": _pcm_wav_bytes(fmt=6, bits=8, data=b"\x00"),
            "no-fmt.wav": b"RIFF" + struct.pack("<I", 4) + b"WAVE",
            "not-wave.wav": b"RIFF" + struct.pack("<I", 4) + b"AAAA",
            "short-fmt.wav": (
                b"RIFF" + struct.pack("<I", 4 + 8 + 2) + b"WAVE"
                + b"fmt " + struct.pack("<I", 16) + b"\x00\x00"
            ),
            "bits40.wav": _pcm_wav_bytes(bits=40, data=b"\x00\x00\x00\x00\x00"),
            "bits0.wav": _pcm_wav_bytes(bits=0, data=b"\x00"),
            "channels0.wav": _pcm_wav_bytes(channels=0, data=b""),
            "rate0.wav": _pcm_wav_bytes(rate=0, data=b"\x00\x00"),
            "truncated.wav": _pcm_wav_bytes(data=b"\x00\x00", data_size=8),
            "empty.wav": b"",
            "text.wav": b"hello",
            "not-riff.wav": b"XXXXXXXXXXXX",
            "tiny-riff.wav": b"RIFF" + struct.pack("<I", 3) + b"WAV",
            "fmt-14.wav": (
                b"RIFF" + struct.pack("<I", 4 + 8 + 14) + b"WAVE"
                + b"fmt " + struct.pack("<I", 14) + b"\x00" * 14
            ),
            "no-data.wav": (
                b"RIFF" + struct.pack("<I", 4 + 8 + 16) + b"WAVE"
                + b"fmt " + struct.pack("<I", 16)
                + struct.pack("<HHIIHH", 1, 1, RATE, RATE * 2, 2, 16)
            ),
            "fmt-oversize.wav": (
                b"RIFF" + struct.pack("<I", 4 + 8 + 4) + b"WAVE"
                + b"fmt " + struct.pack("<I", 16) + b"\x00\x00\x00\x00"
            ),
            "bits12.wav": _pcm_wav_bytes(bits=12, data=b"\x00\x00"),
            "bits20.wav": _pcm_wav_bytes(bits=20, data=b"\x00\x00\x00"),
            "extensible-valid-20.wav": _extensible_wav_bytes(pcm=True, bits=24, valid_bits=20, data=b"\x00\x00\x00"),
            "partial-frame.wav": _pcm_wav_bytes(bits=16, data=b"\x00\x00\x00"),
            "missing-pad.wav": (
                b"RIFF" + struct.pack("<I", 4 + 8 + 16 + 8 + 1) + b"WAVE"
                + b"fmt " + struct.pack("<I", 16)
                + struct.pack("<HHIIHH", 1, 1, RATE, RATE * 2, 2, 16)
                + b"JUNK" + struct.pack("<I", 1) + b"x"
            ),
        }
        for name, blob in cases.items():
            path = self._path(name)
            path.write_bytes(blob)
            with self.subTest(name=name):
                with self.assertRaises(ValueError):
                    signal.read_wav(path)

    def test_read_accepts_extensible_pcm(self):
        path = self._path("extensible-pcm.wav")
        path.write_bytes(_extensible_wav_bytes(pcm=True, bits=16, data=bytes([0x00, 0x80])))
        data = signal.read_wav(path)
        self.assertEqual(data["sampwidth"], 2)
        self.assertEqual(data["samples"], [[-1.0]])

    def test_read_accepts_extensible_pcm_valid_bits_zero(self):
        path = self._path("extensible-valid-0.wav")
        path.write_bytes(_extensible_wav_bytes(pcm=True, bits=16, valid_bits=0, data=bytes([0x00, 0x80])))
        data = signal.read_wav(path)
        self.assertEqual(data["sampwidth"], 2)
        self.assertEqual(data["samples"], [[-1.0]])

    def test_read_rejects_non_container_bit_depth(self):
        for name, blob in (
            ("bits12.wav", _pcm_wav_bytes(bits=12, data=b"\x00\x00")),
            ("bits20.wav", _pcm_wav_bytes(bits=20, data=b"\x00\x00\x00")),
        ):
            path = self._path(name)
            path.write_bytes(blob)
            with self.subTest(name=name):
                with self.assertRaises(ValueError):
                    signal.read_wav(path)

    def test_read_rejects_extensible_valid_bits_mismatch(self):
        path = self._path("extensible-valid-20.wav")
        path.write_bytes(_extensible_wav_bytes(pcm=True, bits=24, valid_bits=20, data=b"\x00\x00\x00"))
        with self.assertRaises(ValueError):
            signal.read_wav(path)

    def test_read_accepts_odd_length_8bit_data(self):
        path = self._path("odd8.wav")
        path.write_bytes(_pcm_wav_bytes(bits=8, data=b"\x00"))
        data = signal.read_wav(path)
        self.assertEqual(data["sampwidth"], 1)
        self.assertEqual(data["samples"], [[-1.0]])

    def test_read_accepts_data_chunk_before_fmt(self):
        body = _pcm_wav_bytes(bits=16, data=bytes([0x00, 0x80]))
        # body layout: RIFF(12) + fmt(8+16) + data(...)
        fmt = body[12:12 + 8 + 16]
        data_chunk = body[12 + 8 + 16:]
        swapped = body[:12] + data_chunk + fmt
        path = self._path("data-first.wav")
        path.write_bytes(swapped)
        data = signal.read_wav(path)
        self.assertEqual(data["samples"], [[-1.0]])

    def test_read_accepts_odd_sized_chunk_before_fmt(self):
        body = _pcm_wav_bytes(data=bytes([0x00, 0x80]))
        # Insert a 1-byte JUNK chunk (odd size, needs a pad byte) after WAVE.
        junk = b"JUNK" + struct.pack("<I", 1) + b"x\x00"
        size = int.from_bytes(body[4:8], "little") + len(junk)
        path = self._path("junk-odd.wav")
        path.write_bytes(body[:4] + struct.pack("<I", size) + body[8:12] + junk + body[12:])
        data = signal.read_wav(path)
        self.assertEqual(data["samples"], [[-1.0]])

    def test_available_bytes_is_none_when_unseekable(self):
        self.assertIsNone(signal._available_bytes(_NonSeekable(b"xxxx")))

    def test_read_rejects_huge_declared_sizes_without_large_allocation(self):
        cases = {
            "huge-junk.wav": _huge_declared_wav(b"JUNK", 0xFFFFFFF0),
            "huge-data.wav": _huge_declared_wav(b"data", 0x7FFFFFFF, with_fmt=True),
            "huge-fmt.wav": _huge_declared_wav(b"fmt ", 0x7FFFFFFF),
            "huge-junk-after-fmt.wav": _huge_declared_wav(b"JUNK", 0xFFFFFFF0, with_fmt=True),
        }
        peaks = {}
        for name, blob in cases.items():
            self.assertLess(len(blob), 64)
            path = self._path(name)
            path.write_bytes(blob)
            tracemalloc.start()
            try:
                with self.assertRaises(ValueError):
                    signal.read_wav(path)
                _current, peak = tracemalloc.get_traced_memory()
            finally:
                tracemalloc.stop()
            peaks[name] = peak
            with self.subTest(name=name):
                self.assertLess(peak, 1024 * 1024)
        # Keep the measured peaks on the test object for the report.
        self.__class__.huge_size_peaks = peaks

    def test_parse_rejects_huge_declared_sizes_on_nonseekable(self):
        blob = _huge_declared_wav(b"JUNK", 0xFFFFFFF0, with_fmt=True)
        tracemalloc.start()
        try:
            with self.assertRaises(ValueError):
                signal._parse_pcm_wav(_NonSeekable(blob))
            _current, peak = tracemalloc.get_traced_memory()
        finally:
            tracemalloc.stop()
        self.assertLess(peak, 1024 * 1024)
        self.__class__.nonseekable_huge_peak = peak

    def test_parse_accepts_valid_wav_on_nonseekable(self):
        body = _pcm_wav_bytes(bits=16, data=bytes([0x00, 0x80]))
        # Empty JUNK (size 0) plus a 1-byte JUNK with pad, both before fmt.
        junk = b"JUNK" + struct.pack("<I", 0) + b"JUNK" + struct.pack("<I", 1) + b"x\x00"
        size = int.from_bytes(body[4:8], "little") + len(junk)
        blob = body[:4] + struct.pack("<I", size) + body[8:12] + junk + body[12:]
        data = signal._parse_pcm_wav(_NonSeekable(blob))
        self.assertEqual(data["samples"], [[-1.0]])

    def test_parse_steps_over_large_payloads_when_unseekable(self):
        frames = 40000
        samples = [[0.0] * frames]
        path = self._path("long.wav")
        signal.write_wav(path, samples, rate=RATE, sampwidth=2)
        blob = path.read_bytes()
        self.assertGreater(len(blob), 65536)
        junk_size = 70000
        junk = b"JUNK" + struct.pack("<I", junk_size) + b"\x00" * junk_size
        size = int.from_bytes(blob[4:8], "little") + len(junk)
        blob = blob[:4] + struct.pack("<I", size) + blob[8:12] + junk + blob[12:]
        data = signal._parse_pcm_wav(_NonSeekable(blob))
        self.assertEqual(data["sampwidth"], 2)
        self.assertEqual(len(data["samples"][0]), frames)
        self.assertEqual(data["samples"][0][0], 0.0)

    def test_read_accepts_empty_junk_chunk(self):
        body = _pcm_wav_bytes(bits=16, data=bytes([0x00, 0x80]))
        junk = b"JUNK" + struct.pack("<I", 0)
        size = int.from_bytes(body[4:8], "little") + len(junk)
        blob = body[:4] + struct.pack("<I", size) + body[8:12] + junk + body[12:]
        path = self._path("empty-junk.wav")
        path.write_bytes(blob)
        self.assertEqual(signal.read_wav(path)["samples"], [[-1.0]])

    def test_parse_accepts_zero_frames_on_nonseekable(self):
        body = _pcm_wav_bytes(bits=16, data=b"")
        data = signal._parse_pcm_wav(_NonSeekable(body))
        self.assertEqual(data["samples"], [[]])

    def test_parse_rejects_truncated_payload_on_nonseekable(self):
        fmt = struct.pack("<HHIIHH", 1, 1, RATE, RATE * 2, 2, 16)
        head = b"RIFF" + struct.pack("<I", 0x1000) + b"WAVE"
        fmt_chunk = b"fmt " + struct.pack("<I", 16) + fmt
        short_data = head + fmt_chunk + b"data" + struct.pack("<I", 16) + b"xxxx"
        with self.assertRaises(ValueError):
            signal._parse_pcm_wav(_NonSeekable(short_data))
        short_junk = head + fmt_chunk + b"JUNK" + struct.pack("<I", 16)
        with self.assertRaises(ValueError):
            signal._parse_pcm_wav(_NonSeekable(short_junk))

    def test_parse_rejects_short_read_when_length_is_overreported(self):
        fmt = struct.pack("<HHIIHH", 1, 1, RATE, RATE * 2, 2, 16)
        blob = (
            b"RIFF" + struct.pack("<I", 0x1000) + b"WAVE"
            + b"fmt " + struct.pack("<I", 16) + fmt
            + b"data" + struct.pack("<I", 100) + b"xxxx"
        )

        class Inflated:
            def __init__(self, data, extra):
                self._buf = io.BytesIO(data)
                self._end = len(data) + extra
                self._at_fake_end = False

            def read(self, n=-1):
                self._at_fake_end = False
                return self._buf.read(n)

            def tell(self):
                if self._at_fake_end:
                    return self._end
                return self._buf.tell()

            def seek(self, off, whence=0):
                if whence == 2:
                    self._at_fake_end = True
                    return self._end + off
                self._at_fake_end = False
                self._buf.seek(off, whence)
                return self._buf.tell()

        with self.assertRaises(ValueError):
            signal._parse_pcm_wav(Inflated(blob, extra=0x1000))

    def test_missing_file_is_file_not_found(self):
        with self.assertRaises(FileNotFoundError):
            signal.read_wav(self._path("missing.wav"))

    def test_stereo_mixdown_after_roundtrip(self):
        samples = [[1.0, 0.0, -0.5], [0.0, 1.0, -0.5]]
        data = self._roundtrip(samples, sampwidth=2, name="mix.wav")
        mixed = signal.mix_mono(data["samples"])
        expected = [[(left + right) / 2 for left, right in zip(data["samples"][0], data["samples"][1])]]
        self.assertEqual(mixed, expected)
        self.assertEqual(expected[0][2], -0.5)


if __name__ == "__main__":
    unittest.main()
