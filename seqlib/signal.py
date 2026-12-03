"""Scientific sampled-signal processing: PCM WAV, levels, fft, magnitude_spectrum,
stft, dominant_frequency, lowpass, highpass, bandpass and silence detection.

Transferred from SakAnalytics a7ed28d5b632de62377c6b9a951ca1c80b79bcf1 (MIT). Channel × frame;
standard library only. Numerical sampling of sinusoids stays in seqlib.wave.
"""
from __future__ import annotations

import math


def _pcm_scale(sampwidth):
    return 1 << (8 * sampwidth - 1)


def _require_samples(samples):
    """Return ``(channels, nframes)``. Each channel is a list of finite floats."""
    if isinstance(samples, (str, bytes)) or not hasattr(samples, "__iter__"):
        raise ValueError("samples must be a nonempty sequence of channels")
    channels = []
    nframes = None
    for channel in samples:
        if isinstance(channel, (str, bytes)) or not hasattr(channel, "__iter__"):
            raise ValueError("each channel must be a sequence of finite numbers")
        frames = []
        for value in channel:
            if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
                raise ValueError("sample values must be finite numbers")
            frames.append(float(value))
        if nframes is None:
            nframes = len(frames)
        elif len(frames) != nframes:
            raise ValueError("all channels must have the same number of frames")
        channels.append(frames)
    if not channels:
        raise ValueError("samples must contain at least one channel")
    return channels, nframes


def _quantize(value, sampwidth):
    scale = _pcm_scale(sampwidth)
    integer = round(value * scale)
    if integer == scale:
        integer = scale - 1
    return integer


def _pack_frames(channels, sampwidth):
    import struct
    nchannels = len(channels)
    nframes = len(channels[0])
    raw = bytearray(nframes * nchannels * sampwidth)
    offset = 0
    for index in range(nframes):
        for channel in channels:
            integer = _quantize(channel[index], sampwidth)
            if sampwidth == 1:
                raw[offset] = integer + 128
                offset += 1
            elif sampwidth == 2:
                struct.pack_into("<h", raw, offset, integer)
                offset += 2
            elif sampwidth == 3:
                unsigned = integer & 0xFFFFFF
                raw[offset] = unsigned & 0xFF
                raw[offset + 1] = (unsigned >> 8) & 0xFF
                raw[offset + 2] = (unsigned >> 16) & 0xFF
                offset += 3
            else:
                struct.pack_into("<i", raw, offset, integer)
                offset += 4
    return bytes(raw)


def _unpack_frames(raw, nchannels, sampwidth):
    import struct
    scale = _pcm_scale(sampwidth)
    nframes = len(raw) // (nchannels * sampwidth)
    samples = [[] for _ in range(nchannels)]
    offset = 0
    for _ in range(nframes):
        for channel in range(nchannels):
            if sampwidth == 1:
                integer = raw[offset] - 128
                offset += 1
            elif sampwidth == 2:
                integer = struct.unpack_from("<h", raw, offset)[0]
                offset += 2
            elif sampwidth == 3:
                unsigned = raw[offset] | (raw[offset + 1] << 8) | (raw[offset + 2] << 16)
                integer = unsigned - 0x1000000 if unsigned >= 0x800000 else unsigned
                offset += 3
            else:
                integer = struct.unpack_from("<i", raw, offset)[0]
                offset += 4
            samples[channel].append(integer / scale)
    return samples



_WAVE_FORMAT_PCM = 1
_WAVE_FORMAT_EXTENSIBLE = 0xFFFE
_KSDATAFORMAT_SUBTYPE_PCM = bytes.fromhex("0100000000001000800000aa00389b71")
_PCM_BITS = (8, 16, 24, 32)


def _available_bytes(handle):
    """Remaining bytes in ``handle``, or ``None`` if the length is unknown."""
    import os
    try:
        here = handle.tell()
        handle.seek(0, os.SEEK_END)
        end = handle.tell()
        handle.seek(here, os.SEEK_SET)
    except OSError:
        return None
    return max(0, end - here)


def _read_stepped(handle, count):
    """Read ``count`` bytes in small steps. Does not request ``count`` up front."""
    chunks = []
    left = count
    while left:
        piece = handle.read(min(left, 65536))
        if not piece:
            raise ValueError("unsupported or invalid WAV: unexpected end of file")
        chunks.append(piece)
        left -= len(piece)
    if len(chunks) == 1:
        return chunks[0]
    return b"".join(chunks)


def _skip_stepped(handle, count):
    left = count
    while left:
        piece = handle.read(min(left, 65536))
        if not piece:
            raise ValueError("unsupported or invalid WAV: unexpected end of file")
        left -= len(piece)


def _parse_pcm_wav(handle):
    """Parse uncompressed integer PCM from an open binary handle."""
    import os
    import struct

    def read_exact(count):
        data = handle.read(count)
        if len(data) != count:
            raise ValueError("unsupported or invalid WAV: unexpected end of file")
        return data
    if read_exact(4) != b"RIFF":
        raise ValueError("unsupported or invalid WAV: file does not start with RIFF id")
    riff_size = struct.unpack("<I", read_exact(4))[0]
    if riff_size < 4:
        raise ValueError("unsupported or invalid WAV: not a WAVE file")
    if read_exact(4) != b"WAVE":
        raise ValueError("unsupported or invalid WAV: not a WAVE file")
    remaining = riff_size - 4
    known = _available_bytes(handle)
    seekable = known is not None
    if seekable:
        remaining = min(remaining, known)

    def read_limited(count):
        nonlocal remaining
        if count > remaining:
            raise ValueError("unsupported or invalid WAV: unexpected end of file")
        if seekable:
            data = handle.read(count) if count else b""
            if len(data) != count:
                raise ValueError("unsupported or invalid WAV: unexpected end of file")
        else:
            data = _read_stepped(handle, count)
        remaining -= count
        return data

    def skip_limited(count):
        nonlocal remaining
        if count > remaining:
            raise ValueError("unsupported or invalid WAV: unexpected end of file")
        if count:
            if seekable:
                handle.seek(count, os.SEEK_CUR)
            else:
                _skip_stepped(handle, count)
        remaining -= count

    fmt_payload = None
    raw = None
    while remaining >= 8:
        name, size = struct.unpack("<4sI", read_limited(8))
        if name == b"fmt " and fmt_payload is None:
            fmt_payload = read_limited(size)
        elif name == b"data" and raw is None:
            raw = read_limited(size)
        else:
            skip_limited(size)
        # wave (and some writers) omit the pad on a final odd-sized chunk.
        if size % 2 and remaining >= 1:
            skip_limited(1)
        if fmt_payload is not None and raw is not None:
            break
    if fmt_payload is None or len(fmt_payload) < 16:
        raise ValueError("unsupported or invalid WAV: fmt chunk missing or too short")
    if raw is None:
        raise ValueError("unsupported or invalid WAV: data chunk missing")
    format_tag, nchannels, rate, _avg, _align, bits = struct.unpack_from("<HHIIHH", fmt_payload, 0)
    if format_tag == _WAVE_FORMAT_EXTENSIBLE and len(fmt_payload) >= 40:
        if fmt_payload[24:40] != _KSDATAFORMAT_SUBTYPE_PCM:
            raise ValueError("only uncompressed PCM WAV is supported")
        valid_bits = struct.unpack_from("<H", fmt_payload, 18)[0]
        if valid_bits != 0 and valid_bits != bits:
            raise ValueError("wValidBitsPerSample must be 0 or equal to the container width")
    elif format_tag != _WAVE_FORMAT_PCM:
        raise ValueError("only uncompressed PCM WAV is supported")
    if bits not in _PCM_BITS:
        raise ValueError("PCM bit depth must be 8, 16, 24 or 32, got " + repr(bits))
    if nchannels < 1:
        raise ValueError("WAV must have at least one channel")
    if rate < 1:
        raise ValueError("rate must be a positive integer")
    sampwidth = bits // 8
    frame_size = sampwidth * nchannels
    if len(raw) % frame_size:
        raise ValueError("WAV frame data length does not match header")
    samples = _unpack_frames(raw, nchannels, sampwidth)
    return {"rate": rate, "sampwidth": sampwidth, "channels": nchannels, "samples": samples}


def _read_pcm_wav(path):
    """Read uncompressed integer PCM (including EXTENSIBLE PCM) without wave."""
    import os
    with open(os.fspath(path), "rb") as handle:
        return _parse_pcm_wav(handle)



def read_wav(path):
    """Read a PCM WAV file as ``{rate, sampwidth, channels, samples}``.

    ``samples`` is channel × frame, with values in ``[-1, 1]``. Only
    uncompressed integer PCM of 8, 16, 24 or 32 bits is accepted (8-bit
    unsigned, others signed little-endian), including WAVE_FORMAT_EXTENSIBLE
    whose subtype is integer PCM. ``wBitsPerSample`` must be 8, 16, 24 or 32.
    For EXTENSIBLE, ``wValidBitsPerSample`` must be 0 or equal to that width.
    Any other encoding or bit depth raises ValueError.
    """
    return _read_pcm_wav(path)


def write_wav(path, samples, *, rate, sampwidth=2):
    """Write ``samples`` (channel × frame, values in ``[-1, 1]``) as PCM WAV.

    ``sampwidth`` is the byte width (1, 2, 3 or 4). Values outside ``[-1, 1]``,
    a non-finite value, or channels of unequal length raise ValueError.
    ``1.0`` is stored as the maximum positive PCM value for that width.
    """
    import os
    import wave
    if isinstance(sampwidth, bool) or not isinstance(sampwidth, int) or sampwidth not in (1, 2, 3, 4):
        raise ValueError("sampwidth must be 1, 2, 3 or 4")
    if isinstance(rate, bool) or not isinstance(rate, int) or rate < 1:
        raise ValueError("rate must be a positive integer")
    channels, _nframes = _require_samples(samples)
    for channel in channels:
        for value in channel:
            if value < -1.0 or value > 1.0:
                raise ValueError("sample values must be finite and inside [-1, 1]")
    raw = _pack_frames(channels, sampwidth)
    with wave.open(os.fspath(path), "wb") as handle:
        handle.setnchannels(len(channels))
        handle.setsampwidth(sampwidth)
        handle.setframerate(rate)
        handle.writeframes(raw)


def mix_mono(samples):
    """Average every channel into one. The result is ``[[frame, ...]]``."""
    channels, nframes = _require_samples(samples)
    if len(channels) == 1:
        return [channels[0][:]]
    count = len(channels)
    return [[sum(channel[index] for channel in channels) / count for index in range(nframes)]]


def normalize(samples, *, peak=1.0):
    """Scale so the peak amplitude becomes ``peak``. Silence is returned unchanged."""
    if isinstance(peak, bool) or not isinstance(peak, (int, float)) or not math.isfinite(peak) or peak <= 0:
        raise ValueError("peak must be a finite number greater than 0")
    channels, _nframes = _require_samples(samples)
    current = peak_amplitude(channels)
    if current == 0:
        return [channel[:] for channel in channels]
    gain = peak / current
    return [[value * gain for value in channel] for channel in channels]


def peak_amplitude(samples):
    """Maximum absolute sample across every channel and frame. Empty is 0.0."""
    channels, nframes = _require_samples(samples)
    if nframes == 0:
        return 0.0
    return max(abs(value) for channel in channels for value in channel)


def rms_amplitude(samples):
    """Root-mean-square over every channel and frame. Empty is 0.0."""
    channels, nframes = _require_samples(samples)
    if nframes == 0:
        return 0.0
    total = 0.0
    count = 0
    for channel in channels:
        for value in channel:
            total += value * value
            count += 1
    return math.sqrt(total / count)


def peak_dbfs(samples):
    """Peak level in dBFS (``20 * log10``). Silence returns ``None``, not ``-inf``."""
    peak = peak_amplitude(samples)
    if peak == 0:
        return None
    return 20 * math.log10(peak)


def rms_dbfs(samples):
    """RMS level in dBFS (``20 * log10``). Silence returns ``None``, not ``-inf``."""
    rms = rms_amplitude(samples)
    if rms == 0:
        return None
    return 20 * math.log10(rms)



def _is_power_of_two(length):
    return length >= 1 and length & (length - 1) == 0


def _require_real_sequence(values, name="values"):
    """A single-channel sequence of finite real numbers (not channel × frame)."""
    if isinstance(values, (str, bytes)) or not hasattr(values, "__iter__"):
        raise ValueError(name + " must be a sequence of finite numbers")
    items = []
    for value in values:
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
            raise ValueError(name + " must contain finite numbers")
        items.append(float(value))
    return items


def _require_rate(rate):
    if isinstance(rate, bool) or not isinstance(rate, int) or rate < 1:
        raise ValueError("rate must be a positive integer")
    return rate


def _require_cutoff(cutoff, rate, name="cutoff"):
    if isinstance(cutoff, bool) or not isinstance(cutoff, (int, float)) or not math.isfinite(cutoff):
        raise ValueError(name + " must be a finite number")
    nyquist = rate / 2.0
    if cutoff <= 0 or cutoff >= nyquist:
        raise ValueError(name + " must be greater than 0 and less than the Nyquist frequency (" + format(nyquist, "g") + " Hz)")
    return float(cutoff)


def _require_q(q):
    if isinstance(q, bool) or not isinstance(q, (int, float)) or not math.isfinite(q) or q <= 0:
        raise ValueError("q must be a finite number greater than 0")
    return float(q)


def _bit_reverse(index, bits):
    reversed_index = 0
    for _ in range(bits):
        reversed_index = (reversed_index << 1) | (index & 1)
        index >>= 1
    return reversed_index


def _fft_parts(real, imag):
    """In-place-style radix-2 Cooley–Tukey on parallel real/imag lists. Length is a power of 2."""
    length = len(real)
    bits = length.bit_length() - 1
    out_real = [0.0] * length
    out_imag = [0.0] * length
    for index in range(length):
        reversed_index = _bit_reverse(index, bits)
        out_real[reversed_index] = real[index]
        out_imag[reversed_index] = imag[index]
    size = 2
    while size <= length:
        half = size // 2
        angle_step = -2.0 * math.pi / size
        for start in range(0, length, size):
            for k in range(half):
                angle = angle_step * k
                wr = math.cos(angle)
                wi = math.sin(angle)
                odd_index = start + k + half
                even_index = start + k
                odd_real = out_real[odd_index]
                odd_imag = out_imag[odd_index]
                tr = wr * odd_real - wi * odd_imag
                ti = wr * odd_imag + wi * odd_real
                even_real = out_real[even_index]
                even_imag = out_imag[even_index]
                out_real[even_index] = even_real + tr
                out_imag[even_index] = even_imag + ti
                out_real[odd_index] = even_real - tr
                out_imag[odd_index] = even_imag - ti
        size *= 2
    for value in out_real:
        if not math.isfinite(value):
            raise ValueError("fft result must be finite")
    for value in out_imag:
        if not math.isfinite(value):
            raise ValueError("fft result must be finite")
    return out_real, out_imag


def _one_sided_magnitudes(bins):
    length = len(bins)
    half = length // 2 + 1
    magnitudes = []
    for real, imag in bins[:half]:
        magnitude = math.hypot(real, imag)
        if not math.isfinite(magnitude):
            raise ValueError("spectrum magnitude must be finite")
        magnitudes.append(magnitude)
    return magnitudes


def fft(values):
    """Forward DFT via radix-2 Cooley–Tukey.

    ``values`` is a single-channel sequence of finite real numbers, not the
    channel × frame layout. Its length must be a power of 2 (1, 2, 4, …).
    Other lengths, including 0, raise ValueError; this function does not
    zero-pad.

    Returns a list of ``[real, imag]`` bins (unnormalized, DC at index 0,
    Nyquist at ``N/2`` when ``N`` is even). The result is conjugate-symmetric.
    Every number is finite and safe for ``json.dumps(..., allow_nan=False)``.
    """
    items = _require_real_sequence(values)
    length = len(items)
    if not _is_power_of_two(length):
        raise ValueError("fft length must be a power of 2")
    imag = [0.0] * length
    real, imag = _fft_parts(items, imag)
    return [[re, im] for re, im in zip(real, imag)]


def magnitude_spectrum(samples):
    """One-sided magnitude spectrum of each channel.

    ``samples`` is channel × frame (finite values; they need not lie in
    ``[-1, 1]``). The frame count ``N`` must be a power of 2, as required by
    :func:`fft`. This function does not zero-pad.

    Returns a list of magnitude lists, one per channel. Each list has length
    ``N // 2 + 1`` and holds ``|X[k]|`` for ``k = 0..N/2`` (DC through Nyquist).
    Values are finite and nonnegative.
    """
    channels, nframes = _require_samples(samples)
    if not _is_power_of_two(nframes):
        raise ValueError("magnitude_spectrum length must be a power of 2")
    return [_one_sided_magnitudes(fft(channel)) for channel in channels]


def hann_periodic(length):
    return [0.5 - 0.5 * math.cos(2.0 * math.pi * index / length) for index in range(length)]


def stft(samples, *, rate, n_fft=256, hop=None, window="hann"):
    """Short-time Fourier transform. Returns data only (no drawing).

    ``samples`` is channel × frame. Each hop is windowed with a periodic
    Hann window of length ``n_fft`` (a power of 2, at least 2), then
    transformed with :func:`fft`. A partial tail is zero-padded to ``n_fft``.
    ``hop`` defaults to ``max(1, n_fft // 4)`` and must be a positive integer.
    ``window`` must be ``"hann"``.

    Returns a dict with ``rate``, ``n_fft``, ``hop``, ``window``,
    ``frequency`` (Hz for bins ``0..n_fft/2``), ``time`` (seconds at each
    frame start), and ``magnitude`` (channel × frame × bin). An empty
    recording (0 frames) yields empty ``time`` and empty per-channel frame
    lists. Every number is finite and safe for ``json.dumps(..., allow_nan=False)``.
    """
    rate = _require_rate(rate)
    if isinstance(n_fft, bool) or not isinstance(n_fft, int) or not _is_power_of_two(n_fft) or n_fft < 2:
        raise ValueError("n_fft must be a power of 2 and at least 2")
    if hop is None:
        hop = max(1, n_fft // 4)
    elif isinstance(hop, bool) or not isinstance(hop, int) or hop < 1:
        raise ValueError("hop must be a positive integer")
    if window != "hann":
        raise ValueError("window must be 'hann'")
    channels, nframes = _require_samples(samples)
    taper = hann_periodic(n_fft)
    frequencies = [index * rate / n_fft for index in range(n_fft // 2 + 1)]
    if nframes == 0:
        times = []
        magnitudes = [[] for _ in channels]
    else:
        starts = list(range(0, nframes, hop))
        times = [start / rate for start in starts]
        magnitudes = []
        for channel in channels:
            frames = []
            for start in starts:
                chunk = channel[start:start + n_fft]
                if len(chunk) < n_fft:
                    chunk = chunk + [0.0] * (n_fft - len(chunk))
                windowed = [value * weight for value, weight in zip(chunk, taper)]
                frames.append(_one_sided_magnitudes(fft(windowed)))
            magnitudes.append(frames)
    return {
        "rate": rate,
        "n_fft": n_fft,
        "hop": hop,
        "window": window,
        "frequency": frequencies,
        "time": times,
        "magnitude": magnitudes,
    }


def dominant_frequency(samples, *, rate):
    """Frequency in Hz of the largest one-sided magnitude bin, after mixing to mono.

    ``samples`` is channel × frame. Channels are averaged with :func:`mix_mono`.
    If the frame count is not a power of 2, the mono signal is zero-padded to
    the next power of 2. Exact silence (no frames, or every sample 0) returns
    ``None``, not ``0``. A nonzero constant (DC) returns ``0.0``. The search
    covers bins ``0..N/2`` inclusive; a tie takes the lowest frequency. The
    result is a finite float or ``None``, safe for ``json.dumps(..., allow_nan=False)``.
    """
    rate = _require_rate(rate)
    mono, nframes = _require_samples(mix_mono(samples))
    channel = mono[0]
    if nframes == 0 or all(value == 0 for value in channel):
        return None
    length = nframes
    if not _is_power_of_two(length):
        length = 1 << (length - 1).bit_length()
        channel = channel + [0.0] * (length - nframes)
    magnitudes = _one_sided_magnitudes(fft(channel))
    peak_index = 0
    peak = magnitudes[0]
    for index, magnitude in enumerate(magnitudes):
        if magnitude > peak:
            peak = magnitude
            peak_index = index
    return peak_index * rate / length


def _rbj_biquad_coeffs(kind, rate, cutoff, q):
    """RBJ Audio EQ Cookbook biquad, returned as ``(b0, b1, b2, a1, a2)`` already divided by ``a0``.

    ``kind`` is ``"lowpass"``, ``"highpass"``, or ``"bandpass"``. Bandpass uses
    the constant-0 dB peak-gain form.
    """
    rate = _require_rate(rate)
    cutoff = _require_cutoff(cutoff, rate)
    q = _require_q(q)
    w0 = 2.0 * math.pi * cutoff / rate
    cos_w0 = math.cos(w0)
    sin_w0 = math.sin(w0)
    alpha = sin_w0 / (2.0 * q)
    if kind == "lowpass":
        b0 = (1.0 - cos_w0) / 2.0
        b1 = 1.0 - cos_w0
        b2 = (1.0 - cos_w0) / 2.0
    elif kind == "highpass":
        b0 = (1.0 + cos_w0) / 2.0
        b1 = -(1.0 + cos_w0)
        b2 = (1.0 + cos_w0) / 2.0
    else:
        b0 = alpha
        b1 = 0.0
        b2 = -alpha
    a0 = 1.0 + alpha
    a1 = -2.0 * cos_w0
    a2 = 1.0 - alpha
    coeffs = (b0, b1, b2, a0, a1, a2)
    if not all(math.isfinite(value) for value in coeffs):
        raise ValueError("filter coefficients must be finite")
    return b0 / a0, b1 / a0, b2 / a0, a1 / a0, a2 / a0


def _apply_biquad(samples, coeffs):
    b0, b1, b2, a1, a2 = coeffs
    channels, _nframes = _require_samples(samples)
    output = []
    for channel in channels:
        y = []
        x1 = 0.0
        x2 = 0.0
        y1 = 0.0
        y2 = 0.0
        for x0 in channel:
            value = b0 * x0 + b1 * x1 + b2 * x2 - a1 * y1 - a2 * y2
            if not math.isfinite(value):
                raise ValueError("filter output must be finite")
            y.append(value)
            x2, x1 = x1, x0
            y2, y1 = y1, value
        output.append(y)
    return output


def lowpass(samples, *, rate, cutoff, q=1 / math.sqrt(2)):
    """RBJ biquad low-pass. ``samples`` is channel × frame.

    ``cutoff`` is in Hz and must satisfy ``0 < cutoff < rate/2``. ``q`` must
    be a finite number greater than 0 (default ``1/sqrt(2)``, one Butterworth
    section). Each channel is filtered independently from rest initial
    conditions. The result has the same layout; values stay finite but may
    leave ``[-1, 1]``.
    """
    return _apply_biquad(samples, _rbj_biquad_coeffs("lowpass", rate, cutoff, q))


def highpass(samples, *, rate, cutoff, q=1 / math.sqrt(2)):
    """RBJ biquad high-pass. ``samples`` is channel × frame.

    ``cutoff`` is in Hz and must satisfy ``0 < cutoff < rate/2``. ``q`` must
    be a finite number greater than 0 (default ``1/sqrt(2)``, one Butterworth
    section). Each channel is filtered independently from rest initial
    conditions. The result has the same layout; values stay finite but may
    leave ``[-1, 1]``.
    """
    return _apply_biquad(samples, _rbj_biquad_coeffs("highpass", rate, cutoff, q))


def bandpass(samples, *, rate, cutoff, q=1.0):
    """RBJ biquad band-pass with constant 0 dB peak gain. ``samples`` is channel × frame.

    ``cutoff`` is the center frequency in Hz and must satisfy
    ``0 < cutoff < rate/2``. ``q`` must be a finite number greater than 0
    (default 1). Each channel is filtered independently from rest initial
    conditions. The result has the same layout; values stay finite but may
    leave ``[-1, 1]``.
    """
    return _apply_biquad(samples, _rbj_biquad_coeffs("bandpass", rate, cutoff, q))



def _require_threshold_dbfs(threshold):
    if isinstance(threshold, bool) or not isinstance(threshold, (int, float)) or not math.isfinite(threshold):
        raise ValueError("threshold must be a finite number")
    return float(threshold)


def _require_min_duration(min_duration):
    if isinstance(min_duration, bool) or not isinstance(min_duration, (int, float)) or not math.isfinite(min_duration) or min_duration < 0:
        raise ValueError("min_duration must be a finite number greater than or equal to 0")
    return float(min_duration)


def _silent_frames(channels, nframes, threshold):
    """True where ``peak_dbfs`` of that one frame is ``None`` or below ``threshold``."""
    silent = []
    for index in range(nframes):
        peak = 0.0
        for channel in channels:
            value = abs(channel[index])
            if value > peak:
                peak = value
        if peak == 0.0:
            silent.append(True)
        else:
            silent.append(20 * math.log10(peak) < threshold)
    return silent


def _silence_intervals(silent, min_frames):
    intervals = []
    start = None
    for index, is_silent in enumerate(silent):
        if is_silent:
            if start is None:
                start = index
        elif start is not None:
            if index - start >= min_frames:
                intervals.append({"start": start, "end": index})
            start = None
    if start is not None and len(silent) - start >= min_frames:
        intervals.append({"start": start, "end": len(silent)})
    return intervals


def _min_silence_frames(rate, min_duration):
    return math.ceil(min_duration * rate)


def detect_silence(samples, *, rate, threshold=-40.0, min_duration=0.1):
    """Detect silent intervals in ``samples`` (channel × frame, values in ``[-1, 1]``).

    A frame is silent when ``peak_dbfs`` of that one frame (all channels) is
    ``None`` (complete silence) or strictly below ``threshold``. ``threshold``
    is in dBFS, using the same ``20 * log10`` scale as :func:`peak_dbfs`.

    Each interval is a half-open range of frames ``[start, end)``.
    ``min_duration`` is the shortest silence that is kept, in seconds: an
    interval is kept when ``(end - start) / rate >= min_duration``. A
    ``min_duration`` of 0 keeps every run of at least one silent frame.

    Returns a list of ``{"start": int, "end": int}``. A recording with 0
    frames, or silence shorter than ``min_duration``, returns an empty list.
    Complete silence that is long enough returns one interval covering the
    whole recording.
    """
    rate = _require_rate(rate)
    threshold = _require_threshold_dbfs(threshold)
    min_duration = _require_min_duration(min_duration)
    channels, nframes = _require_samples(samples)
    if nframes == 0:
        return []
    return _silence_intervals(_silent_frames(channels, nframes, threshold), _min_silence_frames(rate, min_duration))


def _trim_span(nframes, intervals):
    start = 0
    end = nframes
    if intervals and intervals[0]["start"] == 0:
        start = intervals[0]["end"]
    if intervals and intervals[-1]["end"] == nframes and intervals[-1]["start"] >= start:
        end = intervals[-1]["start"]
    return start, end


def trim_silence(samples, *, rate, threshold=-40.0, min_duration=0.1):
    """Remove leading and trailing silence of at least ``min_duration`` seconds.

    Uses the same rules as :func:`detect_silence`. Silence in the middle is
    kept. The result has the same number of channels. If the whole recording
    is silent, or the input has 0 frames, each channel is an empty list.
    """
    rate = _require_rate(rate)
    threshold = _require_threshold_dbfs(threshold)
    min_duration = _require_min_duration(min_duration)
    channels, nframes = _require_samples(samples)
    if nframes == 0:
        return [channel[:] for channel in channels]
    intervals = _silence_intervals(_silent_frames(channels, nframes, threshold), _min_silence_frames(rate, min_duration))
    start, end = _trim_span(nframes, intervals)
    return [channel[start:end] for channel in channels]



# Representative-window and level policies extracted from Portfolio's listen lab.
def uniform_noise(*, samples, seed, amplitude):
    """Deterministic uniformly distributed, bipolar sample sequence."""
    import random
    if type(samples) is not int or not 1 <= samples <= 100_000:
        raise ValueError("samples must be an integer in 1..100000")
    if type(seed) is not int:
        raise ValueError("seed must be an integer")
    if type(amplitude) not in (int, float) or not math.isfinite(amplitude) or amplitude < 0:
        raise ValueError("amplitude must be a finite nonnegative number")
    rng = random.Random(seed)
    return [rng.uniform(-amplitude, amplitude) for _ in range(samples)]


def fit_pcm(samples):
    """Keep values inside [-1, 1] so write_wav accepts them. Louder peaks are normalized to 1."""
    peak = peak_amplitude(samples)
    if peak > 1.0:
        return normalize(samples, peak=1.0)
    return [channel[:] for channel in samples]


def sounding_spans(nframes, silence):
    """Half-open frame ranges that are not in detect_silence's intervals."""
    spans = []
    cursor = 0
    for interval in silence:
        start, end = interval["start"], interval["end"]
        if start > cursor:
            spans.append({"start": cursor, "end": start})
        cursor = max(cursor, end)
    if cursor < nframes:
        spans.append({"start": cursor, "end": nframes})
    return spans


def spectrum_frequencies(*, rate, n_fft):
    """Bin centre frequencies in Hz, DC through Nyquist inclusive (k * rate / n_fft)."""
    return [index * rate / n_fft for index in range(n_fft // 2 + 1)]


def db_or_null(magnitude, floor):
    if magnitude <= 0.0:
        return None
    value = 20.0 * math.log10(magnitude)
    if not math.isfinite(value) or value < floor:
        return None
    return value



def spectrum_chunk(mono, *, rate, n_fft, threshold=-40.0):
    """n_fft samples from the middle of the longest non-silent span (zero-padded if shorter)."""
    nframes = len(mono)
    silence = detect_silence([mono], rate=rate, threshold=threshold, min_duration=0)
    sounding = sounding_spans(nframes, silence)
    if sounding:
        span = max(sounding, key=lambda item: item["end"] - item["start"])
        start, end = span["start"], span["end"]
    else:
        start, end = 0, nframes
    length = end - start
    if length >= n_fft:
        mid = start + (length - n_fft) // 2
        return mono[mid:mid + n_fft]
    return mono[start:end] + [0.0] * (n_fft - length)


def compact_spectrum(samples, *, rate, n_fft, floor=-120.0, threshold=-40.0):
    """One Hann-windowed n_fft spectrum of the loudest-sounding region.

    A 256-frame window is taken from the middle of the longest non-silent span
    (the whole clip if it is silent). A shorter span is zero-padded. y is
    ``20 * log10(|X[k]|)`` in dB, or ``None`` below floor (including
    a bin whose magnitude is 0).
    """
    mono = mix_mono(samples)[0]
    chunk = spectrum_chunk(mono, rate=rate, n_fft=n_fft, threshold=threshold)
    taper = hann_periodic(n_fft)
    windowed = [value * weight for value, weight in zip(chunk, taper)]
    magnitudes = magnitude_spectrum([windowed])[0]
    return [db_or_null(magnitude, floor) for magnitude in magnitudes]


def main(argv=None):
    import argparse
    import json
    parser = argparse.ArgumentParser(description="Analyze integer PCM WAV signals.")
    sub = parser.add_subparsers(dest="command", required=True)
    wav_info = sub.add_parser("wav-info", help="🔊 rate, width, channels, frames and duration of a PCM WAV")
    wav_info.add_argument("path", help="path to a PCM WAV file")
    levels = sub.add_parser("levels", help="🔊 peak and RMS amplitude and dBFS of a PCM WAV")
    levels.add_argument("path", help="path to a PCM WAV file")
    spectrum = sub.add_parser("spectrum", help="📡 dominant frequency and a short average spectrum of a PCM WAV")
    spectrum.add_argument("path", help="path to a PCM WAV file")
    spectrum.add_argument("--stft", action="store_true", help="include the full STFT (large JSON)")
    silence = sub.add_parser("silence", help="🤫 silent intervals and a trim summary of a PCM WAV")
    silence.add_argument("path", help="path to a PCM WAV file")
    silence.add_argument("--threshold", type=float, default=-40.0, help="silence threshold in dBFS (default -40)")
    silence.add_argument("--min-duration", dest="min_duration", type=float, default=0.1, help="shortest silence in seconds (default 0.1)")
    args = parser.parse_args(argv)
    try:
        if args.command == "wav-info":
            wav = read_wav(args.path)
            nframes = len(wav["samples"][0])
            result = {
                "rate": wav["rate"],
                "sampwidth": wav["sampwidth"],
                "channels": wav["channels"],
                "frames": nframes,
                "duration": nframes / wav["rate"],
            }
        elif args.command == "levels":
            wav = read_wav(args.path)
            samples = wav["samples"]
            result = {
                "peak_amplitude": peak_amplitude(samples),
                "rms_amplitude": rms_amplitude(samples),
                "peak_dbfs": peak_dbfs(samples),
                "rms_dbfs": rms_dbfs(samples),
            }
        elif args.command == "spectrum":
            wav = read_wav(args.path)
            samples = wav["samples"]
            rate = wav["rate"]
            nframes = len(samples[0])
            overview = stft(mix_mono(samples), rate=rate)
            frames = overview["magnitude"][0]
            if not frames:
                mean_magnitude = []
            else:
                bins = len(frames[0])
                count = len(frames)
                mean_magnitude = [sum(frame[index] for frame in frames) / count for index in range(bins)]
            result = {
                "rate": rate,
                "frames": nframes,
                "channels": wav["channels"],
                "dominant_frequency": dominant_frequency(samples, rate=rate),
                "n_fft": overview["n_fft"],
                "hop": overview["hop"],
                "window": overview["window"],
                "frequency": overview["frequency"],
                "mean_magnitude": mean_magnitude,
            }
            if args.stft:
                result["stft"] = stft(samples, rate=rate)
        elif args.command == "silence":
            wav = read_wav(args.path)
            samples = wav["samples"]
            rate = wav["rate"]
            nframes = len(samples[0])
            intervals = detect_silence(samples, rate=rate, threshold=args.threshold, min_duration=args.min_duration)
            start, end = _trim_span(nframes, intervals)
            result = {
                "threshold": _require_threshold_dbfs(args.threshold),
                "min_duration": _require_min_duration(args.min_duration),
                "intervals": [
                    {
                        "start": item["start"],
                        "end": item["end"],
                        "start_sec": item["start"] / rate,
                        "end_sec": item["end"] / rate,
                    }
                    for item in intervals
                ],
                "trimmed": {
                    "start": start,
                    "end": end,
                    "frames": end - start,
                    "duration": (end - start) / rate,
                },
            }
        print(json.dumps(result, allow_nan=False))
    except (ValueError, OverflowError, OSError) as exc:
        parser.error(str(exc))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
