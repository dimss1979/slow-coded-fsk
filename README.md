# SCF — Slow Coded FSK modem

An experimental software modem for extremely low-power shortwave communication in
the 13.56 MHz and 27 MHz bands. SCF implements the physical (PHY) layer only: it
turns short byte packets into a very slow, robust FSK signal and back. Its main
counterpart is the **ASFT** tool, which provides the MAC layer on top of this PHY.

The modem works with an audio-rate passband signal (48 kHz sampling, 1900 Hz
carrier by default). An external RF front end translates that signal to the
target band; the receiver side does the inverse conversion. The 48 kHz rate
avoids host-side resampling artifacts (e.g. dmix-induced CFO) and allows
near-ultrasound carriers when suitable transducers are used.

## Design

The waveform is deliberately slow and redundant to allow simple, low-power
transceivers and very weak-signal reception:

| Parameter | Value |
| --- | --- |
| Modulation | 300-tone MFSK, 5 baud (5 Hz tone spacing) |
| Modem sample rate | 48000 Hz (2000 Hz baseband, 4x to 8 kHz IF, 6x to 48 kHz passband) |
| Signal bandwidth | about 1500 Hz around the carrier |
| Inner code | 8 FSK symbols per byte, random codebook, maximum-likelihood decoding |
| Outer code | Reed–Solomon over GF(256), hard decision |
| Framing | 40-symbol pseudorandom sync vector interleaved into every packet |
| Packet types | 8/16, 10/20, 68/100, or 108/130 bytes (user/RS codeword; 4, 5, 16, or 11 correctable byte errors) |
| Useful data rate | about 1.9 bit/s (8-byte packets), 4 bit/s (108-byte packets) |
| TX level | constant envelope, -3 dB RMS full scale |

The receiver downconverts and filters the signal, demodulates it with FFTs at
four symbol timing phases, searches for the sync vector while estimating and
compensating carrier-frequency offset (up to +/-200 Hz), then applies the inner
and outer decoders. The sync vectors, inner codebook and data scrambler are all
derived from a seed using BLAKE2s-256 with domain-separation info strings (e.g.
`sync-<user_len>-<fec_len>-<tones>`, `inner-<tones>-<fec_len>`,
`scrambler-<SCF_MSG_FEC_MAX>`), so **both ends must use the same seed bytes**.
Seeds of arbitrary length are accepted (not limited to 64 bits). Uniform draws
use rejection sampling (no modulo bias).

## Building

Dependencies: a C compiler, GNU Make, FFTW3 (float), GSL, ALSA development
headers, pthreads and `libutil` (for `openpty`).

```sh
make
```

This produces:

| Program | Purpose |
| --- | --- |
| `scf_alsa` | ALSA sound-card bridge to an asft-compatible pseudo-terminal |
| `scf_test_alsa` | Test client for that pseudo-terminal |
| `scf_test_baseband` | Monte-Carlo baseband (2 ksps complex) PHY test |
| `scf_test_passband` | Monte-Carlo passband (48 ksps real) PHY test over AWGN and a CW interferer |
| `scf_test_reed_solomon` | Reed–Solomon codec self-test |

Use `make clean` to remove build artifacts.

## ALSA bridge

`scf_alsa` connects an ALSA capture/playback device (8 kHz, mono, float samples)
to a pseudo-terminal. Frames arriving on the PTY in the ASFT wire format
(`0x00 | COBS(packet) | 0x00`) are transmitted as SCF packets; decoded packets
are written back to the PTY in the same format. The bridge is packet-length
agnostic — validation belongs to the upper layer. By default it operates in
half duplex and suppresses its own transmission in the captured signal.

```sh
scf_alsa [options]
  -d DEVICE   set both capture and playback device (default: default)
  -C DEVICE   capture device
  -P DEVICE   playback device
  -f HZ       SCF carrier frequency (default: 1900)
  -s SEED     SCF code seed (arbitrary string), must match the other end (default: 777)
  -l PATH     PTY symlink path (default: /tmp/scf_alsa)
  -x          full duplex (default: half duplex)
  -h          show help
```

Example:

```sh
scf_alsa -d hw:0 -f 1900 -s "my-secret-seed"
```

The companion test client sends one packet or prints received packets:

```sh
scf_test_alsa tx [PTY_PATH]
scf_test_alsa rx [PTY_PATH]
```

`tx` sends a single 8-byte packet (4 random bytes plus CRC32); `rx` receives
frames until interrupted and checks their CRC32. The default PTY path is
`/tmp/scf_alsa`.

## PHY tests

`scf_test_baseband` runs 100 randomized transmissions at baseband (2 ksps complex)
with a random start offset, frequency offset and additive noise, then reports SNR,
Eb/N0, sync events, decoding results and packet reception probability.

```sh
./scf_test_baseband
```

Test modes are selected on the command line:

```sh
./scf_test_baseband -m awgn
./scf_test_baseband -m cw -s -20 -c 10 -f 100
./scf_test_baseband -m watterson -p moderate -s -10
./scf_test_baseband -m watterson -p flutter -s -10 -o hf.wav
./scf_test_baseband --list-profiles
```

AWGN and CW levels are specified in dB: `-s/--snr` is the AWGN SNR and
`-c/--ci` is the CW carrier-to-interference ratio, both relative to the
transmitted packet power. `-s inf` (or `none`) disables AWGN; `-c inf` disables
the CW tone. Other options are `-f/--cw-freq` (CW offset from carrier in Hz),
`-p/--profile` (Watterson profile), `-t/--trials`, `-e/--seed`, `-q/--quiet` and
`-o/--output`; see `--help`.

`-o/--output FILE` forces one trial and writes the received signal (after the
channel/fading and noise) as a normalized mono 16-bit PCM WAV at 48 kHz. The
complex baseband signal is upconverted to real passband with the same
interpolation/carrier path used by `scf_passband_tx()` (`scf_passband_upconvert()`),
so the result can be listened to directly.

Watterson simulation implements the Gaussian-scatter HF channel model from
ITU-R F.1487 (with F.520 names kept as aliases): two independently fading paths
with equal mean attenuation, zero frequency shift and Gaussian Doppler spectra
(`2σ` frequency spread), plus AWGN. Every path delay in the profiles is a
multiple of 0.5 ms, matching the 2 ksps baseband sample period (1 sample = 0.5 ms).
The channel module lives in `scf_channel.c` / `scf_channel.h` and is reusable.

`scf_test_passband` runs the same kind of Monte-Carlo test over the full passband
path (48 ksps real), including the carrier, up/down conversion and a narrowband
interferer.

```sh
./scf_test_passband
```

## Embedding the modem

The core has no ALSA dependency and exposes two API levels.

High-level (passband, 48 ksps real) — this is the usual path. The passband
functions call the baseband core internally:

```c
#include "scf.h"

static scf_packet_type types[] = {
    {8, 16},    /* 8 user bytes in a 16-byte RS codeword */
    {10, 20},   /* 10 user bytes in a 20-byte RS codeword */
    {68, 100},  /* 68 user bytes in a 100-byte RS codeword */
    {108, 130}, /* 108 user bytes in a 130-byte RS codeword */
};

const uint8_t seed[] = "my-seed"; /* arbitrary length */
/* seed: must match on both ends; fills types[i].duration_ms with airtime */
scf_packet_init(seed, sizeof(seed) - 1, types, 4);
scf_passband_tx_init(1900.0f);  /* carrier frequency in Hz */
scf_passband_rx_init(1900.0f);

scf_tx_start(msg, 8);           /* only the configured packet lengths work */
while (scf_passband_tx(signal)) {
    /* write signal[0..SCF_SYM_LEN-1] to the audio device */
}

scf_passband_rx(&result, signal); /* feed one symbol-length block at a time */
if (result.got_msg) {
    /* result.msg / result.msg_len hold the decoded packet */
}
```

Low-level (baseband, 2 ksps complex) — for custom I/O or channel handling:

```c
scf_baseband_tx_init();         /* no frequency argument */
scf_baseband_rx_init();

scf_tx_start(msg, 8);
while (scf_baseband_tx(bb)) {
    /* bb[0..SCF_BB_SYM_LEN-1] is a complex baseband symbol */
}

scf_baseband_rx(&result, bb);   /* feed one baseband symbol at a time */
```

See `scf.h` for the full API, `scf_test_passband.c` for a complete passband
loop and `scf_test_baseband.c` for a baseband loop.

Modem parameters are defined in `scf.h` (tone count, sample rates, symbol
length, decimation, inner FEC). Packet types are passed to `scf_packet_init()`
as a mutable array of `(user_len, fec_len)` pairs; on success, init fills in
`duration_ms` (airtime, measured by encoding a dummy packet). Constraints:
- `fec_len` <= 255 (Reed-Solomon GF(256) limit)
- `fec_len` >= `SCF_SYNC_LEN` (40) so the encoded packet is not shorter than the sync vector
- `user_len` is 1..254 and must be < `fec_len`
- at most `SCF_PACKET_TYPES_MAX` types

Keep the configured packet types matched to the packets used by ASFT.

## Status

This is experimental software: the PHY, framing and tests are functional, but
the design is still evolving and is not intended for production use.
