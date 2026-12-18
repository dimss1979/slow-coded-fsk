# SCF vs FT8 over ITU-R F.1487 Watterson channels

Comparison of SCF with FT8 (`FT4_FT8_QEX.pdf`, QEX July/August 2020, Table 6)
using the ITU-R F.1487 Gaussian-scatter HF channel profiles implemented by
`scf_channel.c`.

FT8 values are the published **no a-priori information (no AP)** thresholds:
the SNR in a 2500 Hz bandwidth at which decoding probability is 0.5. SCF was
measured with the same Watterson fading model, baseband TX/RX and random
timing/frequency offsets over 1000 trials per SNR point.

The primary comparison uses the SCF **10/20 packet** (80 payload bits, 40 s,
2.0 bit/s), which closely matches FT8's 77-bit payload and 12.64 s slot
(6.09 bit/s). `SNR2500` is the signal-to-noise ratio in 2500 Hz; the
`scf_test_baseband` diagnostic prints SNR in the 2 kHz baseband bandwidth, so
`SNR2500 = SNR_printed - 0.97 dB`.

Eb/N0 uses 80 user bits / 40 s = 2.0 bit/s for SCF and 77 bits / 12.64 s =
6.09 bit/s for FT8.

## 50% packet-decoding thresholds

| Channel (2σ / delay) | SCF SNR2500 (dB) | FT8 SNR2500 (dB) | ΔSNR (dB) | SCF Eb/N0 (dB) | FT8 Eb/N0 (dB) | ΔEb/N0 (dB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| AWGN | -22.8 | -20.8 | -2.0 | 8.1 | 5.3 | +2.8 |
| Mid-latitude quiet (0.1 Hz / 0.5 ms) | -22.1 | -20.0 | -2.1 | 8.9 | 6.1 | +2.7 |
| Mid-latitude moderate (0.5 Hz / 1 ms) | -22.0 | -18.8 | -3.2 | 8.9 | 7.3 | +1.6 |
| Mid-latitude disturbed (1 Hz / 2 ms) | -21.9 | -18.6 | -3.3 | 9.0 | 7.5 | +1.5 |
| High-latitude moderate (10 Hz / 3 ms) | -16.5 | -8.6 | -7.9 | 14.5 | 17.5 | -3.0 |

`Δ = SCF - FT8`: negative ΔSNR means SCF has the lower SNR threshold; positive
ΔEb/N0 means SCF requires more energy per bit.

## Observations

- **AWGN:** FT8 is more energy-efficient, requiring 2.8 dB less Eb/N0. SCF's
  apparent 2 dB advantage in SNR2500 comes from its 3x lower information rate
  (2.0 vs 6.09 bit/s) and much wider occupied bandwidth (~1500 Hz vs ~50 Hz;
  roughly 90x lower spectral efficiency).
- **Mid-latitude fading:** SCF degrades only 0.7-0.9 dB from the AWGN
  threshold, while FT8 degrades 0.8-2.2 dB. SCF therefore has 2-3 dB better
  SNR2500 sensitivity, although FT8 still needs 1.5-2.7 dB less Eb/N0 per bit.
- **High-latitude moderate (10 Hz, 3 ms):** FT8 degrades 12.2 dB versus SCF's
  6.4 dB. SCF wins by 3.0 dB in Eb/N0 and 7.9 dB in SNR2500, owing to time
  diversity over its 40 s packet and frequency diversity across its 300 tones.
  The cost is a 3.2x longer packet and ~90x lower spectral efficiency. With
  maximum AP information, FT8 reaches -18.9 dB SNR2500 here and would beat
  SCF.
- **High-latitude disturbed (30 Hz, 7 ms):** SCF does not reach a usable 50%
  decoding threshold. PER is below 1% even at +20 dB SNR2500 and never reaches
  50%, because the 5 Hz FSK tone spacing is much smaller than the 30 Hz Doppler
  spread. The FT8 paper similarly notes failure when Doppler spread exceeds
  the mode's tone spacing.

## Default `scf_test_baseband` 108/130 packet

`scf_test_baseband` currently hardcodes the 108/130 packet (864 payload bits,
216 s, 4.0 bit/s). Repeating the comparison with that packet gives:

| Channel | SCF SNR2500 (dB) | SCF Eb/N0 (dB) |
| --- | ---: | ---: |
| AWGN | -21.65 | 6.3 |
| Mid-latitude quiet | -20.30 | 7.7 |
| Mid-latitude moderate | -20.23 | 7.7 |
| Mid-latitude disturbed | -20.14 | 7.8 |
| High-latitude moderate | -13.47 | 14.5 |

The conclusion is unchanged: FT8 is about 0.3-1.5 dB better in Eb/N0 on AWGN
and mid-latitude channels, while SCF is about 3 dB better on high-latitude
moderate fading.

## References

- ITU-R Recommendation F.1487-0 (05/2000), *Testing of HF modems with
  bandwidths of up to about 12 kHz using ionospheric channel simulators*
  (`doc/ITU-R_F.1487-0_2000.pdf`).
- S. Franke and J. Taylor, *FT4 and FT8 Communication Protocols*, QEX
  July/August 2020, Table 6
  <https://wsjt.sourceforge.io/FT4_FT8_QEX.pdf>.
