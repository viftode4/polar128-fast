CA-polar (128,64), 56 info bits + CRC-8 (poly 0x07), AWGN 1 dB, 1000 frames, seed 1214120001 (chosen by prior-audit, not by us), same frames for every decoder.

| decoder | frame errors | CPU per frame |
|---|---|---|
| OSD order 3 + CRC filter (aicodix/code osd.hh, CRC checked after the metric test) | 78 (7.8%) | 2.0 ms |
| Fast, depth 3 + CRC filter | 46 (4.6%) | 0.5 ms |

Host was heavily loaded, so absolute times are rough; the ratio was measured in the same run. Code and harness: polar128-fast/crc/bench4.cpp (not yet public).
