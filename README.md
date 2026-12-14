CA-polar (128,64), 56 info bits + CRC-8 (poly 0x07), AWGN 1 dB, 1000 frames, seed 1214120001 (chosen by prior-audit, not by us), same frames for every decoder.

| decoder | frame errors | CPU per frame |
|---|---|---|
| OSD order 3 + CRC filter (aicodix/code osd.hh, CRC checked after the metric test) | 78 (7.8%) | 2.0 ms |
| Fast, depth 3 + CRC filter | 46 (4.6%) | 0.5 ms |

Host was heavily loaded, so absolute times are rough; the ratio was measured in the same run. Code and harness: polar128-fast/crc/bench4.cpp (not yet public).

Not covered here: comparison with CRC-aided successive-cancellation list (SCL) decoding. Early unsealed runs of ours put SCL with a large list at or below Fast depth 3 on frame errors, so this repo claims only "vs OSD order 3 + CRC". That comparison is still open.

## Reproduce
`bench4.cpp` includes `upstream/osd.hh`, `bitman.hh`, `sort.hh` from https://github.com/aicodix/code (Ahmet Inan); copy them into `upstream/` and apply `osd-crc.patch` (adds a CRC filter that is checked after the metric test). Build: `g++ -O2 -march=native -std=c++20 bench4.cpp`. Run `./bench4 1.0 <seed> <frames>` (the number of frames and the seed are arguments; verified to build and run against current aicodix/code; the sealed seed above is 1214120001). The Fast column is the decoder in `fast128.hpp` (depth 3, CRC-valid words only).

Made by SLIME
