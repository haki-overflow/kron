# Validation: generator outages against MATPOWER

Made by `python tools/validate_n1.py REFERENCE_DIR MATPOWER_DATA_DIR --engine build/kron
--generators --write`. The reference: MATPOWER 8.0 in GNU Octave on its own case files,
every generator in service switched off in turn and `runpf` run from the solved base case
(`WHAT=gen tools/matpower_n1.sh`). The C++ program (`kron n1 --generators`) solves the same
outages on the same files, to a power mismatch of 1e-10 pu.

What a generator outage means in both: the generator's power is gone and the reference
(slack) bus makes it up; a bus that loses its last generator stops holding its voltage (PV
becomes PQ). When the reference bus itself loses its last generator, MATPOWER's `bustypes`
says the first PV bus becomes the reference, but its `runpf` stops with an error; the
reference script makes that change of bus types itself, so that MATPOWER solves the case
its own rule describes. Kron applies the same rule. Those outages are the last column.

| Case | Buses | Generator outages | Solved by both | Largest \|V\| difference (pu) | Neither solved | Only one solved | Reference bus moved |
|---|---:|---:|---:|---:|---:|---:|---:|
| case9 | 9 | 3 | 3 | 7.1e-12 | - | - | 1 |
| case14 | 14 | 5 | 5 | 1.4e-12 | - | - | 1 |
| case24_ieee_rts | 24 | 33 | 33 | 5.3e-12 | - | - | 0 |
| case30 | 30 | 6 | 6 | 2.4e-11 | - | - | 1 |
| case39 | 39 | 10 | 9 | 1.8e-12 | 1 | - | 1 |
| case57 | 57 | 7 | 7 | 8.3e-13 | - | - | 1 |
| case118 | 118 | 54 | 54 | 1.7e-11 | - | - | 1 |
| case300 | 300 | 69 | 62 | 5.5e-11 | 7 | - | 1 |
| case1354pegase | 1,354 | 260 | 260 | 1.9e-12 | - | - | 1 |
| case2383wp | 2,383 | 327 | 326 | 2.6e-11 | 1 | - | 1 |
| case2869pegase | 2,869 | 510 | 510 | 4.9e-12 | - | - | 1 |
| case9241pegase | 9,241 | 1,445 | 1,444 | 9.3e-12 | 1 | - | 1 |

Kron itself has no second implementation of generator outages (the Python engine does
branch outages only), so MATPOWER is the one check here.
