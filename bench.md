# Benchmark

The comparison of mzkp with other implementations on bn254 (2026-12-17). See [Timing](api.md#timing) for the other functions of mzkp.

- ratio = (the time of the other) / (the time of mzkp). mzkp is faster if it is larger than 1.
- Each value is the median of three rounds, and all the implementations are measured in each round.

## Environment

| | Xeon | M4 Pro |
|---|---|---|
| CPU | Xeon w9-3495X (56 cores) | Apple M4 Pro (10 + 4 cores) |
| OS | Linux 6.8 | macOS |
| C++ compiler | gcc 14.2 | Apple clang 21 |
| threads | 1 and 56 (pinned) | 1 and 14 (not pinned) |

| | version |
|---|---|
| mzkp | 8875a5d (mcl 7e2f963c) |
| [microsoft/Nova](https://github.com/microsoft/Nova) | 01b1e2d |
| [gnark](https://github.com/Consensys-Incorporated/gnark) | 4807887a (gnark-crypto f708dfb8e) |
| [rapidsnark](https://github.com/iden3/rapidsnark) | 81eddf1 |

## IVC: microsoft/Nova

A hash chain by Poseidon of 10 steps, and its compressed proof by Spartan and HyperKZG.

Xeon (1 / 56 threads)

| | mzkp | Nova | ratio |
|---|--:|--:|--:|
| one step | 418 / 61.3 ms | 1.19 s / 239 ms | 2.85 / 3.89 |
| compressed proof, prove | 1.48 s / 159 ms | 7.81 s / 677 ms | 5.28 / 4.26 |
| compressed proof, verify | 83.6 / 17.9 ms | 255 / 25.1 ms | 3.05 / 1.40 |

M4 Pro (1 / 14 threads)

| | mzkp | Nova | ratio |
|---|--:|--:|--:|
| one step | 457 / 83.7 ms | 1.11 s / 245 ms | 2.43 / 2.92 |
| compressed proof, prove | 1.58 s / 240 ms | 7.74 / 1.01 s | 4.90 / 4.20 |
| compressed proof, verify | 59.3 / 11.5 ms | 261 / 34.6 ms | 4.40 / 3.01 |

- mzkp: `bin/hashchain.exe prove -n 10 -k 290 -kzg`, 143K constraints per step. The compressed proof is 12.3 KiB.
- Nova: `examples/hashchain.rs` with 4096 elements per step, 143K constraints per step. The compressed proof is about 12.0 KiB.
- The circuits are not the same, but the numbers of the constraints are almost the same (the difference is less than 0.1%).
- "one step" is the median of the steps except the first ones, which are faster because the folded instance is trivial.

## Groth16: gnark and rapidsnark

The same `.r1cs` and `.wtns` of Circom (a chain of Poseidon, 128K constraints) are given to all of them.

Xeon (1 / 56 threads)

| | mzkp | gnark | ratio | rapidsnark | ratio |
|---|--:|--:|--:|--:|--:|
| prove | 903 / 45.6 ms | 2.22 s / 107 ms | 2.46 / 2.34 | 3.27 s / 258 ms | 3.62 / 5.66 |
| verify | 0.60 / 0.60 ms | 0.75 / 0.61 ms | 1.25 / 1.02 | 1.88 / 1.88 ms | 3.13 / 3.13 |

M4 Pro (1 / 14 threads)

| | mzkp | gnark | ratio | rapidsnark | ratio |
|---|--:|--:|--:|--:|--:|
| prove | 1.06 s / 137 ms | 2.01 s / 212 ms | 1.89 / 1.55 | 2.32 s / 282 ms | 2.18 / 2.06 |
| verify | 0.40 / 0.43 ms | 1.02 / 0.73 ms | 2.55 / 1.70 | 1.43 / 1.44 ms | 3.57 / 3.35 |

- The `.zkey` for rapidsnark is made by `groth16::setup` of mzkp. gnark uses its own setup.
- The time to load the keys and to make the witness is not included.
- rapidsnark on macOS has a small patch to set the number of threads.
