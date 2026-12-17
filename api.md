# The API of mzkp

The details which are not in [readme.md](readme.md). The API is not fixed yet and may change without backward compatibility.

- [Build configurations](#build-configurations)
- [IVC](#ivc)
- [Compressed SNARK](#compressed-snark)
- [DirectSNARK](#directsnark)
- [Groth16](#groth16)
- [Gadgets](#gadgets)
- [Multithreading](#multithreading)
- [C API](#c-api)
- [Samples](#samples)
- [Timing](#timing)

## Build configurations

| command | curve | `MZKP_CURVE` | IVC | library | directories |
|---|---|---|---|---|---|
| `make` | BN254 / Grumpkin | 1 | yes | `lib/libmzkp256.a` | `obj/`, `bin/` |
| `make MCL_USE_GRUMPKIN=2` | BN382 / Grumpkin382 | 2 | yes | `lib/libmzkp384.a` | `obj384/`, `bin384/` |
| `make MCL_USE_GRUMPKIN=0` | BN254 | 1 | no | `lib/libmzkp256_g0.a` | `obj256_g0/`, `bin256_g0/` |
| `make MCL_USE_GRUMPKIN=0 MCL_FP_BIT=384` | BN382 | 2 | no | `lib/libmzkp384_g0.a` | `obj384_g0/`, `bin384_g0/` |
| `make MCL_USE_GRUMPKIN=0 MCL_FP_BIT=384 MCL_FR_BIT=256` | BLS12-381 | 3 | no | `lib/libmzkp384_256.a` | `obj384_256/`, `bin384_256/` |

The configuration is fixed at compile time (`include/mzkp/config.hpp`). Each configuration has its own library and directories, so they can be built side by side. `make all_libs` builds `libmzkp256.a`, `libmzkp384_256.a` and `libmzkp384.a`.

`libmzkp<suffix>.a` is the only library to link: it contains the C API of mzkp, mcl (built by `mcl/Makefile` in `obj<suffix>/mcl/`, see `mcl/use_mcl.mk`) and, for BLS12-381, the BBS signature of mcl (`src/bbs.cpp`). The libraries of different configurations can't be linked into one program.

### The BN382 / Grumpkin382 cycle

Let

- p = 0x240026400f3d82b2e42de125b00158405b710818ac00000840046200950400000000001380052e000000000000000013
- r = 0x240026400f3d82b2e42de125b00158405b710818ac000007e0042f008e3e00000000001080046200000000000000000d

BN382: $y^2=x^3+2$/$F_p$ and the order of the group is $r$ and Grumpkin382 is $y^2=x^3+2$/$F_r$ and the order of the group is $p$.

`make MCL_USE_GRUMPKIN=2` builds mzkp on the cycle of BN382 and Grumpkin382 (382-bit fields, `MCL_FP_BIT=384`) instead of BN254 and Grumpkin. It needs mcl with `MCL_USE_GRUMPKIN=2`.

```
make -j MCL_USE_GRUMPKIN=2
make test MCL_USE_GRUMPKIN=2
```

- A field element is 48 bytes, and a value of the other field is 6 limbs / 3 chunks in the circuits, so the circuits are larger and the MSM is 2.2 to 2.8 times slower than those of BN254.
- The proofs and the public parameters of the two cycles are not compatible.
- circom (`mzkp/circom.hpp`) is not supported because circom has no prime of this cycle.
- There is no ceremony for BN382. `bin384/gen_ptau.exe power` (`sample/gen_ptau.cpp`) writes an INSECURE `.ptau` file (`ptau382_insecure_<power>.ptau`, tau is known to whoever ran it) which `-ptau` of the samples and `KZGSRS::loadPtau` read. Replace it with the result of a ceremony for a real use.

### Without the cycle

`make MCL_USE_GRUMPKIN=0` uses only one pairing curve (BN254, BN382 with `MCL_FP_BIT=384`, or BLS12-381 with `MCL_FP_BIT=384 MCL_FR_BIT=256`) and mcl without the class `GG`. The parts which do not need the partner curve are available: `DirectSNARK`, `HiddenInputSNARK`, the Spartan / IPA / HyperKZG arguments and the gadgets (`sha256.hpp`, `bignum.hpp`, `aes.hpp`, `jpki.hpp`, ...). `bbs.hpp` is only for BLS12-381.

```
make test MCL_USE_GRUMPKIN=0
make test MCL_USE_GRUMPKIN=0 MCL_FP_BIT=384
make test MCL_USE_GRUMPKIN=0 MCL_FP_BIT=384 MCL_FR_BIT=256
```

- The IVC (`nova.hpp`, `compressed.hpp`, `step_r1cs.hpp`, `pbkdf2.hpp`), `GrumpkinEngine` and the C API of the IVC (`mzkp/mzkp.h`) are not available. The library has only the C API of [Groth16](#groth16-c-api) (BN382: only mcl). `mzkp.hpp` includes only `direct.hpp`, and including `nova.hpp` is a compile error.
- `MZKP_CURVE` (1: BN254, 2: BN382, 3: BLS12-381) of `include/mzkp/config.hpp` tells the curve.
- The proofs of `DirectSNARK` are compatible with those of the cycle of the same BN curve (the generator, the commitment keys and the transcripts are the same).

### BLS12-381

`MCL_USE_GRUMPKIN=0 MCL_FP_BIT=384 MCL_FR_BIT=256` (the default configuration of mcl).

- The engine is `BnEngine` (the name is kept): the circuits are over the 255-bit scalar field `Fr` (32 bytes, `FIELD_BYTE`) and the points of G1 have 381-bit coordinates (48 bytes, `BASE_BYTE`).
- The generators of the commitment keys are derived by hash_to_curve of RFC 9380 (`BLS12381G1_XMD:SHA-256_SSWU_RO_`) because the cofactor of G1 is not 1. mcl checks the order of the points of G1 and G2 when they are deserialized.
- `mzkp::init` sets the serialization of Ethereum. `Fr`, `Fp`, G1 and G2 are serialized as big endian, and `hashAndMapToG1` / `hashAndMapToG2` without a DST are hash_to_curve of RFC 9380.
- `ROScalar` (the random oracle which absorbs the coordinates of a point in the scalar field, for the IVC) is not available.
- `bbs.hpp` (only for BLS12-381) is a thin layer on `mcl/bbs.h` (draft-irtf-cfrg-bbs-signatures, the ciphersuite BLS12-381-SHA-256). `lib/libmzkp384_256.a` contains the BBS signature of mcl. The messages of a signature are the scalars (m[0], ..., m[L-1], s) where s is the blinding factor of the holder, the header is empty and the nonce of the verifier is the presentation header. `Proof::data` made by `prove` is a proof of the draft. That of `proveWithCommitment` is an extension of mcl (`bbsProofGenCom`).
- `bin384_256/gen_ptau.exe` writes an INSECURE `ptau381_insecure_<power>.ptau`; a `.ptau` file of a real ceremony for BLS12-381 has not been tested.

## IVC

The IVC is built with [CycleFold](https://eprint.iacr.org/2023/1192): the BN254 side circuit runs the step and folds its own instances natively, and the two point operations of the folding are delegated to a small Grumpkin side circuit whose instances are folded by the BN254 side circuit. The Grumpkin side circuit has about 1.6k constraints: the folding scalar is r = (2 k1 + 1) + lambda (2 k2 + 1) for the 128-bit challenge c = k1 + 2^64 k2, so the circuit computes r Q with the GLV endomorphism of BN254 in 64 shared doublings.

See [readme.md](readme.md#ivc) for an example.

- `StepCircuit<F>`: the step function F as constraints (`ConstraintSystem` and `Lin` are a bellpepper style builder).
- `R1CSStepCircuit<F>` (`mzkp/step_r1cs.hpp`): a step circuit given as R1CS matrices and a witness callback (for Circom etc.).
- `PublicParams`: the shapes of the primary (BN254) circuit and the EC (Grumpkin) circuit, the Pedersen commitment keys and the digest.
- `RecursiveSNARK`: the IVC proof. `init`, `proveStep` (the first call only sets the number of steps to 1 as in microsoft/Nova), `verify`.
- `PublicParams` and `RecursiveSNARK` have `serialize(buf, maxBufSize)` / `getSerializedByteSize()` / `deserialize(buf, bufSize)` (the return value is the size if success else 0). A deserialized proof can be verified and continued.

## Compressed SNARK

A succinct zero-knowledge proof made from a `RecursiveSNARK` (`mzkp/compressed.hpp`).

| class | BN254 side | setup of `PublicParams` | verifier |
|---|---|---|---|
| `CompressedSNARK` | Spartan + IPA | `pp.setup(step)` | O(\|F\|) |
| `CompressedSNARKKZG` | Spartan + HyperKZG | `pp.setupKZG(step, srs)` | O(\|F\|), pairings instead of an O(n) MSM |
| `CompressedSNARKPP` | preprocessing Spartan + HyperKZG | `pp.setupKZG(step, srs, true)` | O(log N) |

The Grumpkin side is always Spartan + IPA.

### `CompressedSNARK`

A proof of about 10 KB by Spartan (without preprocessing, for relaxed R1CS) and the inner product argument on both curves, as the CompressedSNARK of microsoft/Nova. `CompressedSNARK::setup(pk, vk, pp)`, `cs.prove(pp, pk, snark)`, `cs.verify(zOut, vk, pp, numSteps, z0)`. The verifier is O(|F|) (no preprocessing) but the proof is O(log |F|).

### `CompressedSNARKKZG`

The same with HyperKZG on the BN254 side (the evaluation argument is verified by pairings instead of an O(n) MSM). It needs public parameters made by `PublicParams::setupKZG(step, srs)` with a `KZGSRS` (`mzkp/kzg.hpp`: powers of tau, loaded from a snarkjs `.ptau` file by `loadPtau`, or an insecure random one by `setupInsecure` for tests). The Spartan verifier still evaluates the R1CS matrices in O(|F|) (no preprocessing).

### `CompressedSNARKPP`

The preprocessing SNARK (MicroSpartan, `mzkp/spartan/ppsnark.hpp`, as the ppsnark of microsoft/Nova) with HyperKZG on the BN254 side. The sparse matrices are committed in the setup and their evaluations are proved by a LogUp style memory check, so the verifier of the BN254 side does O(log N) field work, a 15-point MSM and one HyperKZG verification (about 0.6 ms). It needs `PublicParams::setupKZG(step, srs, true)` whose BN254 key has `sparkSize()` = pow2(max(nnz, 2 numVars, numCons)) generators (2^18 for a small step circuit). The Grumpkin side (the EC circuit, 2048 after padding) stays Spartan + IPA (about 3.7 ms, mostly the 2048-point MSM of the IPA with the AVX-512 IFMA kernel of mcl for `GG`), which still dominates the verification (about 5.6 ms in total).

### `HyperKZGc1` / `HyperKZGc2`

`c1` / `c2` is the number of the commitments of the opening of HyperKZG.

- `HyperKZG`, `CompressedSNARKKZG`, `CompressedSNARKPP`, `DirectSNARKKZG`, `DirectSNARKPP` are the aliases of the `c1` versions (the default): the three points are opened by one commitment (scheme 1 of Shplonk, the batch opening of KZG) and the verifier computes three Miller loops (no scalar multiplication of G2). It uses tau^2 H, tau^3 H of the SRS, which `KZGSRS` always holds.
- `CompressedSNARKKZGc2` / `CompressedSNARKPPc2` / `DirectSNARKKZGc2` / `DirectSNARKPPc2` use `HyperKZGc2`, which opens by two commitments (scheme 2 of Shplonk): the proof is 32 bytes longer and the prover has one more MSM of the size of the circuit (`c1` is about 8% faster for 128k constraints); the verifier computes two Miller loops instead of three (about 0.1 ms less).
- The keys of one are converted to the other by `convertKeys` without the preprocessing.

## DirectSNARK

`mzkp/direct.hpp` proves one R1CS circuit directly, as the DirectSNARK of microsoft/Nova: the witness is committed with a random blinding factor, a uniformly random relaxed pair is folded into it (zero knowledge), and the folded pair is proved by Spartan. The public inputs are allocated by `cs.allocInput` / `cs.allocInputLin` and the private witness by `cs.alloc` / `cs.allocLin`.

See [readme.md](readme.md#directsnark) for an example.

| class | commitment | setup of `DirectPublicParams` | verifier |
|---|---|---|---|
| `DirectSNARK` | Pedersen + IPA (no trusted setup) | `pp.setup(c)` | O(\|F\|) |
| `DirectSNARKKZG` | HyperKZG | `pp.setupKZG(c, srs)` | O(\|F\|) |
| `DirectSNARKPP` | HyperKZG, preprocessing | `pp.setupKZG(c, srs, true)` (the key has `sparkSize()` points) | O(log \|F\|) + 2 pairings |

`DirectSNARKT<GrumpkinEngine>` works on the Grumpkin side (Pedersen + IPA only).

### A circuit made outside (Circom)

A circuit made outside is given as an R1CS shape and a witness: `pp.setup(shape)` / `pp.setupKZG(shape, srs)` and `ds.prove(pp, pk, W, X)` (it returns false if `(W, X)` does not satisfy the shape).

`mzkp/circom.hpp` (not included by `mzkp.hpp`) loads the files of Circom / snarkjs (BN254, or BLS12-381 of `circom --prime bls12381`; the field of the files must be `Fr` of the build).

```cpp
CircomR1CS r1cs;
r1cs.load("circuit.r1cs");
pp.setup(r1cs.shape);
r1cs.loadWitness(W, X, "witness.wtns");
```

The public signals of Circom (the outputs, then the public inputs) become `X`. `MZKP_CIRCOM_R1CS=circuit.r1cs MZKP_CIRCOM_WTNS=witness.wtns bin/circom_test.exe` proves and verifies such a pair.

### Precomputation

The random relaxed pair of the zero-knowledge folding (two MSMs of the size of the circuit) does not depend on the witness, so it can be made in advance.

```cpp
DirectSNARK::Precomputed pre;
DirectSNARK::precompute(pre, pp);
// later
ds.prove(pp, pk, W, X, &pre); // or ds.prove(pp, pk, c, &X, &pre)
```

It removes about 22% of the proving time of the HyperKZG version. A pair is used only once: prove clears `pre`, and a prove with a used `pre` samples a new pair by itself. `CompressedSNARK::precompute(pre, pp)` and `cs.prove(pp, pk, snark, &pre)` do the same for the two curves.

### Serialization

`DirectPublicParams` and the proof have `serialize` / `deserialize`. The proof is Com(W), the random instance, the cross term, two blinding factors and the Spartan proof (about 5 KB for a 6k constraint circuit).

## Groth16

`mzkp/groth16.hpp` (not included by `mzkp.hpp`) is Groth16 [Groth, EUROCRYPT 2016] for the R1CS of Circom, compatible with snarkjs / rapidsnark: the keys of a `.zkey` file, the prover, the verifier and a setup for tests. See [C API](#groth16-c-api) for `mzkp/groth16.h`.

- Only the pairing curve is used (no partner curve), so `MCL_USE_GRUMPKIN=0` is enough.
- The `.zkey` file (version 1, protocol 1 = groth16) of snarkjs is supported for BN254 (bn128 of Circom) and BLS12-381 (bls12381), the curve of the build (`MZKP_CURVE`). The files of the other curve are rejected. BN382 is not supported.

The prover:

```cpp
groth16::ProvingKey pk;
pk.loadZkey("circuit.zkey");
std::vector<Fr> z;
groth16::loadWitness(z, "witness.wtns");
groth16::Proof proof;
proof.prove(pk, z);
std::string proofJson = proof.getJson(), publicJson = groth16::getPublicJson(z.data() + 1, pk.numPublic);
```

The verifier:

```cpp
groth16::VerifyingKey vk;
vk.loadZkey("circuit.zkey");
groth16::Proof proof;
proof.setJson(str, strlen(str)); // proof.json of snarkjs / rapidsnark, or proof.deserialize(buf, size)
std::vector<Fr> X;
groth16::setPublicJson(X, str, strlen(str)); // public.json
bool ok = vk.verify(proof, X);
```

The verifying key is also read from the text of verification_key.json of snarkjs (`snarkjs zkey export verificationkey`) by `vk.setJson(str, size)`. `vk.getJson()` returns the same text as snarkjs, so the key of `groth16::setup` can be given to snarkjs without a `.zkey` file. `vk_alphabeta_12` of the file is not read (it is computed from `vk_alpha_1` and `vk_beta_2`), and a file of the other curve is rejected. `vk.serialize` / `vk.deserialize` are the compact binary form of mzkp.

The setup with a random trapdoor (for tests and benchmarks, see `groth16::Toxic`: there is no MPC ceremony):

```cpp
CircomR1CS r1cs;
r1cs.load("circuit.r1cs");
groth16::ProvingKey pk;
groth16::VerifyingKey vk;
groth16::setup(pk, vk, r1cs.shape);
groth16::saveZkey("circuit.zkey", pk, vk); // for snarkjs / rapidsnark
```

### The proof and the verifier

The proof is (A, C in G1, B in G2) and the verifier checks

```
e(A, B) = e(alpha1, beta2) e(L, gamma2) e(C, delta2), L = IC[0] + sum_{i < numPublic} X[i] IC[i + 1]
```

where X is the public signals (the public outputs and then the public inputs of Circom: public.json of snarkjs).

### The prover

The prover follows snarkjs (groth16 prove): for the wires z (z[0] = 1, the `.wtns` file) and the domain H = { w^i } of domainSize N,

```
a[i] = (A z)[i], b[i] = (B z)[i], c[i] = a[i] b[i] (the values on H of the polynomials a, b, c of degree < N),
h[i] = a(g w^i) b(g w^i) - c(g w^i) for g = the primitive 2N-th root of unity (three inverse NTTs and three NTTs),
A = alpha1 + sum z[i] pA[i] + r delta1, B = beta2 + sum z[i] pB2[i] + s delta2 (B1: the same in G1),
C = sum_{i > numPublic} z[i] pC[i] + sum h[i] pH[i] + s A + r B1 - r s delta1
```

where r and s are random (five MSMs). The matrices A, B and the points are those of the `.zkey` file. C z is not used: the proof is not valid if z does not satisfy the R1CS (`prove` does not check it).

## Gadgets

These headers are not included by `mzkp.hpp`.

| header | gadget | constraints |
|---|---|---|
| `mzkp/sha256.hpp` | SHA-256 | about 26k per block |
| `mzkp/pbkdf2.hpp` | one iteration of PBKDF2-HMAC-SHA256 (a step circuit) | about 54k |
| `mzkp/chacha20.hpp` | ChaCha20 | 21,328 per 64 bytes |
| `mzkp/bignum.hpp` | multi-precision integers | about 5.3k per multiplication of 2048 bits |
| `mzkp/poly1305.hpp` | Poly1305 | 315 per block of 16 bytes |
| `mzkp/chacha20poly1305.hpp` | ChaCha20-Poly1305 | about 416k for 1 KB |
| `mzkp/aes.hpp` | AES-128 / 192 / 256, CTR | 14,464 per block of AES-128 |

### `mzkp/sha256.hpp`

`Sha256Gadget<F>` (the compression function and the hash of a message of a fixed length as constraints, about 26k constraints per block) and `Sha256PreimageCircuit`, the circuit of "I know m such that h = SHA-256(m)" (the length of m is public, the padding is a constant of the circuit, `X` is h packed into two elements by `Sha256Gadget::digestToX`).

`bin/sha256.exe prove -m abc [-kzg [-c2]]` writes a proof and `bin/sha256.exe verify -d <h in hex> -len 3` verifies it without m (`sample/sha256.cpp`).

### `mzkp/pbkdf2.hpp`

`Pbkdf2Sha256StepCircuit`, the step circuit of one iteration of PBKDF2-HMAC-SHA256 for the IVC (two SHA-256 compressions, about 54k constraints; the primary circuit of the IVC has about 81k). The proof of c steps shows "I know the HMAC states of a password whose PBKDF2 with the salt and c iterations is DK": the states after the ipad / opad blocks are the witness of each step and the state z carries their Poseidon commitment, the next block (masked after the first step because z_n is public) and the xor of U_j. The salt is at most 51 bytes and the DK is one block (32 bytes).

That the states are made from a password is proved by `Pbkdf2Sha256KeyCircuit` (DirectSNARK, two compressions, about 53k constraints, a proof of about 6 KB) for the same commitment: "I know the key block of HMAC (the password padded with zeros) whose states are committed".

`bin/pbkdf2.exe prove -p password -s salt -c 1000 [-kzg]` writes the two proofs (about 19 KB) and `bin/pbkdf2.exe verify -dk <DK in hex> -s salt -c 1000 [-kzg]` verifies them (`sample/pbkdf2.cpp`). 1000 iterations take about 41 s (41 ms per iteration, Xeon w9-3495X) with about 0.5 GB of memory; the verification takes about 20 ms.

### `mzkp/chacha20.hpp`

`ChaCha20Gadget`, the block function of ChaCha20 (RFC 8439) on the words of `Sha256Gadget` (`quarterRound`: 260 constraints, `block`: 21,328 constraints for 64 bytes of the key stream, `xorKeyStream`), and the native `chacha20Block` / `chacha20Xor`. It is a part for circuits on encrypted data (no step circuit yet).

### `mzkp/bignum.hpp`

`BigNumGadget`, multi-precision integers in a circuit for a modulus which is not that of the field (`mulMod`, `assertMulMod`, `assertPowMod`, `assertLess`, the sum without the reduction by `add`), and `BigUint` (an unsigned integer of any size for the witness). A multiplication of 2048 bits is about 5.3k constraints, so the verification of RSA-2048 (e = 65537) is about 95k constraints, and one block of Poly1305 is about 440 constraints. It is a part (no circuit of RSA signatures yet; it is written in `test/bignum_test.cpp`).

### `mzkp/poly1305.hpp`

`Poly1305Gadget` on `BigNumGadget` (`setR` with the clamp, `update`: 315 constraints for a block of 16 bytes, `final`: the canonical reduction and the addition of s, 301 constraints; `toElem` / `fromElem` for a state of the IVC), and the native `poly1305`. The tag of 1 KB is about 29k constraints with the message as public inputs.

### `mzkp/chacha20poly1305.hpp`

`ChaCha20Poly1305Gadget`, the AEAD of RFC 8439 made of the two gadgets (`polyKey`, `xorStream`, `updatePad`, `updateLen`, `tag`, `encrypt`; the parts can be called separately), and the native `chacha20Poly1305Encrypt` / `chacha20Poly1305Decrypt`. About 22k constraints per 64 bytes and one more block for the key of Poly1305: the encryption of 1 KB is about 416k constraints with the ciphertext as public inputs.

### `mzkp/aes.hpp`

`AesGadget`, AES-128 / 192 / 256 (FIPS 197) and the CTR mode without lookup tables (`sboxInv`: the inverse of GF(2^8) by a witness, 52 constraints; `parity` for the GF(2)-linear part; `keyExpand`, `encryptBlock`, `ctrXor`), and the native `aesKeyExpand` / `aesEncryptBlock` / `aesCtr`. A block of AES-128 is 14,464 constraints (about 910 per byte) and the key schedule is 4,000: the encryption of 1 KB by AES-128-CTR is about 946k constraints.

## Multithreading

The number of threads is the hardware concurrency, the environment variable `MZKP_NUM_THREADS`, or `setNumThreads(n)`. The results do not depend on the number of threads.

The prover uses `parallelFor` of `mzkp/parallel.hpp` (no OpenMP) for the sparse matrix products, the sum-check rounds, the IPA / HyperKZG folds and the preprocessing oracles. It runs on the thread pool of mcl (`mcl::ec::parallelForThreadN`), so mzkp has no thread of its own. The parallel-for of mzkp is also registered to mcl (`mcl::ec::setParallelFor`, done by `init` / `initAll` and `setNumThreads`), so the MSMs (`mulVec` of mcl) run their windows and point chunks on the same pool with the same number of threads.

A small circuit uses fewer threads on a CPU of many cores: if the number of threads is more than `MZKP_PAR_MANY_THREADS` (16), `prove` and `verify` of `DirectSNARK*` and `HiddenInputSNARK*` use at most max(`MZKP_PAR_MIN_THREADS`, numCons / `MZKP_PAR_MIN_CONS`) threads (the macros are 4 threads and 32 constraints per thread; define `MZKP_PAR_MIN_CONS` as 0 to disable the limit), so a circuit of less than 160 constraints runs on at most 4 threads. A small circuit is mostly sequential, and waking many cores for it costs more than it gains. With 16 threads or less the limit is not used, because a small circuit is the fastest with all of them. `ThreadLimit` of `mzkp/parallel.hpp` is the guard which lowers the number of threads in its scope; `getActiveNumThreads()` returns the number in effect. The IVC (`RecursiveSNARK`, `CompressedSNARK`) is not limited.

The synthesis of the circuits at prove time computes only the values (the linear combinations are merged only at setup), which made the prover of a Poseidon heavy step circuit 3 times faster even with one thread.

## C API

`include/mzkp/mzkp.h` (`lib/libmzkp256.a` or `lib/libmzkp384.a`). See `test/mzkp_c_test.cpp`.

- `mzkpInit`, `mzkpSetNumThreads(n)` (0: the default)
- `mzkpStepCircuitCreate` (from `mzkpStepCircuitR1CS`: matrices and a witness callback)
- `mzkpPublicParamsCreate`, `mzkpRecursiveSNARKCreate`, `mzkpProveStep`, `mzkpVerify`
- `mzkpPublicParams{Serialize,Deserialize}` / `mzkpRecursiveSNARK{Serialize,Deserialize}`
- `mzkpCompressedSNARK{Prove,Verify,Serialize,Deserialize}`
- `mzkpPublicParamsCreateKZG(circuit, ptauFile)`: HyperKZG public parameters (`ptauFile = NULL` gives an insecure test SRS)
- `mzkpPublicParamsCreateKZGEx(circuit, ptauFile, preprocessing)`: the preprocessing SNARK
- `mzkpPublicParamsSetKZGOpening(pp, 2)`: the KZG parameters use HyperKZGc1 by default, and this switches them to HyperKZGc2 (both the prover and the verifier)

### Groth16 (C API)

`include/mzkp/groth16.h` (`lib/libmzkp256.a` or `lib/libmzkp384_256.a`) is the C API of Groth16 of `mzkp/groth16.hpp`: the prover and the verifier for the files of snarkjs / rapidsnark. See `test/groth16_c_test.cpp`.

- The curve is fixed at the build: BN254 (bn128 of Circom) or BLS12-381 (`MCL_USE_GRUMPKIN=0 MCL_FP_BIT=384 MCL_FR_BIT=256`). BN382 is not supported.
- The header does not depend on `mzkp/mzkp.h`, which needs the 2-cycle. In the build of the cycle of BN254, `mzkpGroth16Init` calls `mzkpInit`, so both APIs can be used.
- The functions do not throw an exception: an error (including a failure of the memory allocation) is reported by the return value.

```c
mzkpGroth16Init(MCLBN_COMPILED_TIME_VAR);
// prover
mzkpGroth16Pk *pk = mzkpGroth16LoadPkFromZkey("circuit.zkey");
mclSize n = mzkpGroth16GetPkNumWires(pk);
mclBnFr *z = malloc(sizeof(mclBnFr) * n);
mzkpGroth16LoadWtns(z, n, "witness.wtns");
mzkpGroth16Proof proof;
mzkpGroth16Prove(&proof, pk, z, n);
// verifier: the public signals are z[1 .. numPublic]
mzkpGroth16Vk *vk = mzkpGroth16LoadVkFromZkey("circuit.zkey");
int ok = mzkpGroth16Verify(vk, &proof, z + 1, mzkpGroth16GetVkNumPublicSignals(vk));
```

#### Initialization

- `int mzkpGroth16Init(int compiledTimeVar)`: `mclBn_init` of the curve of the build (`MCL_BN_SNARK1` or `MCL_BLS12_381`). Give `MCLBN_COMPILED_TIME_VAR`. It returns 1 if success. For BLS12-381 it also calls `mclBn_setETHserialization(1)` and `mclBn_setMapToMode(MCL_MAP_TO_MODE_HASH_TO_CURVE)`, the same setting as `mzkp::init`: the points are serialized in the standard format of Zcash / Ethereum, `Fr` is big endian, and `mclBnG1_hashAndMapTo` / `mclBnG2_hashAndMapTo` are hash_to_curve of RFC 9380. In the build of the 2-cycle it calls `mzkpInit`, so the IVC of `mzkp/mzkp.h` can be used after it. It is not thread safe: do not call it while other functions are running.

#### Keys

`mzkpGroth16Pk` (the proving key) and `mzkpGroth16Vk` (the verifying key) are opaque handles. They are made by the Load / Create / Deserialize / Setup functions and destroyed by `mzkpGroth16DestroyPk` / `mzkpGroth16DestroyVk` (NULL is ignored).

- `mzkpGroth16LoadPkFromZkey(path)`, `mzkpGroth16LoadPkFromZkeyBuf(buf, bufSize)`: the proving key of a `.zkey` file of snarkjs (version 1, groth16). The first one maps the file (it is not kept after the function returns), the second one reads the data of the file in a buffer. They return NULL if the file can not be read, is not a `.zkey` of the curve of the build or has an invalid point.
- `mzkpGroth16GetPkNumWires(pk)`: the number of the wires including the wire 0 (the constant 1), which is the size of `z` of `mzkpGroth16Prove`.
- `mzkpGroth16GetPkNumPublicSignals(pk)`, `mzkpGroth16GetVkNumPublicSignals(vk)`: the number of the public signals (the wires 1 .. numPublic), which is the size of `X` of `mzkpGroth16Verify`.
- `mzkpGroth16GetPkDomainSize(pk)`: a power of two.
- `mzkpGroth16LoadVkFromZkey(path)`, `mzkpGroth16LoadVkFromZkeyBuf(buf, bufSize)`: the verifying key of a `.zkey` file. They read only the header and the points of the public signals. They return NULL if error.
- `mzkpGroth16CreateVkFromJson(str, size)`: the verifying key of the text `str[0 .. size)` of verification_key.json of snarkjs (`snarkjs zkey export verificationkey`). It returns NULL if the text is not such a file of the curve of the build or a point is not valid.
- `mzkpGroth16GetVkJson(buf, maxBufSize, vk)`: write the same text as snarkjs. See the rule of `mzkpGroth16GetProofJson`.
- `mzkpGroth16GetVkSerializedByteSize(vk)`, `mzkpGroth16SerializeVk(buf, maxBufSize, vk)`, `mzkpGroth16DeserializeVk(buf, bufSize)`: the serialization of mcl (alpha1, beta2, gamma2, delta2, the number of IC, IC), which is not a format of snarkjs. Serialize returns the written size if success else 0. Deserialize returns NULL if the data is broken.

#### Setup

- `int mzkpGroth16SetupFromR1cs(mzkpGroth16Pk **pk, mzkpGroth16Vk **vk, const char *path)`, `mzkpGroth16SetupFromR1csBuf(pk, vk, buf, bufSize)`: make the keys from a `.r1cs` file of Circom (version 1) with a random trapdoor, which is thrown away. This is for tests, benchmarks or a verifier who makes the keys for itself: there is no MPC ceremony, so the one who calls this function could have made a false proof if the trapdoor were kept. They return 1 if success, then `*pk` and `*vk` are the new keys (destroy them by the Destroy functions). They return 0 if the file is not a `.r1cs` of the scalar field of the build or it is broken (`*pk` and `*vk` are not changed).
- `int mzkpGroth16SaveZkey(path, pk, vk)`: write the keys as a `.zkey` file of snarkjs (no contribution), which snarkjs and rapidsnark can read. `vk` must be the verifying key of `pk`. It returns 1 if success.

```c
mzkpGroth16Pk *pk;
mzkpGroth16Vk *vk;
if (mzkpGroth16SetupFromR1cs(&pk, &vk, "circuit.r1cs")) {
	mzkpGroth16SaveZkey("circuit.zkey", pk, vk);
}
```

#### Prove and verify

- `mzkpGroth16LoadWtns(z, maxN, path)`, `mzkpGroth16LoadWtnsBuf(z, maxN, buf, bufSize)`: read the wires of a `.wtns` file of snarkjs (version 2) to `z[0 .. n)` where n is the number of the wires of the file (`z[0]` = 1). They return n if success, 0 if the file is not a `.wtns` of the scalar field of the build or n > `maxN`.
- `mzkpGroth16Prove(proof, pk, z, n)`: make the proof of the wires `z[n]` (n = `mzkpGroth16GetPkNumWires(pk)`, `z[0]` = 1, the order of the `.wtns` file). It returns 1 if success, 0 if n or `z[0]` is wrong or the random source of the OS fails (`proof` is not changed). The R1CS is not checked: the proof is not valid if `z` does not satisfy it.
- `mzkpGroth16Verify(vk, proof, X, n)`: verify the proof for the public signals `X[n]` (n = `mzkpGroth16GetVkNumPublicSignals(vk)`). It returns 1 if valid.

#### Proof and public signals

`mzkpGroth16Proof` is a struct of `mclBnG1 A`, `mclBnG2 B`, `mclBnG1 C` (pi_a, pi_b, pi_c of snarkjs).

- `mzkpGroth16GetProofSerializedByteSize()`, `mzkpGroth16SerializeProof(buf, maxBufSize, proof)`, `mzkpGroth16DeserializeProof(proof, buf, bufSize)`: A, B, C by the serialization of mcl, 128 bytes for BN254 (32 + 64 + 32) and 192 bytes for BLS12-381 (48 + 96 + 48). Serialize returns the written size if success else 0. Deserialize returns the read size if success else 0 (the points are valid and not zero if it succeeds).
- `mzkpGroth16GetProofJson(buf, maxBufSize, proof)`: proof.json of snarkjs / rapidsnark. It writes the text with the terminating NUL and returns its length (without the NUL). It returns 0 if `maxBufSize` <= the length. If `buf` is NULL, it only returns the length. `mzkpGroth16GetVkJson` and `mzkpGroth16GetPublicJson` follow the same rule.
- `mzkpGroth16SetProofJson(proof, str, size)`: it returns 1 if success, 0 if `str[0 .. size)` is not the form of proof.json or a point is not valid.
- `mzkpGroth16GetPublicJson(buf, maxBufSize, X, n)`, `mzkpGroth16SetPublicJson(X, n, str, size)`: public.json of snarkjs, an array of the decimal strings of the public signals such as `["35", "5"]`. Set reads the n values to `X` and returns 1 if success, 0 if the text is not such an array of n values.

## Samples

`make sample` builds them in `bin/` (`bin384/` etc. for the other configurations).

### hashchain

`sample/hashchain.cpp` proves a hash chain z_{i+1} = Poseidon^k(z_i) by the IVC and verifies it in a time independent of the number of steps.

```
bin/hashchain.exe prove  -n 1000 -k 100 -x 123 -o proof.bin   # 1000 steps, 100 hashes per step
bin/hashchain.exe verify -n 1000 -k 100 -x 123 -o proof.bin
bin/hashchain.exe -h
```

`prove` writes the IVC proof (`proof.bin`, contains the witnesses, not zero-knowledge) and the compressed proof (`proof.bin.z`, about 10 KB, zero-knowledge). `verify` checks both. With k = 100 the primary circuit has about 66k constraints, a step takes about 0.13 s with one thread (37 ms with 64 threads) and the IVC proof is 6.5 MB.

- `-kzg` (an insecure fixed SRS) or `-ptau file.ptau` (a snarkjs powers of tau file) switches the BN254 side to HyperKZG.
- `-pp` (with one of them) switches to the preprocessing SNARK.
- `-c2` (with `-kzg` or `-ptau`) uses HyperKZGc2 (the opening by two commitments instead of one).

### Others

- `sample/sha256.cpp`: see [`mzkp/sha256.hpp`](#mzkpsha256hpp).
- `sample/pbkdf2.cpp`: see [`mzkp/pbkdf2.hpp`](#mzkppbkdf2hpp).
- `sample/gen_ptau.cpp`: writes an INSECURE `.ptau` file for the curves without a ceremony.

## Timing

Xeon w9-3495X, BN254 / Grumpkin, 1 thread / 64 threads.

hashchain with 100 hashes per step (66k constraints):

| | 1 thread | 64 threads |
|---|---|---|
| proveStep | 143 ms (was 446 ms before the value-only synthesis) | 37 ms |
| compressed proof (IPA) | 2.3 s | 0.37 s |
| compressed proof (`-pp -kzg`) | 16.9 s | 1.7 s |
| verification of the IVC proof | 180 ms | 24 ms |

The verification of the IVC proof (the satisfiability checks) also uses the threads.

CompressedSNARK of the cubic step:

| | 1 thread | 64 threads |
|---|---|---|
| IPA | 0.66 s | 0.16 s |
| HyperKZG | 0.29 s | 0.13 s |
| preprocessing | 3.9 s | 0.57 s |

DirectSNARK of a Poseidon preimage circuit (IPA / HyperKZG / preprocessing):

| constraints | prove, 1 thread | prove, 64 threads | verify |
|---|---|---|---|
| 6.5k | 165 / 77 / 1917 ms | 67 / 35 / 311 ms | 11.4 / 2.8 / 0.9 ms |
| 20k | 593 / 218 / 7800 ms | 107 / 73 / 904 ms | 38 / 7.9 / 0.9 ms |

The preprocessing prover commits the memory oracles of size N = pow2(nnz) (2^20 for the 20k circuit because the MDS of Poseidon is dense), so it is slower.

The window split of the MSM in mcl (instead of splitting the points in mzkp) made the IPA proofs 1.8-2.2 times faster with 64 threads.
