# mzkp

mzkp is a C++ library of zero-knowledge proofs built on [mcl](https://github.com/herumi/mcl).
It implements Nova (folding-scheme based IVC, [Kothapalli, Setty, Tzialla 2021](https://eprint.iacr.org/2021/370)) on the BN254 / Grumpkin cycle (or the BN382 / Grumpkin382 cycle) and SNARKs for a single R1CS circuit on BN254, BN382 or BLS12-381.

The API follows [microsoft/Nova](https://github.com/microsoft/Nova) (StepCircuit / PublicParams / RecursiveSNARK / CompressedSNARK) and the IVC is built with [CycleFold](https://eprint.iacr.org/2023/1192) : the BN254 side circuit runs the step and folds its own instances natively, and the two point operations of the folding are delegated to a small Grumpkin side circuit (about 1.6k constraints : the folding scalar is r = (2 k1 + 1) + lambda (2 k2 + 1) for the 128-bit challenge c = k1 + 2^64 k2, so the circuit computes r Q with the GLV endomorphism of BN254 in 64 shared doublings) whose instances are folded by the BN254 side circuit. The Poseidon parameters and the circuits are not compatible with microsoft/Nova.

This library is experimental. The API is not fixed yet and may change without backward compatibility.

## Build

```
git clone --recursive https://github.com/herumi/mzkp
cd mzkp
make -j
make test
```

`src/mcl` is a git submodule and is built with `MCL_FP_BIT=256 MCL_USE_GRUMPKIN=1`. The library is header only except the C API (`lib/libmzkp.a`).

### The BN382 / Grumpkin382 cycle

`make MCL_USE_GRUMPKIN=2` builds mzkp on the cycle of BN382 and Grumpkin382 (382-bit fields, `MCL_FP_BIT=384`) instead of BN254 and Grumpkin. It needs mcl with `MCL_USE_GRUMPKIN=2`.

```
make clean mcl_clean
make -j MCL_USE_GRUMPKIN=2
make test MCL_USE_GRUMPKIN=2
```

- The cycle is fixed at compile time (`include/mzkp/config.hpp`) : a field element is 48 bytes, and a value of the other field is 6 limbs / 3 chunks in the circuits, so the circuits are larger and the MSM is 2.2 to 2.8 times slower than those of BN254.
- The proofs and the public parameters of the two cycles are not compatible.
- circom (`mzkp/circom.hpp`) is not supported because circom has no prime of this cycle.
- There is no ceremony for BN382. `bin/gen_ptau.exe power` (`sample/gen_ptau.cpp`) writes an INSECURE `.ptau` file (`ptau382_insecure_<power>.ptau`, tau is known to whoever ran it) which `-ptau` of the samples and `KZGSRS::loadPtau` read. Replace it with the result of a ceremony for a real use.

### Without the cycle

`make MCL_USE_GRUMPKIN=0` uses only one pairing curve (BN254, BN382 with `MCL_FP_BIT=384`, or BLS12-381 with `MCL_FP_BIT=384 MCL_FR_BIT=256`) and mcl without the class `GG`. The parts which do not need the partner curve are available : `DirectSNARK`, `HiddenInputSNARK`, the Spartan / IPA / HyperKZG arguments and the gadgets (`sha256.hpp`, `bignum.hpp`, `aes.hpp`, `jpki.hpp`, `bbs.hpp`, ...).

```
make test MCL_USE_GRUMPKIN=0
make test MCL_USE_GRUMPKIN=0 MCL_FP_BIT=384
make test MCL_USE_GRUMPKIN=0 MCL_FP_BIT=384 MCL_FR_BIT=256
```

- The IVC (`nova.hpp`, `compressed.hpp`, `step_r1cs.hpp`, `pbkdf2.hpp`), `GrumpkinEngine` and the C API (`lib/libmzkp.a`) are not available. `mzkp.hpp` includes only `direct.hpp`, and including `nova.hpp` is a compile error.
- `MZKP_CURVE` (1 : BN254, 2 : BN382, 3 : BLS12-381) of `include/mzkp/config.hpp` tells the curve.
- The proofs of `DirectSNARK` are compatible with those of the cycle of the same BN curve (the generator, the commitment keys and the transcripts are the same).

BLS12-381 (`MCL_FP_BIT=384 MCL_FR_BIT=256`, which is the default configuration of mcl) :

- The engine is `BnEngine` (the name is kept) : the circuits are over the 255-bit scalar field `Fr` (32 bytes, `FIELD_BYTE`) and the points of G1 have 381-bit coordinates (48 bytes, `BASE_BYTE`).
- The generators of the commitment keys are derived by hash_to_curve of RFC 9380 (`BLS12381G1_XMD:SHA-256_SSWU_RO_`) because the cofactor of G1 is not 1. mcl checks the order of the points of G1 and G2 when they are deserialized.
- `ROScalar` (the random oracle which absorbs the coordinates of a point in the scalar field, for the IVC) is not available.
- `bbs.hpp` is still the prototype of mzkp. It is not the ciphersuite of the IETF drafts (the generators, the domain and the map from the messages to the scalars are different).
- circom (`mzkp/circom.hpp`) is not supported. `bin/gen_ptau.exe` writes an INSECURE `ptau381_insecure_<power>.ptau` ; a `.ptau` file of a real ceremony for BLS12-381 has not been tested.

## C++ API

```cpp
#include <mzkp/mzkp.hpp>
using namespace mzkp;

// z_{i+1} = z_i^3 + z_i + 5
struct CubicCircuit : StepCircuit<mcl::Fr> {
	size_t arity() const override { return 1; }
	bool synthesize(ConstraintSystem<mcl::Fr>& cs, const Lin<mcl::Fr> *zIn, Lin<mcl::Fr> *zOut) const override
	{
		Lin<mcl::Fr> x2, x3;
		cs.sqr(x2, zIn[0]);
		cs.mul(x3, x2, zIn[0]);
		zOut[0] = x3 + zIn[0] + mcl::Fr(5);
		return true;
	}
};

initAll();
CubicCircuit step;
PublicParams pp;
pp.setup(step);
std::vector<mcl::Fr> z0(1, 3);
RecursiveSNARK snark;
snark.init(pp, step, z0);
for (int i = 0; i < 10; i++) snark.proveStep(pp, step);
std::vector<mcl::Fr> zOut;
bool ok = snark.verify(zOut, pp, 10, z0);
```

- `StepCircuit<F>` : the step function F as constraints (`ConstraintSystem` and `Lin` are a bellpepper style builder).
- `R1CSStepCircuit<F>` (`mzkp/step_r1cs.hpp`) : a step circuit given as R1CS matrices and a witness callback (for Circom etc.).
- `PublicParams` : the shapes of the primary (BN254) circuit and the EC (Grumpkin) circuit, the Pedersen commitment keys and the digest.
- `RecursiveSNARK` : the IVC proof. `init`, `proveStep` (the first call only sets the number of steps to 1 as in microsoft/Nova), `verify`.
- `PublicParams` and `RecursiveSNARK` have `serialize(buf, maxBufSize)` / `getSerializedByteSize()` / `deserialize(buf, bufSize)` (the return value is the size if success else 0). A deserialized proof can be verified and continued.
- `CompressedSNARK` (`mzkp/compressed.hpp`) : a succinct zero-knowledge proof (about 10 KB) made from a `RecursiveSNARK` by Spartan (without preprocessing, for relaxed R1CS) and the inner product argument on both curves, as the CompressedSNARK of microsoft/Nova. `CompressedSNARK::setup(pk, vk, pp)`, `cs.prove(pp, pk, snark)`, `cs.verify(zOut, vk, pp, numSteps, z0)`. The verifier is O(|F|) (no preprocessing) but the proof is O(log |F|).
- `CompressedSNARKKZG` : the same with HyperKZG on the BN254 side (the evaluation argument is verified by pairings instead of an O(n) MSM). It needs public parameters made by `PublicParams::setupKZG(step, srs)` with a `KZGSRS` (`mzkp/kzg.hpp` : powers of tau, loaded from a snarkjs `.ptau` file by `loadPtau`, or an insecure random one by `setupInsecure` for tests). The Spartan verifier still evaluates the R1CS matrices in O(|F|) (no preprocessing).
- `HyperKZGc1` / `HyperKZGc2` : `c1` / `c2` is the number of the commitments of the opening of HyperKZG. `HyperKZG`, `CompressedSNARKKZG`, `CompressedSNARKPP`, `DirectSNARKKZG`, `DirectSNARKPP` are the aliases of the `c1` versions (the default) : the three points are opened by one commitment (scheme 1 of Shplonk, the batch opening of KZG) and the verifier computes three Miller loops (no scalar multiplication of G2). It uses tau^2 H, tau^3 H of the SRS, which `KZGSRS` always holds. `CompressedSNARKKZGc2` / `CompressedSNARKPPc2` / `DirectSNARKKZGc2` / `DirectSNARKPPc2` use `HyperKZGc2`, which opens by two commitments (scheme 2 of Shplonk) : the proof is 32 bytes longer and the prover has one more MSM of the size of the circuit (`c1` is about 8% faster for 128k constraints) ; the verifier computes two Miller loops instead of three (about 0.1 ms less). The keys of one are converted to the other by `convertKeys` without the preprocessing.
- `CompressedSNARKPP` : the preprocessing SNARK (MicroSpartan, `mzkp/spartan/ppsnark.hpp`, as the ppsnark of microsoft/Nova) with HyperKZG on the BN254 side. The sparse matrices are committed in the setup and their evaluations are proved by a LogUp style memory check, so the verifier of the BN254 side does O(log N) field work, a 15-point MSM and one HyperKZG verification (about 0.6 ms). It needs `PublicParams::setupKZG(step, srs, true)` whose BN254 key has `sparkSize()` = pow2(max(nnz, 2 numVars, numCons)) generators (2^18 for a small step circuit). The Grumpkin side (the EC circuit, 2048 after padding) stays Spartan + IPA (about 3.7 ms, mostly the 2048-point MSM of the IPA with the AVX-512 IFMA kernel of mcl for `GG`), which still dominates the verification (about 5.6 ms in total).

## DirectSNARK (a zero-knowledge SNARK of one circuit, without IVC)

`mzkp/direct.hpp` proves one R1CS circuit directly, as the DirectSNARK of microsoft/Nova : the witness is committed with a random blinding factor, a uniformly random relaxed pair is folded into it (zero knowledge), and the folded pair is proved by Spartan. The public inputs are allocated by `cs.allocInput` / `cs.allocInputLin` and the private witness by `cs.alloc` / `cs.allocLin`.

```cpp
// I know x such that y = x^3 + x + 5 (y public)
struct CubicCircuit : Circuit<mcl::Fr> {
	mcl::Fr x, y;
	bool synthesize(ConstraintSystem<mcl::Fr>& cs) const override
	{
		Lin<mcl::Fr> yL = cs.allocInputLin(y), xL = cs.allocLin(x), x2, x3;
		cs.sqr(x2, xL);
		cs.mul(x3, x2, xL);
		cs.assertEqual(x3 + xL + mcl::Fr(5), yL);
		return true;
	}
};

CubicCircuit c; // set c.x and c.y
DirectPublicParams pp;
pp.setup(c); // the constraints must not depend on the values
DirectSNARK::ProverKey pk;
DirectSNARK::VerifierKey vk;
DirectSNARK::setup(pk, vk, pp);
DirectSNARK ds;
std::vector<mcl::Fr> X;
ds.prove(pp, pk, c, &X); // X = the public inputs (y)
bool ok = ds.verify(vk, pp, X);
```

- `DirectSNARK` : Pedersen + IPA (no trusted setup, the verifier is O(|F|)), `DirectSNARKKZG` : HyperKZG (`DirectPublicParams::setupKZG(c, srs)`), `DirectSNARKPP` : the preprocessing SNARK with HyperKZG (`setupKZG(c, srs, true)`, the key has `sparkSize()` points, the verifier is O(log |F|) + 2 pairings). `DirectSNARKT<GrumpkinEngine>` works on the Grumpkin side (Pedersen + IPA only).
- `mzkp/sha256.hpp` (not included by `mzkp.hpp`) : `Sha256Gadget<F>` (the compression function and the hash of a message of a fixed length as constraints, about 26k constraints per block) and `Sha256PreimageCircuit`, the circuit of "I know m such that h = SHA-256(m)" (the length of m is public, the padding is a constant of the circuit, `X` is h packed into two elements by `Sha256Gadget::digestToX`). `bin/sha256.exe prove -m abc [-kzg [-c2]]` writes a proof and `bin/sha256.exe verify -d <h in hex> -len 3` verifies it without m (`sample/sha256.cpp`).
- `mzkp/pbkdf2.hpp` (not included by `mzkp.hpp`) : `Pbkdf2Sha256StepCircuit`, the step circuit of one iteration of PBKDF2-HMAC-SHA256 for the IVC (two SHA-256 compressions, about 54k constraints ; the primary circuit of the IVC has about 81k). The proof of c steps shows "I know the HMAC states of a password whose PBKDF2 with the salt and c iterations is DK" : the states after the ipad / opad blocks are the witness of each step and the state z carries their Poseidon commitment, the next block (masked after the first step because z_n is public) and the xor of U_j. The salt is at most 51 bytes and the DK is one block (32 bytes). That the states are made from a password is proved by `Pbkdf2Sha256KeyCircuit` (DirectSNARK, two compressions, about 53k constraints, a proof of about 6 KB) for the same commitment : "I know the key block of HMAC (the password padded with zeros) whose states are committed". `bin/pbkdf2.exe prove -p password -s salt -c 1000 [-kzg]` writes the two proofs (about 19 KB) and `bin/pbkdf2.exe verify -dk <DK in hex> -s salt -c 1000 [-kzg]` verifies them (`sample/pbkdf2.cpp`). 1000 iterations take about 41 s (41 ms per iteration, Xeon w9-3495X) with about 0.5 GB of memory ; the verification takes about 20 ms.
- `mzkp/chacha20.hpp` (not included by `mzkp.hpp`) : `ChaCha20Gadget`, the block function of ChaCha20 (RFC 8439) on the words of `Sha256Gadget` (`quarterRound` : 260 constraints, `block` : 21,328 constraints for 64 bytes of the key stream, `xorKeyStream`), and the native `chacha20Block` / `chacha20Xor`. It is a part for circuits on encrypted data (no step circuit yet).
- `mzkp/bignum.hpp` (not included by `mzkp.hpp`) : `BigNumGadget`, multi-precision integers in a circuit for a modulus which is not that of the field (`mulMod`, `assertMulMod`, `assertPowMod`, `assertLess`, the sum without the reduction by `add`), and `BigUint` (an unsigned integer of any size for the witness). A multiplication of 2048 bits is about 5.3k constraints, so the verification of RSA-2048 (e = 65537) is about 95k constraints, and one block of Poly1305 is about 440 constraints. It is a part (no circuit of RSA signatures yet ; it is written in `test/bignum_test.cpp`).
- `mzkp/poly1305.hpp` (not included by `mzkp.hpp`) : `Poly1305Gadget` on `BigNumGadget` (`setR` with the clamp, `update` : 315 constraints for a block of 16 bytes, `final` : the canonical reduction and the addition of s, 301 constraints ; `toElem` / `fromElem` for a state of the IVC), and the native `poly1305`. The tag of 1 KB is about 29k constraints with the message as public inputs.
- `mzkp/chacha20poly1305.hpp` (not included by `mzkp.hpp`) : `ChaCha20Poly1305Gadget`, the AEAD of RFC 8439 made of the two gadgets (`polyKey`, `xorStream`, `updatePad`, `updateLen`, `tag`, `encrypt` ; the parts can be called separately), and the native `chacha20Poly1305Encrypt` / `chacha20Poly1305Decrypt`. About 22k constraints per 64 bytes and one more block for the key of Poly1305 : the encryption of 1 KB is about 416k constraints with the ciphertext as public inputs.
- `mzkp/aes.hpp` (not included by `mzkp.hpp`) : `AesGadget`, AES-128 / 192 / 256 (FIPS 197) and the CTR mode without lookup tables (`sboxInv` : the inverse of GF(2^8) by a witness, 52 constraints ; `parity` for the GF(2)-linear part ; `keyExpand`, `encryptBlock`, `ctrXor`), and the native `aesKeyExpand` / `aesEncryptBlock` / `aesCtr`. A block of AES-128 is 14,464 constraints (about 910 per byte) and the key schedule is 4,000 : the encryption of 1 KB by AES-128-CTR is about 946k constraints.
- A circuit made outside is given as an R1CS shape and a witness : `pp.setup(shape)` / `pp.setupKZG(shape, srs)` and `ds.prove(pp, pk, W, X)` (it returns false if `(W, X)` does not satisfy the shape). `mzkp/circom.hpp` (not included by `mzkp.hpp`) loads the files of Circom / snarkjs (BN254 only, mapped by `cybozu/mmap.hpp`) : `CircomR1CS r1cs; r1cs.load("circuit.r1cs"); pp.setup(r1cs.shape); r1cs.loadWitness(W, X, "witness.wtns");`. The public signals of Circom (the outputs, then the public inputs) become `X`. `MZKP_CIRCOM_R1CS=circuit.r1cs MZKP_CIRCOM_WTNS=witness.wtns bin/circom_test.exe` proves and verifies such a pair.
- The random relaxed pair of the zero-knowledge folding (two MSMs of the size of the circuit) does not depend on the witness, so it can be made in advance : `DirectSNARK::Precomputed pre; DirectSNARK::precompute(pre, pp);` and later `ds.prove(pp, pk, W, X, &pre)` (or `ds.prove(pp, pk, c, &X, &pre)`). It removes about 22% of the proving time of the HyperKZG version. A pair is used only once : prove clears `pre`, and a prove with a used `pre` samples a new pair by itself. `CompressedSNARK::precompute(pre, pp)` and `cs.prove(pp, pk, snark, &pre)` do the same for the two curves.
- `DirectPublicParams` and the proof have `serialize` / `deserialize`. The proof is Com(W), the random instance, the cross term, two blinding factors and the Spartan proof (about 5 KB for a 6k constraint circuit).
- Timing (a Poseidon preimage circuit, 1 thread, 64 threads in parentheses) : 6.5k constraints : prove 165 (67) / 77 (35) / 1917 (311) ms and verify 11.4 / 2.8 / 0.9 ms for IPA / HyperKZG / preprocessing. 20k constraints : prove 593 (107) / 218 (73) / 7800 (904) ms and verify 38 / 7.9 / 0.9 ms. The preprocessing prover commits the memory oracles of size N = pow2(nnz) (2^20 for the 20k circuit because the MDS of Poseidon is dense), so it is slower.

## Multithreading

The prover uses `parallelFor` of `mzkp/parallel.hpp` (no OpenMP) for the sparse matrix products, the sum-check rounds, the IPA / HyperKZG folds and the preprocessing oracles. It runs on the thread pool of mcl (`mcl::ec::parallelForThreadN`), so mzkp has no thread of its own. The parallel-for of mzkp is also registered to mcl (`mcl::ec::setParallelFor`, done by `init` / `initAll` and `setNumThreads`), so the MSMs (`mulVec` of mcl) run their windows and point chunks on the same pool with the same number of threads. The number of threads is the hardware concurrency, the environment variable `MZKP_NUM_THREADS`, or `setNumThreads(n)`. The results do not depend on the number of threads. The synthesis of the circuits at prove time computes only the values (the linear combinations are merged only at setup), which made the prover of a Poseidon heavy step circuit 3 times faster even with one thread.

Timing (Xeon w9-3495X, 1 thread / 64 threads) : hashchain with 100 hashes per step (66k constraints) : proveStep 143 / 37 ms (was 446 ms before the value-only synthesis), the compressed proof (IPA) 2.3 s / 0.37 s, the preprocessing one (`-pp -kzg`) 16.9 s / 1.7 s. CompressedSNARK of the cubic step : IPA 0.66 / 0.16 s, HyperKZG 0.29 / 0.13 s, preprocessing 3.9 / 0.57 s. DirectSNARK of 20k constraints : IPA 0.59 / 0.11 s, HyperKZG 0.22 / 0.07 s, preprocessing 7.8 / 0.90 s. The verification of the IVC proof (the satisfiability checks) also uses the threads (180 / 24 ms). The window split of the MSM in mcl (instead of splitting the points in mzkp) made the IPA proofs 1.8-2.2 times faster with 64 threads.

## C API

`include/mzkp/mzkp.h` : `mzkpInit`, `mzkpSetNumThreads(n)` (0 : the default), `mzkpStepCircuitCreate` (from `mzkpStepCircuitR1CS` : matrices and a witness callback), `mzkpPublicParamsCreate`, `mzkpRecursiveSNARKCreate`, `mzkpProveStep`, `mzkpVerify`, `mzkpPublicParams{Serialize,Deserialize}` / `mzkpRecursiveSNARK{Serialize,Deserialize}`, `mzkpCompressedSNARK{Prove,Verify,Serialize,Deserialize}`, `mzkpPublicParamsCreateKZG(circuit, ptauFile)` (HyperKZG public parameters ; `ptauFile = NULL` gives an insecure test SRS) and `mzkpPublicParamsCreateKZGEx(circuit, ptauFile, preprocessing)` (the preprocessing SNARK). The KZG parameters use HyperKZGc1 by default ; `mzkpPublicParamsSetKZGOpening(pp, 2)` switches them to HyperKZGc2 (both the prover and the verifier). See `test/mzkp_c_test.cpp`.

## Demo

`sample/hashchain.cpp` proves a hash chain z_{i+1} = Poseidon^k(z_i) by the IVC and verifies it in a time independent of the number of steps.

```
make sample
bin/hashchain.exe prove  -n 1000 -k 100 -x 123 -o proof.bin   # 1000 steps, 100 hashes per step
bin/hashchain.exe verify -n 1000 -k 100 -x 123 -o proof.bin
bin/hashchain.exe -h
```

`prove` writes the IVC proof (`proof.bin`, contains the witnesses, not zero-knowledge) and the compressed proof (`proof.bin.z`, about 10 KB, zero-knowledge). `verify` checks both. With k = 100 the primary circuit has about 66k constraints, a step takes about 0.13 s with one thread (37 ms with 64 threads) and the IVC proof is 6.5 MB. The verification time is independent of the number of steps. `-kzg` (an insecure fixed SRS) or `-ptau file.ptau` (a snarkjs powers of tau file) switches the BN254 side to HyperKZG, and `-pp` (with one of them) to the preprocessing SNARK. `-c2` (with `-kzg` or `-ptau`) uses HyperKZGc2 (the opening by two commitments instead of one).

## Files

- `include/mzkp/r1cs.hpp` : (relaxed) R1CS, Pedersen commitment, the engines of the cycle
- `include/mzkp/poseidon.hpp` : Poseidon (the parameters `poseidon_param.hpp` are generated by `misc/gen_poseidon.py`)
- `include/mzkp/nifs.hpp` : the folding scheme and the random oracle
- `include/mzkp/cs.hpp` : the constraint system builder and basic gadgets
- `include/mzkp/gadget.hpp` : the gadgets of the verifier circuit (Poseidon, points, limbs, instances)
- `include/mzkp/nova.hpp` : the primary circuit, the EC circuit of CycleFold, `PublicParams`, `RecursiveSNARK`
- `include/mzkp/direct.hpp` : DirectSNARK (a zero-knowledge SNARK of one circuit without IVC)
- `include/mzkp/parallel.hpp` : the thread pool and parallelFor of the prover
- `include/mzkp/transcript.hpp`, `include/mzkp/spartan/{poly,sumcheck,ipa,hyperkzg,snark,ppsnark}.hpp`, `include/mzkp/kzg.hpp`, `include/mzkp/compressed.hpp` : the compressed SNARK (Fiat-Shamir transcript, multilinear polynomials, sum-check, IPA, HyperKZG, the KZG SRS, Spartan for relaxed R1CS with and without preprocessing)

## License

modified new BSD License
http://opensource.org/licenses/BSD-3-Clause
