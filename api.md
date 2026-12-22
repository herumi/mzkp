# The API of mzkp

The details which are not in [readme.md](readme.md). The API is not fixed yet and may change without backward compatibility.

- [Build configurations](#build-configurations)
- [IVC](#ivc)
- [Compressed SNARK](#compressed-snark)
- [DirectSNARK](#directsnark)
- [HiddenInputSNARK](#hiddeninputsnark)
- [Groth16](#groth16)
- [Lookup and CNN arguments](#lookup-and-cnn-arguments)
- [Gadgets](#gadgets)
- [Multithreading](#multithreading)
- [C API](#c-api)
- [Samples](#samples)
- [Timing](#timing)

`mzkp/mzkp.hpp` includes the IVC, the compressed SNARK and DirectSNARK. Include the other headers explicitly.

Call `mzkp::init()` (`mzkp/init.hpp`, included by the headers of mzkp) once before any other function. It initializes mcl for the curves of the build and the Poseidon parameters, and returns true if success. `initCurve()` is the low-level one which initializes only the curves, without the Poseidon parameters. The C API has `mzkpInit` and `mzkpGroth16Init` instead. These functions are not thread safe.

The provers take their random numbers from the random source of the OS (through mcl). If it fails, a function returns false or throws `cybozu::Exception`, depending on the function. Handle both in C++, and do not use the output of a failed call. No exception goes out of the [C API](#c-api): its functions return 0 or NULL.

## Build configurations

| command | curve | `MZKP_CURVE` | IVC | suffix | compile options |
|---|---|---|---|---|---|
| `make` | bn254 / Grumpkin | 1 | yes | `256` | `-DMCL_FP_BIT=256 -DMCL_FR_BIT=256 -DMCL_USE_GRUMPKIN=1` |
| `make MCL_USE_GRUMPKIN=2` | bn382 / Grumpkin382 | 2 | yes | `384` | `-DMCL_FP_BIT=384 -DMCL_FR_BIT=384 -DMCL_USE_GRUMPKIN=2` |
| `make MCL_USE_GRUMPKIN=0 MCL_FP_BIT=384 MCL_FR_BIT=256` | BLS12-381 | 3 | no | `384_256` | `-DMCL_FP_BIT=384 -DMCL_FR_BIT=256 -DMCL_USE_GRUMPKIN=0` |

The configuration is fixed at compile time (`include/mzkp/config.hpp`). Each configuration has its own library and directories, so they can be built side by side. `make all_libs` builds `libmzkp256.a`, `libmzkp384_256.a` and `libmzkp384.a`.

`lib/libmzkp<suffix>.a` is the only library to link: it contains the C API of mzkp, mcl and, for BLS12-381, the BBS signature of mcl (`src/bbs.cpp`). The libraries of different configurations can't be linked into one program. The executables (the tests and the samples) are made in `bin<suffix>/`, but in `bin/` for the default configuration (256).

Compile your C++ code with the compile options of the table, the same as those of the library. The default of mcl without them is BLS12-381, which does not match the other libraries.

### The bn382 / Grumpkin382 cycle

Let

- p = 0x240026400f3d82b2e42de125b00158405b710818ac00000840046200950400000000001380052e000000000000000013
- r = 0x240026400f3d82b2e42de125b00158405b710818ac000007e0042f008e3e00000000001080046200000000000000000d

bn382 is $y^2 = x^3 + 2$ over $F_p$ and its order is $r$. Grumpkin382 is $y^2 = x^3 + 2$ over $F_r$ and its order is $p$.

`make MCL_USE_GRUMPKIN=2` builds mzkp on the cycle of bn382 and Grumpkin382 (382-bit fields, `MCL_FP_BIT=384`) instead of bn254 and Grumpkin. It needs mcl with `MCL_USE_GRUMPKIN=2`.

```
make -j MCL_USE_GRUMPKIN=2
make test MCL_USE_GRUMPKIN=2
```

- The proofs and the public parameters of the two cycles are not compatible.
- circom (`mzkp/circom.hpp`) is not supported because circom has no prime of this cycle.
- There is no ceremony for bn382. `bin384/gen_ptau.exe power` (`sample/gen_ptau.cpp`) writes an INSECURE `.ptau` file (`ptau382_insecure_<power>.ptau`, tau is known to whoever ran it) which `-ptau` of the samples and `KZGSRS::loadPtau` read. Replace it with the result of a ceremony for a real use.

### BLS12-381

`make MCL_USE_GRUMPKIN=0 MCL_FP_BIT=384 MCL_FR_BIT=256` uses only BLS12-381, which has no partner curve.

```
make -j MCL_USE_GRUMPKIN=0 MCL_FP_BIT=384 MCL_FR_BIT=256
make test MCL_USE_GRUMPKIN=0 MCL_FP_BIT=384 MCL_FR_BIT=256
```

- The available parts are `DirectSNARK`, [`HiddenInputSNARK`](#hiddeninputsnark), Groth16 (and its [C API](#groth16-c-api)), the Spartan / IPA / HyperKZG arguments, the gadgets (`sha256.hpp`, `bignum.hpp`, `aes.hpp`, ...) and the BBS signature ([`bbs.hpp`](#mzkpbbshpp)).
- This configuration is compatible with Ethereum. See [Curve Parameters](https://github.com/herumi/mcl/blob/master/api.md#curve-parameters) of mcl for BLS12-381.
- `bin384_256/gen_ptau.exe` writes an INSECURE `ptau381_insecure_<power>.ptau`; a `.ptau` file of a real ceremony for BLS12-381 has not been tested.

## IVC

The IVC is built with [CycleFold](https://eprint.iacr.org/2023/1192): the bn254 side circuit runs the step and folds its own instances natively, and the two point operations of the folding are delegated to a small Grumpkin side circuit whose instances are folded by the bn254 side circuit. The Grumpkin side circuit has about 1.6K constraints.

See [readme.md](readme.md#ivc) for an example.

- `StepCircuit<F>`: the step function F as constraints (`ConstraintSystem` and `Lin` are a bellpepper style builder).
- `R1CSStepCircuit<F>` (`mzkp/step_r1cs.hpp`): a step circuit given as R1CS matrices and a witness callback (for Circom etc.).
- `PublicParams`: the shapes of the primary (bn254) circuit and the EC (Grumpkin) circuit, the Pedersen commitment keys and the digest.
- `RecursiveSNARK`: the IVC proof. `init`, `proveStep` (the first call only sets the number of steps to 1 as in microsoft/Nova), `verify`.
- `PublicParams` and `RecursiveSNARK` have `serialize(buf, maxBufSize)` / `getSerializedByteSize()` / `deserialize(buf, bufSize)` (`serialize` returns the written size if success else 0. `deserialize` returns true if success). A deserialized proof can be verified and continued.

## Compressed SNARK

A succinct zero-knowledge (ZK) proof made from a `RecursiveSNARK` (`mzkp/compressed.hpp`).

| class | bn254 side | setup of `PublicParams` | verifier |
|---|---|---|---|
| `CompressedSNARK` | Spartan + IPA | `pp.setup(step)` | O(\|F\|) |
| `CompressedSNARKKZG` | Spartan + HyperKZG | `pp.setupKZG(step, srs)` | O(\|F\|), pairings instead of an O(n) MSM |
| `CompressedSNARKPP` | preprocessing Spartan + HyperKZG | `pp.setupKZG(step, srs, true)` | O(log N) |

The Grumpkin side is always Spartan + IPA.

### `CompressedSNARK`

A proof by Spartan and IPA, as the CompressedSNARK of microsoft/Nova. The size is about 10.3 KiB for bn254 and 15.5 KiB for bn382 with a small step circuit. It does not depend on the number of steps and grows logarithmically with the size of the step circuit.

The functions are `CompressedSNARK::setup(pk, vk, pp)`, `cs.prove(pp, pk, snark)` and `cs.verify(zOut, vk, pp, numSteps, z0)`. The other classes have the same functions.

### `CompressedSNARKKZG`

It needs the powers of tau `KZGSRS` (`mzkp/kzg.hpp`): `loadPtau` loads a snarkjs `.ptau` file, and `setupInsecure` makes an insecure one for tests.

### `CompressedSNARKPP`

The preprocessing SNARK (MicroSpartan), as the ppsnark of microsoft/Nova. The R1CS matrices are committed in the setup and their evaluations are proved by a [LogUp](https://eprint.iacr.org/2022/1530) style memory check, so the verifier does not evaluate them, but the prover is slower. The SRS must have `pp.primaryKeySizeForPreprocessing()` points ($2^{18}$ for a small step circuit; call `pp.setup(step)` before it).

### `HyperKZGc1` / `HyperKZGc2`

`c1` / `c2` is the number of the commitments of the opening of HyperKZG (the two schemes of [Shplonk](https://eprint.iacr.org/2020/081)).

| | advantage | disadvantage |
|---|---|---|
| `HyperKZGc1` (default) | The prover is faster (one MSM fewer) and the proof is 32 bytes shorter. | The verifier computes three Miller loops and needs $\tau^2 H$ and $\tau^3 H$ in G2. |
| `HyperKZGc2` | The verifier computes two Miller loops and needs only $\tau H$ in G2. | The prover is slower and the proof is 32 bytes longer. |

The difference of the verification time is small.

- `CompressedSNARKKZG`, `CompressedSNARKPP`, `DirectSNARKKZG` and `DirectSNARKPP` use `HyperKZGc1`.
- `CompressedSNARKKZGc2`, `CompressedSNARKPPc2`, `DirectSNARKKZGc2` and `DirectSNARKPPc2` use `HyperKZGc2`.
- `convertKeys` converts the keys of one to those of the other.

## DirectSNARK

`mzkp/direct.hpp` proves one R1CS circuit directly, as the DirectSNARK of microsoft/Nova. The public inputs are allocated by `cs.allocInput` / `cs.allocInputLin` and the private witness by `cs.alloc` / `cs.allocLin`.

See [readme.md](readme.md#directsnark) for an example.

| class | commitment | setup of `DirectPublicParams` | verifier |
|---|---|---|---|
| `DirectSNARK` | Pedersen + IPA (no trusted setup) | `pp.setup(c)` | O(\|F\|) |
| `DirectSNARKKZG` | HyperKZG | `pp.setupKZG(c, srs)` | O(\|F\|) |
| `DirectSNARKPP` | HyperKZG, preprocessing | `pp.setupKZG(c, srs, true)` | O(log \|F\|) + 2 pairings |

The SRS must have `pp.keySize(preprocessing)` points (call `pp.setup(c)` before it). `DirectSNARKT<GrumpkinEngine>` works on the Grumpkin side (Pedersen + IPA only).

References:

- Spartan: [Setty, CRYPTO 2020](https://eprint.iacr.org/2019/550)
- The folding with a random relaxed pair for zero knowledge: NovaBlindFold, Section 7 of HyperNova [Kothapalli, Setty, CRYPTO 2024](https://eprint.iacr.org/2023/573). The public inputs of the random pair are zero in mzkp. The commitments of each step of `RecursiveSNARK` (the witness and the cross term) are blinded and the IVC hash of each step has a random element r_i as in microsoft/Nova, because the instances of the IVC proof are put into the compressed proof as they are (without r_i, the hash of the intermediate state z_1 is computed from the proof of two steps); only r_i of the latest step is in the proof, and two compressed proofs made from the same `RecursiveSNARK` share the instances and r_i.
- IPA: Bulletproofs [Bünz et al., IEEE S&P 2018](https://eprint.iacr.org/2017/1066)
- HyperKZG and the preprocessing version (MicroSpartan): MicroNova [Zhao, Setty, Cui, Zaverucha, IEEE S&P 2025](https://eprint.iacr.org/2024/2099). The folding of the polynomial is from Gemini [Bootle et al., EUROCRYPT 2022](https://eprint.iacr.org/2022/420), and the three points are opened by Shplonk [Boneh, Drake, Fisch, Gabizon 2020](https://eprint.iacr.org/2020/081).

### A circuit made outside (Circom)

A circuit made outside is given as an R1CS shape and a witness: `pp.setup(shape)` / `pp.setupKZG(shape, srs)` and `ds.prove(pp, pk, W, X)` (it returns false if `(W, X)` does not satisfy the shape).

`mzkp/circom.hpp` loads the files of Circom / snarkjs (bn254, or BLS12-381 of `circom --prime bls12381`; the field of the files must be `Fr` of the build).

```cpp
#include <mzkp/circom.hpp>

CircomR1CS r1cs;
r1cs.load("circuit.r1cs");
pp.setup(r1cs.shape);
r1cs.loadWitness(W, X, "witness.wtns");
```

The public signals of Circom (the outputs, then the public inputs) become `X`.

### Precomputation

A part of the proof does not depend on the witness, so it can be made in advance.

```cpp
DirectSNARK::Precomputed pre;
DirectSNARK::precompute(pre, pp);
// later
ds.prove(pp, pk, W, X, &pre); // or ds.prove(pp, pk, c, &X, &pre)
```

`pre` is used only once: `prove` clears it. `CompressedSNARK::precompute(pre, pp)` and `cs.prove(pp, pk, snark, &pre)` do the same.

### Serialization

`DirectPublicParams` and the proof have `serialize` / `deserialize`.

## HiddenInputSNARK

`mzkp/hidden.hpp` is DirectSNARK whose last k public inputs are hidden (commit-and-prove). The verifier gets their Pedersen commitment `commX` instead of their values.

The same `commX` can be used by another protocol, so it connects a circuit to a signature: e.g. the BBS signature shows that the issuer signed the committed date of birth ([`mzkp/bbs.hpp`](#mzkpbbshpp)), and HiddenInputSNARK shows that it is in a range.

The following example proves $\mathrm{lo} \le x \le \mathrm{hi}$ for the hidden x by `RangeCircuit` of `mzkp/hidden.hpp`, whose public inputs are (lo, hi, x).

```cpp
#include <mzkp/mzkp.hpp>
#include <mzkp/hidden.hpp>

const size_t bits = 32; // lo, hi, x < 2^bits (bits <= RangeCircuit::maxBits())
DirectPublicParams pp;
pp.setup(RangeCircuit(bits));
HiddenInputSNARK::ProverKey pk;
HiddenInputSNARK::VerifierKey vk;
HiddenInputSNARK::setup(pk, vk, pp);
CommitmentKey<mcl::G1> hk; // the key of commX
hk.setup("my application", 1); // k = 1

// the prover
mcl::Fr rX;
rX.setByCSPRNG(); // the blinding factor of commX
HiddenInputSNARK proof;
mcl::G1 commX;
proof.prove(pp, pk, hk, RangeCircuit(bits, lo, hi, x), rX, 0, &commX);

// the verifier
std::vector<mcl::Fr> Xpub; // the public inputs which are not hidden
if (!RangeCircuit::makeX(Xpub, bits, lo, hi)) return false; // bits is too large or lo, hi >= 2^bits
bool ok = proof.verify(vk, pp, hk, Xpub, commX);
```

- k is the size of `hk`. Nobody may know a linear relation among the generators of `hk` (`setup` derives them from a label).
- The verifier must derive `hk` by itself (or use a key it trusts) and must not accept `hk` from the prover. `verify` can't detect a malicious `hk`, with which a false statement can be proved.
- `rX` must be uniformly random.
- `RangeCircuit` compares integers only if `bits <= RangeCircuit::maxBits()` (the bit size of Fr minus 3) and lo, hi < 2^bits. `setup` and `prove` fail otherwise, and the verifier must make `Xpub` by `makeX`, which checks them. If lo > hi, then no x is accepted.
- `HiddenInputSNARKKZG` uses HyperKZG (`pp.setupKZG(c, srs)`). `hk` is still a Pedersen key.

## Groth16

`mzkp/groth16.hpp` is [Groth16](https://eprint.iacr.org/2016/260) compatible with snarkjs / rapidsnark for bn254 (bn128 of Circom) or BLS12-381 (bls12381), the curve of the build. See [C API](#groth16-c-api) for `mzkp/groth16.h`.

See [readme.md](readme.md#groth16) for an example of the prover and the verifier.

- `proof.prove(pk, z)` does not check that the wires z satisfy the R1CS. The proof is not valid if they do not.
- `prove` trusts the proving key: the zero knowledge of Groth16 assumes honest keys. If the keys are made by the verifier, then verify the proof by the verifying key of the same keys before sending it (`mzkpGroth16Verify` in the C API). A proof made with a broken proving key can disclose the wires, but it is not accepted by `verify`. If the verification fails, then do not send the proof and do not retry with another witness.
- The public signals are z[1], ..., z[numPublic] (the public outputs and then the public inputs of Circom).
- `setJson` / `getJson` of `VerifyingKey` and `Proof`, and `setPublicJson` / `getPublicJson` are for verification_key.json, proof.json and public.json of snarkjs. The set functions take `std::string_view`.
- `serialize` / `deserialize` of `VerifyingKey` and `Proof` are the compact binary form of mzkp.
- The namespace `groth16::ark` is the form of [arkworks](https://github.com/arkworks-rs/groth16) (ark-groth16 with ark-serialize 0.5): `ark::serialize(buf, maxBufSize, x, compressed)` / `ark::deserialize(x, buf, bufSize, compressed)` for `x` of `VerifyingKey` (`ark_groth16::VerifyingKey`) or `Proof` (`ark_groth16::Proof`), and `ark::serializePublic` / `ark::deserializePublic` for `Vec<Fr>` of the public inputs. `compressed` is true for `serialize_compressed` (default) and false for `serialize_uncompressed`. A proof of mzkp is verified by arkworks and a proof of arkworks by mzkp. The proving key of arkworks is not supported.
- `proof.getSolidityCalldata(X)` (bn254 only) is the arguments of `verifyProof` of the Solidity verifier of snarkjs for the public signals `X`: the same text as `snarkjs zkey export soliditycalldata`.

```cpp
// verify a proof of arkworks
groth16::VerifyingKey vk;
groth16::Proof proof;
std::vector<mcl::Fr> X;
groth16::ark::deserialize(vk, vkBuf, vkSize); // vk.serialize_compressed(&mut vkBuf) of arkworks
groth16::ark::deserialize(proof, proofBuf, proofSize);
groth16::ark::deserializePublic(X, publicBuf, publicSize); // the bytes of Vec<Fr>
bool ok = vk.verify(proof, X);
```

The setup with a random trapdoor (for tests and benchmarks, see `groth16::Toxic`: there is no MPC ceremony):

```cpp
CircomR1CS r1cs;
r1cs.load("circuit.r1cs");
groth16::ProvingKey pk;
groth16::VerifyingKey vk;
groth16::setup(pk, vk, r1cs.shape);
groth16::saveZkey("circuit.zkey", pk, vk); // for snarkjs / rapidsnark
```

## Lookup and CNN arguments

These arguments prove a lookup or the inference of a neural network directly by the sum-check, without an R1CS circuit of it.

| class | header | statement | ZK |
|---|---|---|---|
| `LookupArgumentT` | `mzkp/spartan/logup.hpp` | all the rows of the committed columns are in a public table | no |
| `CNNArgumentT` | `mzkp/spartan/cnn.hpp` | output = model(input) for the committed weights and the public input and output | no |
| `ZKCNNArgumentT` | `mzkp/spartan/zkcnn.hpp` | the same as `CNNArgumentT` | yes (the weights and the hidden layers are hidden) |

The template parameters are the engine and the evaluation argument: `<BnEngine>` uses IPA and `<BnEngine, HyperKZG<BnEngine>>` (`mzkp/spartan/hyperkzg.hpp`) uses HyperKZG with a key made by `CommitmentKey::setupFromSRS`.

### `LookupArgumentT`

[LogUp](https://eprint.iacr.org/2022/1530) with the fractional sum-check by [GKR](https://eprint.iacr.org/2023/1284). The following example proves that all the elements of w are in the table { 0, ..., 255 }.

```cpp
#include <mzkp/mzkp.hpp>
#include <mzkp/spartan/logup.hpp>

typedef LookupArgumentT<BnEngine> Lookup;
Lookup::Cols t(1), w(1); // one column
for (int i = 0; i < 256; i++) t[0].push_back(i);
for (int i = 0; i < 1000; i++) w[0].push_back(i % 256);

CommitmentKey<mcl::G1> ck;
ck.setup("my application", 1024); // >= the numbers of the rows of w and t rounded up to a power of two
Lookup::ProverKey pk;
Lookup::VerifierKey vk;
Lookup::setup(pk, vk, ck);

std::vector<mcl::G1> commW(1); // the commitment of each column of w
Lookup::commit(commW[0], ck, w[0]);
Lookup::Proof proof;
Lookup::prove(proof, ck, pk, commW, w, t);
bool ok = Lookup::verify(proof, vk, ck, commW, w[0].size(), t);
```

### `CNNArgumentT` / `ZKCNNArgumentT`

A model is a chain of the following layers on the integers of `bits` bits (the range is $[-2^{\mathrm{bits}-1}, 2^{\mathrm{bits}-1})$).

- `addConv(numOut, kh, kw, shift, relu)`: the convolution (stride 1, no padding)
- `addPool()`: the 2 x 2 max pooling
- `addDense(numOut, shift, relu)`: the fully connected layer

The output of `addConv` and `addDense` is $q = \lfloor z / 2^{\mathrm{shift}} \rfloor$ for the weighted sum $z$ with the bias, and $\max(q, 0)$ if `relu`.

```cpp
#include <mzkp/mzkp.hpp>
#include <mzkp/spartan/zkcnn.hpp>

typedef ZKCNNArgumentT<BnEngine> CNN; // or CNNArgumentT<BnEngine>
CNNModel<mcl::Fr> model;
model.setInput(1, 8, 8, 12); // channels, height, width, bits
model.addConv(2, 3, 3, 8, true); // 2 x 6 x 6
model.addPool(); // 2 x 3 x 3
model.addDense(4, 8, false);
model.finalize();
CNNWeights weights; // weights.W[l] and weights.bias[l] of the layer l (empty for the pooling)
weights.W = { conv, {}, dense }; // numOut x channels x kh x kw and numOut x numIn
weights.bias = { convBias, {}, denseBias }; // numOut

CommitmentKey<mcl::G1> ck;
ck.setup("my application", model.keySize());
CNN::ProverKey pk;
CNN::VerifierKey vk;
CNN::setup(pk, vk, ck);
CNN::ProverModel pm;
CNN::setupModel(pm, ck, model, weights); // commit the weights
const mcl::G1 commModel = pm.comm; // given to the verifier

// input and output are std::vector<int64_t>
CNN::Proof proof;
CNN::prove(proof, output, ck, pk, model, pm, input);
bool ok = CNN::verify(proof, vk, ck, model, commModel, input, output);
```

- `prove` returns false if a value of a layer is out of the range of `bits`.
- The commitment of the model must be made by a party the verifier trusts, because `verify` does not check that the committed weights are small integers and fit the sizes of the layers.

## Gadgets

| header | gadget | constraints |
|---|---|---|
| `mzkp/sha256.hpp` | SHA-256 | about 26K per block |
| `mzkp/pbkdf2.hpp` | one iteration of PBKDF2-HMAC-SHA256 (a step circuit) | about 54K |
| `mzkp/chacha20.hpp` | ChaCha20 | about 21K per 64 bytes |
| `mzkp/bignum.hpp` | multi-precision integers | about 5.3K per multiplication of 2048 bits (about 95K for the verification of RSA-2048) |
| `mzkp/poly1305.hpp` | Poly1305 | 315 per block of 16 bytes |
| `mzkp/chacha20poly1305.hpp` | ChaCha20-Poly1305 | about 416K for 1 KiB |
| `mzkp/aes.hpp` | AES-128 / 192 / 256, CTR | about 14K per block of AES-128 |

### `mzkp/sha256.hpp`

`Sha256Gadget<F>` and `Sha256PreimageCircuit`, the circuit of "I know m such that h = SHA-256(m)" (the length of m is public).

`bin/sha256.exe prove -m abc [-kzg [-c2]]` writes a proof and `bin/sha256.exe verify -d <h in hex> -len 3` verifies it without m (`sample/sha256.cpp`).

### `mzkp/pbkdf2.hpp`

The proof of PBKDF2-HMAC-SHA256 of a secret password consists of two parts, which share a commitment:

- `Pbkdf2Sha256StepCircuit` (IVC, one iteration per step): "I know the HMAC states of a password whose PBKDF2 with the salt and c iterations is DK".
- `Pbkdf2Sha256KeyCircuit` (DirectSNARK): "I know the key block of HMAC (the password padded with zeros) whose states are committed".

The verifier must verify both proofs with the same commitment: the proof of the steps alone shows only the knowledge of the HMAC states, not that of the password.

The salt is at most 51 bytes and the DK is one block (32 bytes).

Use a `Secret` for only one proof (`Secret::init` takes a new random mask and blind). The last HMAC output U_c in the public state is hidden only by the mask, so two proofs made from the same `Secret` (another salt, another block or another number of iterations) share the mask and disclose the difference of their U_c. They also share the commitment, so they are linkable. In particular:

- The proofs of c and c + 1 iterations with the same salt disclose U_c and U_{c+1} = HMAC(P, U_c) (U_{c+1} is the xor of the two DKs). Then a candidate of the password is tested by one HMAC instead of c iterations, that is, the cost of the dictionary attack does not depend on c any more.
- For c = 1, the mask hides nothing (DK = U_1): it is computed from the public values, and it gives U_c of the other proofs made from the same `Secret`.

`bin/pbkdf2.exe prove -p password -s salt -c 1000 [-kzg]` writes the two proofs (about 16.6 KiB, or 18.6 KiB with `-kzg`) and `bin/pbkdf2.exe verify -dk <DK in hex> -s salt -c 1000 [-kzg]` verifies them (`sample/pbkdf2.cpp`).

### `mzkp/chacha20.hpp`

`ChaCha20Gadget` (RFC 8439: `block`, `xorKeyStream`) and the native `chacha20Block` / `chacha20Xor`.

### `mzkp/bignum.hpp`

`BigNumGadget`, multi-precision integers in a circuit for a modulus which is not that of the field (`mulMod`, `assertMulMod`, `assertPowMod`, `assertLess`, `add`), and `BigUint`, an unsigned integer of any size for the witness. See `test/bignum_test.cpp` for the verification of an RSA signature.

### `mzkp/poly1305.hpp`

`Poly1305Gadget` (`setR`, `update`, `final`; `toElem` / `fromElem` for a state of the IVC) and the native `poly1305`.

### `mzkp/chacha20poly1305.hpp`

`ChaCha20Poly1305Gadget`, the AEAD of RFC 8439 (`encrypt`, or its parts `polyKey`, `xorStream`, `updatePad`, `updateLen`, `tag`), and the native `chacha20Poly1305Encrypt` / `chacha20Poly1305Decrypt`. They return false for a message of more than $(2^{32} - 1) \cdot 64$ bytes (the limit of the RFC).

### `mzkp/aes.hpp`

`AesGadget`, AES-128 / 192 / 256 (FIPS 197) and the CTR mode (`keyExpand`, `encryptBlock`, `ctrXor`), and the native `aesKeyExpand` / `aesEncryptBlock` / `aesCtr`.

### `mzkp/bbs.hpp`

The blind issuance and the selective disclosure of the BBS signature (draft-irtf-cfrg-bbs-signatures, the ciphersuite BLS12-381-SHA-256), a thin layer on `mcl/bbs.h`. It is not a circuit and is only for [BLS12-381](#bls12-381).

```cpp
#include <mzkp/mzkp.hpp>
#include <mzkp/bbs.hpp>

bbs::Params params;
params.setup(L); // the number of the messages
bbs::SecretKey sec; // of the issuer
bbs::PublicKey pub;
sec.init();
sec.getPublicKey(pub, params);

// the holder commits the messages m[0], ..., m[L-1] with a random s
mcl::G1 C;
params.commit(C, m, L, s);
// the issuer signs C without knowing m
bbs::Signature sig;
sig.blindSign(params, sec, pub, C);
// the holder verifies the signature
sig.verify(params, pub, m, L, s);

// the holder discloses only m[disc[i]]
bbs::Proof proof;
proof.prove(params, pub, sig, m, L, s, disc, discN, nonce, nonceSize);
// the verifier, who gave the nonce
bool ok = proof.verify(params, pub, discMsg, disc, discN, nonce, nonceSize);
```

- The issuer must verify that the holder knows the opening of C before `blindSign` (e.g. by [`HiddenInputSNARK`](#hiddeninputsnark)).
- The messages of BBS are the scalars (m[0], ..., m[L-1], s). s is the blinding factor of the holder and is never disclosed. The header is empty and the nonce is the presentation header.
- `Proof::data` made by `prove` is a proof of the draft.
- `proveWithCommitment` also makes a commitment of some hidden messages, which is given to `HiddenInputSNARK` to prove a statement on them (e.g. the range of the date of birth). This proof is an extension of mcl (`bbsProofGenCom`), not of the draft.
- The blinding factor `t` of `proveWithCommitment` must be uniformly random and new for each proof (`t.setByCSPRNG()`). The commitment is determined by the committed messages and `t`, so two proofs with the same `t` are linkable and disclose the difference of the committed messages, and a zero or known `t` lets anyone test the candidates of the messages. The same `t` is used only for the proof of `HiddenInputSNARK` on this commitment (as `rX`).

## Multithreading

The number of threads is the hardware concurrency, the environment variable `MZKP_NUM_THREADS`, or `setNumThreads(n)`. The results do not depend on the number of threads.

mzkp and the MSM of mcl share the thread pool of mcl.

If the number of threads is more than 16, `prove` and `verify` of `DirectSNARK*` and `HiddenInputSNARK*` use fewer threads for a small circuit, because waking many cores costs more than it gains. Define the macro `MZKP_PAR_MIN_CONS` as 0 to disable it. `ThreadLimit` of `mzkp/parallel.hpp` is a guard which lowers the number of threads in its scope.

## C API

`include/mzkp/mzkp.h` (`lib/libmzkp256.a` or `lib/libmzkp384.a`). See `test/mzkp_c_test.cpp`.

- `mzkpInit`
- `mzkpSetNumThreads(n)` (0: the default), `mzkpFreeBuffers()`: they are in `include/mzkp/common.h`, which `mzkp.h` and `groth16.h` include, and are available in every library
- `mzkpStepCircuitCreate` (from `mzkpStepCircuitR1CS`: matrices and a witness callback)
- `mzkpPublicParamsCreate`, `mzkpRecursiveSNARKCreate`, `mzkpProveStep`, `mzkpVerify`
- `mzkpPublicParams{Serialize,Deserialize}` / `mzkpRecursiveSNARK{Serialize,Deserialize}`
- `mzkpCompressedSNARK{Prove,Verify,Serialize,Deserialize}`
- `mzkpPublicParamsCreateKZG(circuit, ptauFile)`: HyperKZG public parameters (`ptauFile = NULL` gives an insecure test SRS)
- `mzkpPublicParamsCreateKZGEx(circuit, ptauFile, preprocessing)`: the preprocessing SNARK
- `mzkpPublicParamsSetKZGOpening(pp, 2)`: use [HyperKZGc2](#hyperkzgc1--hyperkzgc2) instead of HyperKZGc1. The prover and the verifier must choose the same one.

### Groth16 (C API)

`include/mzkp/groth16.h` (`lib/libmzkp256.a` or `lib/libmzkp384_256.a`) is the C API of Groth16 of `mzkp/groth16.hpp`: the prover and the verifier for the files of snarkjs / rapidsnark. See `test/groth16_c_test.cpp`.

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

- `int mzkpGroth16Init(int compiledTimeVar)`: initialize the library. Give `MCLBN_COMPILED_TIME_VAR`. It returns 1 if success. It is compatible with Ethereum for BLS12-381. In the build of the 2-cycle the IVC of `mzkp/mzkp.h` can also be used after it. It is not thread safe: do not call it while other functions are running.

- `mzkpSetNumThreads(n)` and `mzkpFreeBuffers()` of `mzkp/common.h` can be used (see [C API](#c-api)).

#### Keys

`mzkpGroth16Pk` (the proving key) and `mzkpGroth16Vk` (the verifying key) are opaque handles. They are made by the Load / Create / Deserialize / Setup functions and destroyed by `mzkpGroth16DestroyPk` / `mzkpGroth16DestroyVk` (NULL is ignored).

- `mzkpGroth16LoadPkFromZkey(path)`, `mzkpGroth16LoadPkFromZkeyBuf(buf, bufSize)`: the proving key of a `.zkey` file of snarkjs (version 1, groth16). The second one reads the data of the file in a buffer. They return NULL if the file can not be read, is not a `.zkey` of the curve of the build or has an invalid point.
- `mzkpGroth16GetPkNumWires(pk)`: the number of the wires including the wire 0 (the constant 1), which is the size of `z` of `mzkpGroth16Prove`.
- `mzkpGroth16GetPkNumPublicSignals(pk)`, `mzkpGroth16GetVkNumPublicSignals(vk)`: the number of the public signals (the wires 1 .. numPublic), which is the size of `X` of `mzkpGroth16Verify`.
- `mzkpGroth16GetPkDomainSize(pk)`: a power of two.
- `mzkpGroth16LoadVkFromZkey(path)`, `mzkpGroth16LoadVkFromZkeyBuf(buf, bufSize)`: the verifying key of a `.zkey` file. They return NULL if error.
- `mzkpGroth16CreateVkFromJson(str, size)`: the verifying key of the text `str[0 .. size)` of verification_key.json of snarkjs (`snarkjs zkey export verificationkey`). It returns NULL if the text is not such a file of the curve of the build or a point is not valid.
- `mzkpGroth16GetVkJson(buf, maxBufSize, vk)`: write the same text as snarkjs. See the rule of `mzkpGroth16GetProofJson`.
- `mzkpGroth16GetVkSerializedByteSize(vk)`, `mzkpGroth16SerializeVk(buf, maxBufSize, vk)`, `mzkpGroth16DeserializeVk(buf, bufSize)`: the compact binary form of mzkp, which is not a format of snarkjs. Serialize returns the written size if success else 0. Deserialize returns NULL if the data is broken.

#### Setup

- `int mzkpGroth16SetupFromR1cs(mzkpGroth16Pk **pk, mzkpGroth16Vk **vk, const char *path)`, `mzkpGroth16SetupFromR1csBuf(pk, vk, buf, bufSize)`: make the keys from a `.r1cs` file of Circom (version 1) with a random trapdoor, which is thrown away. This is for tests and benchmarks (there is no MPC ceremony) or a verifier who makes the keys for itself. They return 1 if success, then `*pk` and `*vk` are the new keys (destroy them by the Destroy functions). They return 0 if the file is not a `.r1cs` of the scalar field of the build or it is broken (`*pk` and `*vk` are not changed).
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

- `mzkpGroth16GetProofSerializedByteSize()`, `mzkpGroth16SerializeProof(buf, maxBufSize, proof)`, `mzkpGroth16DeserializeProof(proof, buf, bufSize)`: A, B, C by the serialization of mcl, 128 bytes for bn254 and 192 bytes for BLS12-381. Serialize returns the written size if success else 0. Deserialize returns 1 if success else 0 (the points are valid and not zero if it succeeds).
- `mzkpGroth16GetProofJson(buf, maxBufSize, proof)`: proof.json of snarkjs / rapidsnark. It writes the text with the terminating NUL and returns its length (without the NUL). It returns 0 if `maxBufSize` <= the length. If `buf` is NULL, it only returns the length. `mzkpGroth16GetVkJson` and `mzkpGroth16GetPublicJson` follow the same rule.
- `mzkpGroth16SetProofJson(proof, str, size)`: it returns 1 if success, 0 if `str[0 .. size)` is not the form of proof.json or a point is not valid.
- `mzkpGroth16GetPublicJson(buf, maxBufSize, X, n)`, `mzkpGroth16SetPublicJson(X, n, str, size)`: public.json of snarkjs, an array of the decimal strings of the public signals such as `["35", "5"]`. Set reads the n values to `X` and returns 1 if success, 0 if the text is not such an array of n values.
- `mzkpGroth16GetSolidityCalldata(buf, maxBufSize, proof, X, n)`: the arguments of `verifyProof` of the Solidity verifier of snarkjs (the same text as `snarkjs zkey export soliditycalldata`). It follows the rule of `mzkpGroth16GetProofJson`. bn254 only: it always returns 0 for BLS12-381.

#### arkworks

The form of ark-groth16 with ark-serialize 0.5. `compressed` is 1 for `serialize_compressed` and 0 for `serialize_uncompressed`. The serialize functions return the written size if success else 0, and only the size if `buf` is NULL.

- `mzkpGroth16SerializeProofArk(buf, maxBufSize, proof, compressed)`, `mzkpGroth16DeserializeProofArk(proof, buf, bufSize, compressed)`: `ark_groth16::Proof`, 128 / 256 bytes (compressed / uncompressed) for bn254 and 192 / 384 bytes for BLS12-381. Deserialize returns 1 if success else 0 (the proof is not changed).
- `mzkpGroth16SerializeVkArk(buf, maxBufSize, vk, compressed)`, `mzkpGroth16DeserializeVkArk(buf, bufSize, compressed)`: `ark_groth16::VerifyingKey`. Deserialize returns NULL if the data is broken.
- `mzkpGroth16SerializePublicArk(buf, maxBufSize, X, n)`, `mzkpGroth16DeserializePublicArk(X, n, buf, bufSize)`: `Vec<Fr>` of the public inputs (8 + 32 n bytes, the same for the two modes). Deserialize returns 1 if the data has n values.

## Samples

`make sample` builds them in `bin/` (`bin384/` etc. for the other configurations).

### hashchain

`sample/hashchain.cpp` proves a hash chain $z_{i+1} = \mathrm{Poseidon}^k(z_i)$ by the IVC and verifies it in a time independent of the number of steps.

See [readme.md](readme.md#demo) for the commands. `prove` writes the IVC proof (`proof.bin`, not ZK because it contains the witnesses) and the compressed ZK proof (`proof.bin.z`), and `verify` checks both.

- `-kzg` (an insecure fixed SRS) or `-ptau file.ptau` (a snarkjs powers of tau file) switches the bn254 side to HyperKZG.
- `-pp` (with one of them) switches to the preprocessing SNARK.
- `-c2` (with `-kzg` or `-ptau`) uses HyperKZGc2 (the opening by two commitments instead of one).

### Others

- `sample/sha256.cpp`: see [`mzkp/sha256.hpp`](#mzkpsha256hpp).
- `sample/pbkdf2.cpp`: see [`mzkp/pbkdf2.hpp`](#mzkppbkdf2hpp).
- `sample/gen_ptau.cpp`: writes an INSECURE `.ptau` file for the curves without a ceremony.

## Timing

bn254, 1 thread / all the cores. See [bench.md](bench.md) for the comparison with other implementations.

- Xeon: Xeon w9-3495X, 56 threads
- M4 Pro: Apple M4 Pro, 14 threads

A hash chain of 143K constraints per step (`bin/hashchain.exe prove -n 10 -k 290 [-kzg]`). The verification of `proveStep` is that of the IVC proof.

| | prove, Xeon | prove, M4 Pro | verify, Xeon | verify, M4 Pro | proof |
|---|--:|--:|--:|--:|--:|
| `proveStep` | 418 / 61.3 ms | 457 / 83.7 ms | 597 / 45.8 ms | 666 / 94.8 ms | - |
| `CompressedSNARK` | 3.77 s / 245 ms | 3.63 s / 466 ms | 404 / 47.5 ms | 427 / 58.6 ms | 11.2 KiB |
| `CompressedSNARKKZG` | 1.48 s / 159 ms | 1.58 s / 240 ms | 83.6 / 17.9 ms | 59.3 / 11.5 ms | 12.3 KiB |

A Circom circuit of 128K constraints.

| | prove, Xeon | prove, M4 Pro | verify, Xeon | verify, M4 Pro | proof |
|---|--:|--:|--:|--:|--:|
| `DirectSNARK` | 2.21 s / 135 ms | 2.16 s / 289 ms | 185 / 19.8 ms | 211 / 31.3 ms | 5.8 KiB |
| `DirectSNARKKZG` | 1.08 s / 84.2 ms | 1.25 s / 180 ms | 28.9 / 3.48 ms | 20.9 / 3.62 ms | 6.8 KiB |
| `DirectSNARKPP` | 19.52 / 1.40 s | 17.42 / 2.29 s | 1.06 / 1.01 ms | 0.73 / 0.78 ms | 7.5 KiB |
| Groth16 | 903 / 45.6 ms | 1.06 s / 137 ms | 0.60 / 0.60 ms | 0.40 / 0.43 ms | 128 bytes |

The inference of a CNN for CIFAR-10 of 62K parameters (two convolutions, two max poolings and three fully connected layers) with HyperKZG.

| | prove, Xeon | prove, M4 Pro | verify, Xeon | verify, M4 Pro | proof |
|---|--:|--:|--:|--:|--:|
| `ZKCNNArgumentT` | 616 / 113 ms | 699 / 126 ms | 8.12 / 9.31 ms | 6.37 / 5.34 ms | 22.4 KiB |
| `CNNArgumentT` (not ZK) | 321 / 60.6 ms | 334 / 65.1 ms | 1.82 / 2.23 ms | 1.33 / 1.37 ms | 38.2 KiB |
