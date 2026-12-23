[![Build Status](https://github.com/herumi/mzkp/actions/workflows/test.yml/badge.svg)](https://github.com/herumi/mzkp/actions/workflows/test.yml)

# mzkp v0.91

mzkp is a C++17 library of zero-knowledge (ZK) proofs built on [mcl](https://github.com/herumi/mcl).

- Groth16: the prover and the verifier compatible with [snarkjs](https://github.com/iden3/snarkjs) / [rapidsnark](https://github.com/iden3/rapidsnark) (`.zkey`, `.wtns`, proof.json, verification_key.json) on bn254 or BLS12-381. The proofs and the verifying keys are also exchanged with [arkworks](https://github.com/arkworks-rs/groth16) (ark-groth16), and a proof is written as the calldata of the Solidity verifier of snarkjs.
- IVC: Nova (folding scheme, [Kothapalli, Setty, Tzialla 2021](https://eprint.iacr.org/2021/370)) with [CycleFold](https://eprint.iacr.org/2023/1192) on the bn254 / Grumpkin cycle (or the bn382 / Grumpkin382 cycle), and its compressed ZK proof.
- Rust binding: [mzkp-rust](https://github.com/herumi/mzkp-rust) (the crate [mzkp](https://crates.io/crates/mzkp)) for Groth16 and the IVC.
- DirectSNARK: a zkSNARK of one R1CS circuit (Spartan, [Setty 2019](https://eprint.iacr.org/2019/550), with IPA or HyperKZG) on bn254, bn382 or BLS12-381.
- Lookup and CNN: a lookup argument ([LogUp](https://eprint.iacr.org/2022/1530) with GKR) and a ZK argument for the inference of a quantized CNN, without an R1CS circuit of it. See [Lookup and CNN arguments](api.md#lookup-and-cnn-arguments).
- Gadgets: Poseidon, SHA-256, PBKDF2, ChaCha20-Poly1305, AES, multi-precision integers, and a loader of Circom / snarkjs files.

## Benchmark

See [bench.md](bench.md) for the comparison with microsoft/Nova, gnark and rapidsnark.

## Notes

bn254 is the curve also called alt_bn128 (`MCL_BN_SNARK1` of mcl), not `MCL_BN254`.

Grumpkin382 is the partner curve of bn382 ($y^2 = x^3 + 2$ over the scalar field of bn382). We found this curve and named it. See [The bn382 / Grumpkin382 cycle](api.md#the-bn382--grumpkin382-cycle) for the parameters.

The API follows [microsoft/Nova](https://github.com/microsoft/Nova) (StepCircuit / PublicParams / RecursiveSNARK / CompressedSNARK), but the Poseidon parameters and the circuits are not compatible with it.

This library is experimental and has not yet been reviewed by a third party. The API is not fixed yet and may change without backward compatibility.

The prover is not constant-time: its running time and memory accesses depend on the secret values (the witness). Do not use it where an attacker can observe them.

## Build

```
git clone --recursive https://github.com/herumi/mzkp
cd mzkp
make -j
make test
```

The default is the bn254 / Grumpkin cycle. Link only `lib/libmzkp256.a`, which also contains mcl. Compile your C++ code with `-DMCL_FP_BIT=256 -DMCL_USE_GRUMPKIN=1`, the same options as the library. See [Build configurations](api.md#build-configurations) for the other curves.

## Demo

`sample/hashchain.cpp` proves a hash chain $z_{i+1} = \mathrm{Poseidon}^k(z_i)$ by the IVC and verifies it in a time independent of the number of steps.

```
make sample
bin/hashchain.exe prove  -n 1000 -k 100 -x 123 -o proof.bin   # 1000 steps, 100 hashes per step
bin/hashchain.exe verify -n 1000 -k 100 -x 123 -o proof.bin
```

See [Samples](api.md#samples) for the options and the other samples, and [Timing](api.md#timing) for the performance.

## Groth16

`mzkp/groth16.hpp` reads the files of Circom / snarkjs and makes a proof which snarkjs and rapidsnark verify (and verifies theirs). The curve is that of the build: bn254 (bn128 of Circom), or BLS12-381 with `MCL_USE_GRUMPKIN=0 MCL_FP_BIT=384 MCL_FR_BIT=256`.

```cpp
#include <mzkp/mzkp.hpp>
#include <mzkp/groth16.hpp>
using namespace mzkp;

init(); // mzkp::init(): call it once at first
// the prover
groth16::ProvingKey pk;
pk.loadZkey("circuit.zkey");
std::vector<mcl::Fr> z;
groth16::loadWitness(z, "witness.wtns");
groth16::Proof proof;
proof.prove(pk, z);
std::string proofJson = proof.getJson(); // proof.json of snarkjs
std::string publicJson = groth16::getPublicJson(z.data() + 1, pk.numPublic); // public.json

// the verifier
groth16::VerifyingKey vk;
vk.setJson(vkJson); // the text of verification_key.json, or vk.loadZkey("circuit.zkey")
std::vector<mcl::Fr> X;
groth16::setPublicJson(X, publicJson);
bool ok = vk.verify(proof, X);
```

`groth16::setup` makes the keys from an R1CS with a random trapdoor (for tests and benchmarks: there is no MPC ceremony) and `groth16::saveZkey` writes them as a `.zkey` file. See [Groth16](api.md#groth16) and the [C API](api.md#groth16-c-api).

## IVC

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

init(); // mzkp::init(): call it once at first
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

`RecursiveSNARK` is not ZK and its size is proportional to the circuit. `CompressedSNARK` makes a succinct ZK proof from it. See [IVC](api.md#ivc) and [Compressed SNARK](api.md#compressed-snark).

## DirectSNARK

A zkSNARK of one circuit, without IVC.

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

`DirectSNARK` uses Pedersen + IPA (no trusted setup). `DirectSNARKKZG` (HyperKZG) and `DirectSNARKPP` (preprocessing) need an SRS. See [DirectSNARK](api.md#directsnark) and [Gadgets](api.md#gadgets).

## API

See [api.md](api.md) for the details.

## Files

- `include/mzkp/mzkp.hpp`: includes the IVC and DirectSNARK
- `include/mzkp/init.hpp`: `mzkp::init()`, the initialization (every header of mzkp includes it)
- `include/mzkp/mzkp.h`: the [C API](api.md#c-api) of the IVC
- `include/mzkp/common.h`: the C API common to all the libraries (the number of threads, the kept buffers). `mzkp.h` and `groth16.h` include it
- `include/mzkp/groth16.hpp`, `include/mzkp/groth16.h`: [Groth16](api.md#groth16) and its [C API](api.md#groth16-c-api)
- `include/mzkp/binfile.hpp`: the binary files of iden3 / snarkjs (`.r1cs`, `.wtns`, `.zkey`, `.ptau`)
- `include/mzkp/config.hpp`: the constants which depend on the curve
- `include/mzkp/r1cs.hpp`: (relaxed) R1CS, Pedersen commitment, the engines of the cycle
- `include/mzkp/poseidon.hpp`: Poseidon (the parameters `poseidon_param.hpp` are generated by `misc/gen_poseidon.py`)
- `include/mzkp/cs.hpp`: the constraint system builder and basic gadgets
- `include/mzkp/nifs.hpp`: the folding scheme and the random oracle
- `include/mzkp/gadget.hpp`: the gadgets of the verifier circuit (Poseidon, points, limbs, instances)
- `include/mzkp/nova.hpp`: the primary circuit, the EC circuit of CycleFold, `PublicParams`, `RecursiveSNARK`
- `include/mzkp/compressed.hpp`: the compressed SNARK
- `include/mzkp/direct.hpp`: DirectSNARK
- `include/mzkp/spartan/`, `include/mzkp/transcript.hpp`, `include/mzkp/kzg.hpp`: Spartan for relaxed R1CS with and without preprocessing (Fiat-Shamir transcript, multilinear polynomials, sum-check, IPA, HyperKZG, the KZG SRS)
- `include/mzkp/parallel.hpp`: parallelFor of the prover
- `include/mzkp/{sha256,pbkdf2,chacha20,poly1305,chacha20poly1305,aes,bignum,circom}.hpp`: the [gadgets](api.md#gadgets)

## History

- 2026/12/23 v0.91 bump mcl to v4.50
- 2026/12/22 v0.90 first version

## License

modified new BSD License ([LICENSE](LICENSE))
http://opensource.org/licenses/BSD-3-Clause

## Author

MITSUNARI Shigeo(herumi@nifty.com)

## Sponsors welcome
[GitHub Sponsor](https://github.com/sponsors/herumi)

