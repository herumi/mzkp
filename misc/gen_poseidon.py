#!/usr/bin/env python3
"""
generate include/mnova/poseidon_param.hpp : the parameters of Poseidon over the two fields of the BN254 / Grumpkin cycle (MNOVA_CURVE = 1),
of the BN382 / Grumpkin382 cycle (MNOVA_CURVE = 2) and of BLS12-381 (MNOVA_CURVE = 3, the scalar field r of 255 bits and the base field p of 381 bits)

Poseidon (Grassi et al., USENIX Security 2021) with the x^5 S-box.
- width T = 9 (rate 8, capacity 1), R_F = 8 full rounds, R_P = 63 partial rounds
  (the round numbers of circomlib for t = 9, 254-bit prime, 128-bit security)
  The same numbers are used for the 255-bit, 381-bit and 382-bit primes : the bounds of the paper for the security level M depend on the prime
  only through min(M, log2(p)) and min(M / (t + 1), log2(p) / 2), so a larger prime does not need more rounds if M <= 254.
  x^5 must be a permutation (gcd(5, p - 1) = 1), which is checked here.
- round constants : SHA-256 (SHA-512 for the primes of more than 256 bits) of ("mnova.poseidon.rc", field name, T, index, counter) masked to the bit size of the prime with rejection sampling.
  They are not those of the Grain LFSR of the reference implementation (mnova does not aim at the compatibility with microsoft/Nova or circomlib).
- MDS matrix : Cauchy matrix M[i][j] = 1 / (x_i + y_j), x_i = i, y_j = T + j (the same construction as the reference implementation)

The permutation (also implemented in C++ by Poseidon<F, Param>::permute in include/mnova/poseidon.hpp) :
  for r in 0 .. R_F + R_P - 1 :
    s[i] += rc[r * T + i] for all i
    s[i] = s[i]^5 for all i if r < R_F / 2 or r >= R_F / 2 + R_P (full round) else s[0] = s[0]^5 (partial round)
    s = M s
The sponge (hash of n elements) :
  s = (n, 0, ..., 0) (the length is the domain separator in the capacity element)
  for each chunk of RATE elements (the last chunk is padded with zeros) : s[1 + i] += in[i], permute
  output s[1]

usage : python3 misc/gen_poseidon.py > include/mnova/poseidon_param.hpp
"""
import hashlib
import sys

from math import gcd

def bn_param(z):
	p = 36 * z**4 + 36 * z**3 + 24 * z**2 + 6 * z + 1
	r = 36 * z**4 + 36 * z**3 + 18 * z**2 + 6 * z + 1
	return p, r

p_BN254, r_BN254 = bn_param(4965661367192848881)
assert r_BN254 == 21888242871839275222246405745257275088548364400416034343698204186575808495617
assert p_BN254 == 21888242871839275222246405745257275088696311157297823662689037894645226208583
p_BN382, r_BN382 = bn_param(-(2**94 + 2**76 + 2**72 + 1))
assert p_BN382.bit_length() == 382 and r_BN382.bit_length() == 382

def bls12_param(z):
	r = z**4 - z**2 + 1
	p = (z - 1)**2 * r // 3 + z
	return p, r

p_BLS12_381, r_BLS12_381 = bls12_param(-0xd201000000010000)
assert r_BLS12_381 == 0x73eda753299d7d483339d80809a1d80553bda402fffe5bfeffffffff00000001
assert p_BLS12_381 == 0x1a0111ea397fe69a4b1ba7b6434bacd764774b84f38512bf6730d2a0f6b0f6241eabfffeb153ffffb9feffffffffaaab

T = 9
RATE = T - 1
R_F = 8
R_P = 63
ALPHA = 5

def gen_rc(p, name):
	rc = []
	n = (R_F + R_P) * T
	bits = p.bit_length()
	assert bits in (254, 255, 381, 382)
	hashFunc = hashlib.sha256 if bits <= 256 else hashlib.sha512
	for idx in range(n):
		ctr = 0
		while True:
			msg = b"mnova.poseidon.rc" + name.encode() + T.to_bytes(4, 'little') + idx.to_bytes(4, 'little') + ctr.to_bytes(4, 'little')
			h = hashFunc(msg).digest()
			v = int.from_bytes(h, 'little') & ((1 << bits) - 1)
			if v < p:
				rc.append(v)
				break
			ctr += 1
	return rc

def gen_mds(p):
	mds = []
	for i in range(T):
		for j in range(T):
			mds.append(pow(i + T + j, -1, p))
	return mds

def det(m, n, p):
	# Gaussian elimination mod p
	a = [row[:] for row in m]
	d = 1
	for c in range(n):
		piv = None
		for r in range(c, n):
			if a[r][c] != 0:
				piv = r
				break
		if piv is None:
			return 0
		if piv != c:
			a[c], a[piv] = a[piv], a[c]
			d = -d % p
		d = d * a[c][c] % p
		inv = pow(a[c][c], -1, p)
		for r in range(c + 1, n):
			f = a[r][c] * inv % p
			if f:
				for k in range(c, n):
					a[r][k] = (a[r][k] - f * a[c][k]) % p
	return d

def check_mds(mds, p):
	# every square submatrix of an MDS matrix is invertible. check the whole matrix and all 2x2 minors as a sanity check (the Cauchy construction guarantees MDS).
	m = [mds[i * T:(i + 1) * T] for i in range(T)]
	assert det(m, T, p) != 0
	for i in range(T):
		for j in range(i + 1, T):
			for k in range(T):
				for l in range(k + 1, T):
					d = (m[i][k] * m[j][l] - m[i][l] * m[j][k]) % p
					assert d != 0

def permute(s, rc, mds, p):
	for r in range(R_F + R_P):
		s = [(s[i] + rc[r * T + i]) % p for i in range(T)]
		full = r < R_F // 2 or r >= R_F // 2 + R_P
		if full:
			s = [pow(x, ALPHA, p) for x in s]
		else:
			s[0] = pow(s[0], ALPHA, p)
		s = [sum(mds[i * T + j] * s[j] for j in range(T)) % p for i in range(T)]
	return s

def hash_(inp, rc, mds, p):
	s = [0] * T
	s[0] = len(inp)
	n = len(inp)
	pos = 0
	if n == 0:
		s = permute(s, rc, mds, p)
	while pos < n:
		chunk = inp[pos:pos + RATE]
		for i, x in enumerate(chunk):
			s[1 + i] = (s[1 + i] + x) % p
		s = permute(s, rc, mds, p)
		pos += RATE
	return s[1]

def hex_(x, p):
	return '"%0*x"' % ((p.bit_length() + 7) // 8 * 2, x)

# label : the name of the field for the round constants, name : the name in the header (the same for the two cycles)
def emit_field(name, label, p, out):
	assert gcd(ALPHA, p - 1) == 1
	rc = gen_rc(p, label)
	mds = gen_mds(p)
	check_mds(mds, p)
	out.append(f"// {name} ({label}) : p = {p}")
	out.append(f"static const char *const {name}_rc[(R_F + R_P) * T] = {{")
	for i in range(0, len(rc), 3):
		out.append("\t" + ", ".join(hex_(x, p) for x in rc[i:i + 3]) + ",")
	out.append("};")
	out.append(f"static const char *const {name}_mds[T * T] = {{")
	for i in range(T):
		out.append("\t" + ", ".join(hex_(x, p) for x in mds[i * T:(i + 1) * T]) + ",")
	out.append("};")
	# test vectors : hash of [1, 2, ..., n] for n in tests
	tests = [0, 1, 2, 8, 9, 20]
	out.append(f"// test vectors : {name}_test[k] = hash([1, 2, ..., n]) for n = {name}_testN[k]")
	out.append(f"static const size_t {name}_testN[{len(tests)}] = {{ " + ", ".join(str(n) for n in tests) + " };")
	out.append(f"static const char *const {name}_test[{len(tests)}] = {{")
	for n in tests:
		v = hash_(list(range(1, n + 1)), rc, mds, p)
		out.append("\t" + hex_(v, p) + ",")
	out.append("};")
	out.append(f"struct {name} {{")
	out.append(f"\tstatic constexpr size_t T = ::mnova::poseidon_param::T;")
	out.append(f"\tstatic constexpr size_t R_F = ::mnova::poseidon_param::R_F;")
	out.append(f"\tstatic constexpr size_t R_P = ::mnova::poseidon_param::R_P;")
	out.append(f"\tstatic const char *const *rc() {{ return {name}_rc; }}")
	out.append(f"\tstatic const char *const *mds() {{ return {name}_mds; }}")
	out.append("};")
	out.append("")

def main():
	out = []
	out.append("#pragma once")
	out.append("// generated by misc/gen_poseidon.py. do not edit.")
	out.append("// Poseidon parameters (T = %d, R_F = %d, R_P = %d, x^%d S-box) for the fields of the BN254 / Grumpkin cycle, the BN382 / Grumpkin382 cycle or BLS12-381" % (T, R_F, R_P, ALPHA))
	out.append("#include <mnova/config.hpp>")
	out.append("#include <stddef.h>")
	out.append("")
	out.append("namespace mnova { namespace poseidon_param {")
	out.append("")
	out.append(f"static const size_t T = {T};")
	out.append(f"static const size_t RATE = {RATE};")
	out.append(f"static const size_t R_F = {R_F};")
	out.append(f"static const size_t R_P = {R_P};")
	out.append(f"static const size_t ALPHA = {ALPHA};")
	out.append("")
	# the label of BN254 is the name itself (the round constants are those before the BN382 cycle was added)
	out.append("#if MNOVA_CURVE == 1")
	out.append("")
	emit_field("BnFr", "BnFr", r_BN254, out)
	emit_field("BnFp", "BnFp", p_BN254, out)
	out.append("#elif MNOVA_CURVE == 2")
	out.append("")
	emit_field("BnFr", "Bn382Fr", r_BN382, out)
	emit_field("BnFp", "Bn382Fp", p_BN382, out)
	out.append("#else")
	out.append("")
	emit_field("BnFr", "Bls12_381Fr", r_BLS12_381, out)
	emit_field("BnFp", "Bls12_381Fp", p_BLS12_381, out)
	out.append("#endif")
	out.append("")
	out.append("} } // mnova::poseidon_param")
	sys.stdout.write("\n".join(out) + "\n")

if __name__ == '__main__':
	main()
