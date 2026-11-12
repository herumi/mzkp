#!/usr/bin/env python3
"""
generate include/mnova/poseidon_param.hpp : the parameters of Poseidon over the two fields of the BN254 / Grumpkin cycle

Poseidon (Grassi et al., USENIX Security 2021) with the x^5 S-box.
- width T = 9 (rate 8, capacity 1), R_F = 8 full rounds, R_P = 63 partial rounds
  (the round numbers of circomlib for t = 9, 254-bit prime, 128-bit security)
- round constants : SHA-256 of ("mnova.poseidon.rc", field name, T, index, counter) with rejection sampling.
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

r_BN254 = 21888242871839275222246405745257275088548364400416034343698204186575808495617
p_BN254 = 21888242871839275222246405745257275088696311157297823662689037894645226208583

T = 9
RATE = T - 1
R_F = 8
R_P = 63
ALPHA = 5

def gen_rc(p, name):
	rc = []
	n = (R_F + R_P) * T
	for idx in range(n):
		ctr = 0
		while True:
			msg = b"mnova.poseidon.rc" + name.encode() + T.to_bytes(4, 'little') + idx.to_bytes(4, 'little') + ctr.to_bytes(4, 'little')
			h = hashlib.sha256(msg).digest()
			v = int.from_bytes(h, 'little') & ((1 << 254) - 1)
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

def hex_(x):
	return '"%064x"' % x

def emit_field(name, p, out):
	rc = gen_rc(p, name)
	mds = gen_mds(p)
	check_mds(mds, p)
	out.append(f"// {name} : p = {p}")
	out.append(f"static const char *const {name}_rc[(R_F + R_P) * T] = {{")
	for i in range(0, len(rc), 3):
		out.append("\t" + ", ".join(hex_(x) for x in rc[i:i + 3]) + ",")
	out.append("};")
	out.append(f"static const char *const {name}_mds[T * T] = {{")
	for i in range(T):
		out.append("\t" + ", ".join(hex_(x) for x in mds[i * T:(i + 1) * T]) + ",")
	out.append("};")
	# test vectors : hash of [1, 2, ..., n] for n in tests
	tests = [0, 1, 2, 8, 9, 20]
	out.append(f"// test vectors : {name}_test[k] = hash([1, 2, ..., n]) for n = {name}_testN[k]")
	out.append(f"static const size_t {name}_testN[{len(tests)}] = {{ " + ", ".join(str(n) for n in tests) + " };")
	out.append(f"static const char *const {name}_test[{len(tests)}] = {{")
	for n in tests:
		v = hash_(list(range(1, n + 1)), rc, mds, p)
		out.append("\t" + hex_(v) + ",")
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
	out.append("// Poseidon parameters (T = %d, R_F = %d, R_P = %d, x^%d S-box) for the fields of the BN254 / Grumpkin cycle" % (T, R_F, R_P, ALPHA))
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
	emit_field("BnFr", r_BN254, out)
	emit_field("BnFp", p_BN254, out)
	out.append("} } // mnova::poseidon_param")
	sys.stdout.write("\n".join(out) + "\n")

if __name__ == '__main__':
	main()
