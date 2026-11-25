#!/usr/bin/env python3
"""
print the constants of the GLV endomorphism phi(x, y) = (beta x, y) = [lambda] (x, y) of the two curves of a cycle and of G1 of BLS12-381
(glvLambda / glvBeta of BnEngine and GrumpkinEngine in include/mnova/r1cs.hpp)

beta, lambda : primitive cube roots of unity of the base field and of the scalar field.
The pair is chosen so that [lambda] G = (beta G.x, G.y) for the generator G, which is verified here by the scalar multiplication.
For BN254 the values are the same as those written in r1cs.hpp.

usage : python3 misc/gen_glv.py
"""

def bn_param(z):
	p = 36 * z**4 + 36 * z**3 + 24 * z**2 + 6 * z + 1
	r = 36 * z**4 + 36 * z**3 + 18 * z**2 + 6 * z + 1
	return p, r

def add(P, Q, p):
	# affine addition on y^2 = x^3 + b (None is the point at infinity)
	if P is None:
		return Q
	if Q is None:
		return P
	x1, y1 = P
	x2, y2 = Q
	if x1 == x2:
		if (y1 + y2) % p == 0:
			return None
		l = 3 * x1 * x1 * pow(2 * y1, -1, p) % p
	else:
		l = (y2 - y1) * pow(x2 - x1, -1, p) % p
	x3 = (l * l - x1 - x2) % p
	y3 = (l * (x1 - x3) - y1) % p
	return (x3, y3)

def mul(P, k, p):
	R = None
	while k > 0:
		if k & 1:
			R = add(R, P, p)
		P = add(P, P, p)
		k >>= 1
	return R

def cube_roots(p):
	# the two primitive cube roots of unity of F_p (p = 1 mod 3)
	assert p % 3 == 1
	g = 2
	while True:
		w = pow(g, (p - 1) // 3, p)
		if w != 1:
			break
		g += 1
	assert pow(w, 3, p) == 1
	return [w, w * w % p]

def glv(name, p, n, b, G):
	# the curve y^2 = x^3 + b over F_p of the prime order n with the generator G
	x, y = G
	assert (y * y - x * x * x - b) % p == 0
	assert mul(G, n, p) is None
	found = []
	for beta in cube_roots(p):
		for lam in cube_roots(n):
			if mul(G, lam, p) == (beta * x % p, y % p):
				found.append((lam, beta))
	# (lambda, beta) and (lambda^2, beta^2) : take the larger lambda
	assert len(found) == 2
	lam, beta = max(found)
	print(f"{name} : lambda = 0x{lam:x}")
	print(f"{name} : beta   = 0x{beta:x}")

def main():
	# BN254 (BN_SNARK1) : y^2 = x^3 + 3, G = (1, 2) / Grumpkin : y^2 = x^3 - 17, G = (1, sqrt(-16))
	p, r = bn_param(4965661367192848881)
	glv("BN254", p, r, 3, (1, 2))
	gy = 0x2cf135e7506a45d632d270d45f1181294833fc48d823f272c
	glv("Grumpkin", r, p, -17, (1, gy))
	# BN382 : y^2 = x^3 + 2, G = (-1, 1) / Grumpkin382 : y^2 = x^3 + 2, G = (-1, 1)
	p, r = bn_param(-(2**94 + 2**76 + 2**72 + 1))
	glv("BN382", p, r, 2, (p - 1, 1))
	glv("Grumpkin382", r, p, 2, (r - 1, 1))
	# BLS12-381 G1 : y^2 = x^3 + 4, G = the standard generator (no cycle : only BnEngine, MCL_USE_GRUMPKIN=0)
	# the order r of G is not that of the curve (the cofactor is (z - 1)^2 / 3)
	z = -0xd201000000010000
	p = (z - 1)**2 * (z**4 - z**2 + 1) // 3 + z
	r = z**4 - z**2 + 1
	assert p.bit_length() == 381 and r.bit_length() == 255
	gx = 0x17f1d3a73197d7942695638c4fa9ac0fc3688c4f9774b905a14e3a3f171bac586c55e83ff97a1aeffb3af00adb22c6bb
	gy = 0x08b3f481e3aaa0f1a09e30ed741d8ae4fcf5e095d5d00af600db18cb2c04b3edd03cc744a2888ae40caa232946c5e7e1
	glv("BLS12-381", p, r, 4, (gx, gy))

if __name__ == '__main__':
	main()
