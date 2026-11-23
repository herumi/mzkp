import sys
def search(name, z):
    p = 36*z**4 + 36*z**3 + 24*z**2 + 6*z + 1
    r = 36*z**4 + 36*z**3 + 18*z**2 + 6*z + 1
    t = 6*z*z + 1
    assert p + 1 - t == r
    def isprime(n):
        return all(pow(a, n-1, n) == 1 for a in (2,3,5,7,11,13))
    assert isprime(p) and isprime(r)
    print(name, "p bits", p.bit_length(), "r bits", r.bit_length())
    print(" p =", hex(p)); print(" r =", hex(r))
    print(" r mod 4 =", r % 4, " r mod 3 =", r % 3, " 2-adicity of p-1:", ((p-1)&-(p-1)).bit_length()-1, " of r-1:", ((r-1)&-(r-1)).bit_length()-1)
    F = r  # base field of the partner
    def sqrt(a):
        if pow(a, (F-1)//2, F) != 1: return None
        if F % 4 == 3: return pow(a, (F+1)//4, F)
        # Tonelli-Shanks
        q, s = F-1, 0
        while q % 2 == 0: q//=2; s+=1
        n = 2
        while pow(n, (F-1)//2, F) == 1: n += 1
        c = pow(n, q, F); x = pow(a, (q+1)//2, F); tt = pow(a, q, F); m = s
        while tt != 1:
            i, u = 0, tt
            while u != 1: u = u*u % F; i += 1
            b = pow(c, 1 << (m-i-1), F); x = x*b % F; c = b*b % F; tt = tt*c % F; m = i
        return x
    def add(P, Q):
        if P is None: return Q
        if Q is None: return P
        x1,y1 = P; x2,y2 = Q
        if x1 == x2:
            if (y1 + y2) % F == 0: return None
            l = 3*x1*x1 * pow(2*y1, -1, F) % F
        else:
            l = (y2-y1) * pow(x2-x1, -1, F) % F
        x3 = (l*l - x1 - x2) % F
        return (x3, (l*(x1-x3) - y1) % F)
    def mul(P, n):
        R = None
        while n:
            if n & 1: R = add(R, P)
            P = add(P, P); n >>= 1
        return R
    found = []
    for k in range(1, 40):
        for b in (k, -k):
            # find a point
            x = 1
            while True:
                y = sqrt((x**3 + b) % F)
                if y is not None: break
                x += 1
            if mul((x, y), p) is None:
                found.append((b, x, y))
    for b, x, y in found[:6]:
        print("  b' = %d : y^2 = x^3 %+d over Fr, order p, point x=%d y=%s" % (b, b, x, hex(min(y, F-y))))
search("BN381_1", -0x400011000000000000000001)
search("BN381_2", -0x400040090001000000000001)
search("BN_SNARK1", 4965661367192848881)
