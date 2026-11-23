#!/usr/bin/env python3
"""
Generate test/jpki_test_cert.hpp : test certificates which imitate the structure of the certificate
for digital signature of JPKI (the Individual Number Card).

- RSA-2048, sha256WithRSAEncryption
- the four basic attributes are otherName of subjectAltName :
  1.2.392.200149.8.5.5.1 (name), .5 (address), .4 (date of birth), .3 (gender), each [0] EXPLICIT UTF8String
- .2 / .6 (the substitute characters of the name / the address) are also put
- each certificate comes with the signature of a test message by its private key (the private keys are not kept)

The values are fictitious. The CA and the keys are made here (not those of J-LIS),
and the details (the tags, the formats of the values, the other extensions) are not verified against a real card.

usage : python3 misc/gen_jpki_test_cert.py > test/jpki_test_cert.hpp
"""
import datetime
import hashlib
from cryptography import x509
from cryptography.hazmat.primitives import hashes, serialization
from cryptography.hazmat.primitives.asymmetric import rsa, padding
from cryptography.x509.oid import NameOID, ObjectIdentifier

OID_BASE = "1.2.392.200149.8.5.5."

def derLen(n):
    if n < 0x80:
        return bytes([n])
    if n < 0x100:
        return bytes([0x81, n])
    return bytes([0x82, n >> 8, n & 0xff])

def utf8String(s):
    b = s.encode("utf-8")
    return bytes([0x0c]) + derLen(len(b)) + b

def otherName(k, s):
    return x509.OtherName(ObjectIdentifier(OID_BASE + str(k)), utf8String(s))

def makeCA():
    key = rsa.generate_private_key(public_exponent=65537, key_size=2048)
    name = x509.Name([
        x509.NameAttribute(NameOID.COUNTRY_NAME, "JP"),
        x509.NameAttribute(NameOID.ORGANIZATION_NAME, "JPKI"),
        x509.NameAttribute(NameOID.ORGANIZATIONAL_UNIT_NAME, "JPKI for digital signature"),
        x509.NameAttribute(NameOID.ORGANIZATIONAL_UNIT_NAME, "Test Agency for Local Authority Information Systems"),
    ])
    return key, name

def makeCert(caKey, caName, serial, cn, name, address, birth, gender, notBefore, notAfter):
    key = rsa.generate_private_key(public_exponent=65537, key_size=2048)
    subject = x509.Name([
        x509.NameAttribute(NameOID.COUNTRY_NAME, "JP"),
        x509.NameAttribute(NameOID.LOCALITY_NAME, "Test-ken"),
        x509.NameAttribute(NameOID.LOCALITY_NAME, "Test-shi"),
        x509.NameAttribute(NameOID.COMMON_NAME, cn),
    ])
    san = x509.SubjectAlternativeName([
        otherName(1, name),
        otherName(2, "0" * len(name)),
        otherName(3, gender),
        otherName(4, birth),
        otherName(5, address),
        otherName(6, "0" * len(address)),
    ])
    b = (x509.CertificateBuilder()
        .subject_name(subject)
        .issuer_name(caName)
        .public_key(key.public_key())
        .serial_number(serial)
        .not_valid_before(notBefore)
        .not_valid_after(notAfter)
        .add_extension(x509.KeyUsage(True, True, False, False, False, False, False, False, False), critical=True)
        .add_extension(san, critical=False)
        .add_extension(x509.CertificatePolicies([x509.PolicyInformation(ObjectIdentifier("1.2.392.200149.8.5.1.1.10"), None)]), critical=True)
        .add_extension(x509.CRLDistributionPoints([x509.DistributionPoint(
            [x509.UniformResourceIdentifier("http://example.invalid/test/crl/00001.crl")], None, None, None)]), critical=False)
        .add_extension(x509.AuthorityKeyIdentifier.from_issuer_public_key(caKey.public_key()), critical=False)
        .add_extension(x509.SubjectKeyIdentifier.from_public_key(key.public_key()), critical=False)
    )
    cert = b.sign(caKey, hashes.SHA256())
    caKey.public_key().verify(cert.signature, cert.tbs_certificate_bytes, padding.PKCS1v15(), hashes.SHA256())
    return cert, key

def cArray(name, b):
    lines = ["static const uint8_t %s[] = {" % name]
    for i in range(0, len(b), 16):
        lines.append("\t" + " ".join("0x%02x," % c for c in b[i:i + 16]))
    lines.append("};")
    return "\n".join(lines)

def cStr(s):
    return '"' + "".join("\\x%02x" % c for c in s.encode("utf-8")) + '"'

def main():
    caKey, caName = makeCA()
    tests = [
        # the short form of all the lengths
        ("TEST00000000001A", "山田太郎", "東京都千代田区一番町1番地", "19800229", "1"),
        # the value is 126 bytes : the length of the outer [0] is the long form and that of the string is the short form
        ("TEST00000000002B", "テスト花子", "あ" * 42, "20001231", "2"),
        # the long form of both (the address is 198 bytes) and a long name
        ("TEST00000000003C", "寿限無寿限無五劫の擦り切れ海砂利水魚の水行末雲来末風来末",
            "北海道札幌市中央区北一条西二丁目" + "テストマンション" * 5 + "1234号室", "19450815", "3"),
        # expired in 1999 (the year of UTCTime is 99)
        ("TEST00000000004D", "期限切太郎", "大阪府大阪市北区1丁目", "19700101", "1"),
    ]
    T = datetime.datetime
    validity = [
        (T(2026, 1, 1), T(2031, 1, 1)),
        (T(2025, 4, 2, 3, 4, 5), T(2030, 4, 1, 23, 59, 59)),
        (T(2026, 11, 23, 12, 0, 0), T(2049, 12, 31, 23, 59, 59)),
        (T(1995, 1, 1), T(1999, 12, 31, 23, 59, 59)),
    ]
    print("// generated by misc/gen_jpki_test_cert.py (do not edit)")
    print("// test certificates imitating the structure of JPKI ; all the values are fictitious")
    print("#pragma once")
    print("#include <stdint.h>")
    print("#include <stddef.h>")
    print()
    print('static const char *g_jpkiTestCaN = "%x";' % caKey.public_key().public_numbers().n)
    print()
    msgs = []
    for i, (cn, name, address, birth, gender) in enumerate(tests):
        cert, key = makeCert(caKey, caName, 0x1000 + i, cn, name, address, birth, gender, validity[i][0], validity[i][1])
        der = cert.public_bytes(serialization.Encoding.DER)
        msg = ("mnova jpki test message %d" % i).encode()
        sig = key.sign(msg, padding.PKCS1v15(), hashes.SHA256())
        msgs.append(msg)
        print("// tbs %d bytes, sha256(tbs) = %s" % (len(cert.tbs_certificate_bytes), hashlib.sha256(cert.tbs_certificate_bytes).hexdigest()))
        print(cArray("g_jpkiTestCert%d" % i, der))
        print(cArray("g_jpkiTestSig%d" % i, sig))
        print()
    print("struct JpkiTestCert {")
    print("\tconst uint8_t *der;")
    print("\tsize_t size;")
    print("\tconst char *attr[4]; // name, address, the date of birth, gender (UTF-8)")
    print("\tconst char *msg; // the message signed by the private key of the certificate")
    print("\tconst uint8_t *sig; // the signature of msg (256 bytes)")
    print("\tuint64_t notAfter; // YYMMDDHHMMSS")
    print("};")
    print()
    print("static const JpkiTestCert g_jpkiTestCertTbl[] = {")
    for i, (cn, name, address, birth, gender) in enumerate(tests):
        cert_name = "g_jpkiTestCert%d" % i
        print("\t{ %s, sizeof(%s), { %s, %s, %s, %s }, \"%s\", g_jpkiTestSig%d, %sull }," % (
            cert_name, cert_name, cStr(name), cStr(address), cStr(birth), cStr(gender), msgs[i].decode(), i, validity[i][1].strftime("%y%m%d%H%M%S").lstrip("0")))
    print("};")

if __name__ == "__main__":
    main()
