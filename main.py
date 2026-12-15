"""Fast deterministic prime factorisation for up to 128 integers < 2**62.

Pipeline per number:
  1. Strip factors of two in one step via the low bit.
  2. Trial-divide by every odd prime below 1000, but grouped: a single
     gcd against the product of all those primes (a 1379-bit primorial)
     first decides whether any of them divides n at all -- measured
     roughly seven times cheaper than scanning every group, which
     matters because most inputs are prime.  Only on a hit are the
     prime groups (each stored with its product, < 2**62) scanned,
     again by gcd, and only hitting groups prime by prime.
  3. The remaining cofactor has no prime factor below 1000, so below
     1000**2 it is necessarily prime.  Larger cofactors get a perfect
     square check (isqrt) and a deterministic Miller-Rabin test
     (Sinclair's seven bases, exact for n < 2**64; the proven
     {2, 7, 61} set below 4,759,123,141).
  4. Genuine composites are split with Pollard's rho in Brent's form:
     one polynomial evaluation per step, differences accumulated into a
     single product, one gcd per batch of 128 steps, and a step-by-step
     replay of the batch when the batch gcd collapses to n.  The
     polynomial constant runs through a fixed sequence (c = 1, 2, 3, ...)
     so output is byte-for-byte deterministic.

Reads the single file in /input and writes the matching file in /output.
Standard library only.
"""

from math import gcd, isqrt, prod
from os import listdir

# (product, primes) groups covering every odd prime below 1000.
# Each product is < 2**62 so gcd stays in fast small-integer territory.
_CHUNKS = (
    (307444891294245705, (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)),
    (3749562977351496827, (53, 59, 61, 67, 71, 73, 79, 83, 89, 97)),
    (4343678784233766587, (101, 103, 107, 109, 113, 127, 131, 137, 139)),
    (538945254996352681, (149, 151, 157, 163, 167, 173, 179, 181)),
    (3534749459194562711, (191, 193, 197, 199, 211, 223, 227, 229)),
    (61247129307885343, (233, 239, 241, 251, 257, 263, 269)),
    (166996819598798201, (271, 277, 281, 283, 293, 307, 311)),
    (473141564456317433, (313, 317, 331, 337, 347, 349, 353)),
    (1101659633899205489, (359, 367, 373, 379, 383, 389, 397)),
    (2370246348458581727, (401, 409, 419, 421, 431, 433, 439)),
    (4340108409515894501, (443, 449, 457, 461, 463, 467, 479)),
    (15916020492768661, (487, 491, 499, 503, 509, 521)),
    (27616086651273059, (523, 541, 547, 557, 563, 569)),
    (41286304414422503, (571, 577, 587, 593, 599, 601)),
    (57479418703449703, (607, 613, 617, 619, 631, 641)),
    (79639838960691551, (643, 647, 653, 659, 661, 673)),
    (114177508858406251, (677, 683, 691, 701, 709, 719)),
    (166344120115920749, (727, 733, 739, 743, 751, 757)),
    (229547234998513507, (761, 769, 773, 787, 797, 809)),
    (315199737746363081, (811, 821, 823, 827, 829, 839)),
    (418706125428900509, (853, 857, 859, 863, 877, 881)),
    (552511361260261967, (883, 887, 907, 911, 919, 929)),
    (747167199075879979, (937, 941, 947, 953, 967, 971)),
    (948892238557, (977, 983, 991, 997)),
)

# Product of every odd prime below 1000 (1379 bits).  One gcd against
# this gate replaces 24 group gcds for inputs with no small factor.
_PRIMORIAL = prod(product for product, _ in _CHUNKS)

# Sinclair's deterministic Miller-Rabin bases for n < 2**64.
_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
# Proven deterministic for n < 4,759,123,141.
_BASES_SMALL = (2, 7, 61)


def _is_prime(n):
    """Deterministic Miller-Rabin; caller guarantees n is odd, n > 1,
    and free of prime factors below 1000."""
    if n < 4759123141:
        bases = _BASES_SMALL
    else:
        bases = _BASES_64
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def _pollard(n):
    """Return a non-trivial factor of odd composite n (Brent's rho)."""
    c = 1
    while True:
        y = 2
        r = 1
        g = 1
        x = ys = 0
        while g == 1:
            x = y
            # Advance r steps (unrolled by four; measured ~10% faster
            # than a plain range loop on the hot path).
            done = 0
            while done + 4 <= r:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                done += 4
            while done < r:
                y = (y * y + c) % n
                done += 1
            k = 0
            while k < r and g == 1:
                ys = y
                q = 1
                lim = r - k
                if lim > 128:
                    lim = 128
                # Compare phase, unrolled by four with the product
                # reduced mod n only once per group of four steps:
                # q stays below ~2**310, so the deferred reduction
                # saves three Python-level mod operations per group.
                done = 0
                while done + 4 <= lim:
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    q %= n
                    done += 4
                while done < lim:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    done += 1
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            # The batch product collapsed mod n; replay it one step at
            # a time to isolate the factor.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1


def _factor_stripped(n, out):
    """Append prime factors of n; n > 1 has no prime factor < 1000."""
    if n < 1000000:
        out.append(n)
        return
    root = isqrt(n)
    if root * root == n:
        sub = []
        _factor_stripped(root, sub)
        out.extend(sub)
        out.extend(sub)
        return
    if _is_prime(n):
        out.append(n)
        return
    d = _pollard(n)
    _factor_stripped(d, out)
    _factor_stripped(n // d, out)


def factor_line(n):
    """Return the space-separated prime factors of n, non-decreasing."""
    out = []
    if not n & 1:
        twos = (n & -n).bit_length() - 1
        out.extend([2] * twos)
        n >>= twos
        if n == 1:
            return " ".join(map(str, out))
    if gcd(n, _PRIMORIAL) != 1:
        for product, primes in _CHUNKS:
            g = gcd(n, product)
            if g == 1:
                continue
            for p in primes:
                if g % p == 0:
                    while n % p == 0:
                        out.append(p)
                        n //= p
                    while g % p == 0:
                        g //= p
                    if g == 1:
                        break
            if n == 1:
                break
    if n > 1:
        _factor_stripped(n, out)
    out.sort()
    return " ".join(map(str, out))


def main():
    name = listdir("/input")[0]
    with open("/input/" + name, "rb") as fh:
        data = fh.read().split()
    count = int(data[0])
    cache = {}
    lines = []
    append = lines.append
    for token in data[1:count + 1]:
        n = int(token)
        line = cache.get(n)
        if line is None:
            line = factor_line(n)
            cache[n] = line
        append(line)
    if name.endswith(".in"):
        name = name[:-3]
    with open("/output/" + name + ".out", "w") as fh:
        fh.write("\n".join(lines))
        fh.write("\n")


if __name__ == "__main__":
    main()
