"""Fastest Python factorer for batches of up to 128 integers below 2^62.

Pipeline per number:
  1. Strip factors of two by bit trick, then every prime factor <= 499 with
     a single gcd against their primorial (identifying the factors of the
     gcd by trial division, which is cheap because the gcd is 499-smooth).
  2. Deterministic Miller-Rabin on the remainder, with the number of bases
     tiered by size: the first 4/5/6 prime bases below the known smallest
     strong pseudoprimes to those sets, and the seven bases
     {2, 325, 9375, 28178, 450775, 9780504, 1795265022} that decide every
     integer below 2^64 above that.
  3. Perfect-square and perfect-cube splits (exact integer checks).
  4. Pollard-Brent rho for what is left, run on several numbers at once:
     lanes are packed into one modulus N = product of the lane moduli, so a
     single polynomial iteration y = (y*y + 1) % N advances every lane's
     sequence modulo its own number (reduction mod N preserves residues mod
     each lane).  Batch gcd of the accumulated difference product against N
     detects a collision in any lane; finished lanes are removed by
     reducing the packed state modulo the product of the survivors.
     After 3000 packed iterations, surviving large lanes get one Pollard
     p-1 attempt (exponent lcm(1..3000), a single C-level pow) before the
     rho search resumes from its saved state.

Everything is deterministic: fixed polynomial, fixed starting value, fixed
bases.  Standard library only.
"""

import os
from math import gcd, isqrt, prod

# Odd primes up to 499 and their product (the primorial used for step 1).
PRIMES = (
    3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67,
    71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139,
    149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223,
    227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293,
    307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383,
    389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461, 463,
    467, 479, 487, 491, 499,
)
PRIMORIAL = 0xc719618d52541944a3d47aa9ee59e35d9df11d9a03f4b4d0f3a0e5a4edb9c4af8e267a8a1f7c8d8e516a73e8a3cc93ef0ddafab053a12a900137aa2c28e3320cfc04add7191415c0a9952c1cbd8fcaa931a5df9df3d

# lcm(1..3000): the Pollard p-1 stage-1 exponent.
PM1_EXP = 0x32b74b50b58e58aa3dc94360366cb7907db8851a75566aaaf3c80507e6f0a8ca35f0be21703da7b2ce0753a3635d50e9e3b8b8101f407f3778c51db6a852ae8ffabb00b8df51e3d635b29236d83da54b6d874fd886a83cd16593ea46d3a1ede815b9d1e378bcba478c4e96e315dac3252c9cd474a58f0c007f620c9269aaccee71661f34456590987bd21894d05406fffec3768c03c47543df7a0f2d8b99016c391aaa2d02f2c6bd317bf207eb84314dcecf4beabaa06a2968d143bc091731cfb678f87554d9cc601da5d44ef13a9e0c97469340067cab775ee93dc8cab14d8eaa36f2dc900b92f0ef021944ead145c363fcdc757c0f0dcadce0771c533b39529b584b9ea3d15a8724e724e75fac304b12474479db1f3ef296a4865653f17f439f09476b0518beadfd46d3d0f012dd0845299c00e1ecdfbe0d5a1af2ab39fe6420fe1d9e56e7485473726a93e964205c558a13637b693d914223b844bc75f4fa91bb41fcd796e8d973b417ab986b5a212c9be33c49233888dc12184fdc70d91b3f23a9bd9e836fc2a1cd414245ad08500745910807ac62afdda844da8d69c06a4f8192e9bc128f02a17b01b2e37e043620467f7ee03dfab04720c8e83209ec83dfcd2a877d3476bdaf70d83056c29311cd596f522085967dffb95ee63b6b6243088a446e732d80ae685e0033ed61cf44e7e86895b27b198b15128366b37879732658633f9a7921bc655974430c8c616f05489fbb0146d846e2a9c4c6800

GROUP_BITS = 434      # pack rho lanes until their moduli total this many bits
BRENT_CHUNK = 128     # iterations between batch gcd checks
RHO_BUDGET = 3000     # packed iterations before the p-1 interlude
PM1_MIN = 1 << 44     # only lanes above this get the p-1 attempt

_cache = {}


def is_prime(n):
    """Deterministic Miller-Rabin for n < 2^62 (odd n in practice)."""
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    # Tiered by the smallest strong pseudoprime to each set of prime bases:
    # 3215031751 (2,3,5,7), 2152302898747 (+11), 3474749660383 (+13).
    if n < 3215031751:
        bases = (2, 3, 5, 7)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    else:
        bases = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def classify(n):
    """Strip easy factors from n.

    Returns (factors, remainder) where remainder is None when n is fully
    factored, a tuple (a, b) with a*b == leftover for a known split, or an
    int leftover that still needs Pollard rho.
    """
    out = []
    if n % 2 == 0:
        v = (n & -n).bit_length() - 1
        out.extend([2] * v)
        n >>= v
        if n == 1:
            return out, None
    g = gcd(n, PRIMORIAL)
    if g > 1:
        # g is the product of the distinct prime factors of n up to 499.
        r = g
        for p in PRIMES:
            if p * p > r:
                break
            if r % p == 0:
                while n % p == 0:
                    out.append(p)
                    n //= p
                r //= p
                if r == 1:
                    break
        if r > 1:  # r itself is prime (<= 499)
            while n % r == 0:
                out.append(r)
                n //= r
        if n == 1:
            return out, None
    if n < 250000:
        # No factor <= 499 remains, so a leftover below 500^2 is prime.
        out.append(n)
        return out, None
    if is_prime(n):
        out.append(n)
        return out, None
    root = isqrt(n)
    if root * root == n:
        return out, (root, root)
    c = round(n ** (1 / 3))
    for cc in (c - 1, c, c + 1):
        if cc > 1 and cc * cc * cc == n:
            return out, (cc, cc * cc)
    return out, n


def rho_single(n, c=1, y=2):
    """Plain Pollard-Brent on one number; fallback for packed-lane failures."""
    while True:
        r = 1
        q = 1
        g = 1
        x = y
        ys = y
        while g == 1 and r <= 1 << 22:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(BRENT_CHUNK, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += BRENT_CHUNK
            r *= 2
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if 1 < g < n:
            return g
        c += 1
        y += 1


def solve(nums):
    """Return the sorted prime-factor list of each number in nums."""
    results = [None] * len(nums)
    rho_items = []
    for idx, n in enumerate(nums):
        hit = _cache.get(n)
        if hit is not None:
            results[idx] = list(hit)
            continue
        fac, rem = classify(n)
        if rem is None:
            results[idx] = sorted(fac)
        elif isinstance(rem, tuple):
            sub = solve(list(rem))
            results[idx] = sorted(fac + sub[0] + sub[1])
        else:
            rho_items.append((idx, rem, fac))
            continue
        _cache[n] = results[idx]
    if not rho_items:
        return results
    # The same leftover can occur for several inputs (repeated X, or inputs
    # differing only in small factors): run rho once per distinct leftover.
    by_rem = {}
    for item in rho_items:
        by_rem.setdefault(item[1], []).append(item)
    rho_items = [(items[0][0], rem, items) for rem, items in by_rem.items()]
    # Group lanes of similar size; pack each group into one modulus.
    rho_items.sort(key=lambda t: -t[1].bit_length())
    groups = []
    cur = []
    bits = 0
    for it in rho_items:
        b = it[1].bit_length()
        if cur and bits + b > GROUP_BITS:
            groups.append(cur)
            cur = []
            bits = 0
        cur.append(it)
        bits += b
    if cur:
        groups.append(cur)
    for grp in groups:
        _solve_group(grp, results, nums)
    return results


def _solve_group(grp, results, nums):
    """Packed Pollard-Brent over one group, with a p-1 interlude."""
    ns = [rem for _, rem, _ in grp]
    active = list(range(len(ns)))

    def finish(j, d):
        _, rem, items = grp[j]
        sub = solve([d, rem // d])
        tail = sub[0] + sub[1]
        for idx, _, fac in items:
            results[idx] = sorted(fac + tail)
            _cache[nums[idx]] = results[idx]

    modulus = prod(ns)
    y = 2
    q = 1
    r = 1
    total = 0
    did_pm1 = False
    while active:
        if not did_pm1 and total >= RHO_BUDGET:
            did_pm1 = True
            still = []
            for j in active:
                rem = ns[j]
                if rem > PM1_MIN:
                    d = gcd(pow(2, PM1_EXP, rem) - 1, rem)
                    if 1 < d < rem:
                        finish(j, d)
                        continue
                still.append(j)
            active = still
            if not active:
                break
            modulus = prod(ns[j] for j in active)
            y %= modulus
            q = 1
            continue
        x = y
        for _ in range(r):
            y = (y * y + 1) % modulus
        total += r
        k = 0
        while k < r and active:
            step = min(BRENT_CHUNK, r - k)
            for _ in range(step):
                y = (y * y + 1) % modulus
                q = q * (x - y) % modulus
            total += step
            k += step
            if gcd(q, modulus) > 1:
                still = []
                for j in active:
                    gj = gcd(q, ns[j])
                    if gj == 1:
                        still.append(j)
                    elif gj < ns[j]:
                        finish(j, gj)
                    else:
                        # Collision modulo the whole lane: redo it alone
                        # with a different polynomial.
                        finish(j, rho_single(ns[j], c=2, y=3))
                if len(still) < len(active):
                    active = still
                    if active:
                        modulus = prod(ns[j] for j in active)
                        y %= modulus
                        x %= modulus
                q = 1
            if not did_pm1 and total >= RHO_BUDGET:
                break
        r *= 2
        if total > 800000:
            for j in active:
                finish(j, rho_single(ns[j], c=2, y=3))
            break


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    ints = list(map(int, data.split()))
    nums = ints[1:1 + ints[0]]
    lines = [" ".join(map(str, fac)) for fac in solve(nums)]
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
