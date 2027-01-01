`dashu-int` provides greatest-common-divisor and modular-arithmetic primitives.

## Greatest common divisor

The `Gcd` trait (from `dashu-base`) gives `gcd`, and `ExtendedGcd` gives `gcd_ext`, which returns `(gcd, x, y)` with $a\cdot x + b\cdot y = \gcd(a,b)$.

```rust
use dashu::base::Gcd;
use dashu::integer::UBig;

let a = UBig::from(12u8);
let b = UBig::from(8u8);
assert_eq!((&a).gcd(&b), UBig::from(4u8));
```

Both run the Euclidean algorithm with Lehmer's rounds: each round reads the top words of
the two operands, simulates several Euclid steps on them, and applies the resulting small
matrix to the full operands, so a round costs linear time and shrinks the smaller operand
by about one word. Once the larger operand has at least 128 words (8k bits with 64-bit
words) the rounds hand the work over to a recursive *half reduction*: the top half of the
pair is reduced on its own, down to half its size, and the matrix of that reduction — applied through the multiplication kernels —
advances the full pair by the same amount. Each level of the recursion only trusts the
quotients of the truncated pair as long as its remainders stay above a certified multiple
of its matrix, so every composed step is a true step of the sequence. For random operands
the Lehmer rounds are still faster below about 128k bits (by up to 1.2x); above, the
recursion pulls ahead (1.3–1.5x at 256k bits, 2.1–2.9x at one million bits).

## Partial Euclid

The `PartialEuclid` trait (from `dashu-base`, implemented for `UBig` and `IBig`) runs the
Euclidean algorithm on the absolute values of `(a, b)` with an early stop: it returns the adjacent remainder pair `(prev, curr)`
at the first position of the standard Euclid sequence where `curr <= bound`, so
`prev > bound >= curr`. If `b` is already within the bound, `(a, b)` is returned directly; if
the sequence terminates first, the pair is `(gcd, 0)`. Panics if `a <= b` or `a <= bound`.

This is the remainder oracle for [Cornacchia's method], which solves $x^2 + d\,y^2 = m$: run
the partial Euclid on `(m, r)` — where $r^2 \equiv -d \pmod m$ — with `bound = √m`, then check
whether `m - curr²` is a perfect-square multiple of `d`.

```rust
use dashu::base::PartialEuclid;
use dashu::integer::UBig;

// The Euclid sequence of (34889, 12125) is 34889, 12125, 10639, 1486, 237, 64, ...
let (prev, curr) = UBig::from(34889u32)
    .partial_euclid(UBig::from(12125u32), &UBig::from(186u32)); // bound = ⌊√34889⌋
assert_eq!(prev, UBig::from(237u32));
assert_eq!(curr, UBig::from(64u32));
```

The multi-word kernel shares the Lehmer machinery with `gcd`, and takes the recursive half
reduction on large operands as well. Because one composed step covers several Euclid
sub-steps, the guesses abort with a certified margin before the true remainder can reach the
bound, and every level of the recursion is floored at the bound, so the returned pair is the
exact crossing pair even when a single step would otherwise jump over it.

[Cornacchia's method]: https://en.wikipedia.org/wiki/Cornacchia%27s_algorithm

## Exact division

The `DivExact` / `DivExactAssign` traits (re-exported through `dashu-base` from `num-modular`, with the empty precomputation `()`) compute an exact quotient: `div_exact` consumes the dividend and returns `Some(self / rhs)` when `rhs` divides exactly, `None` otherwise; `div_exact_assign` replaces the dividend in place, returning `true` on success (leaving it unchanged otherwise). Both take the precomputation as an extra `&()` argument. On `UBig`, dividing by a single-word factor uses Hensel (2-adic) division and runs in place with no scratch allocation.

```rust
use dashu::base::{DivExact, DivExactAssign};
use dashu::integer::UBig;

let a = UBig::from(10u32).pow(8) * 7u32; // 700000000
assert_eq!(a.clone().div_exact(UBig::from(10u32).pow(8), &()), Some(UBig::from(7u32)));
assert_eq!(a.div_exact(UBig::from(3u32), &()), None); // 3 doesn't divide

// In-place form
let mut b = UBig::from(10u32).pow(8) * 7u32;
assert!(b.div_exact_assign(UBig::from(10u32).pow(8), &()));
assert_eq!(b, UBig::from(7u32));
```

## Divisibility and factor removal

`is_multiple_of(&rhs)` tests whether `rhs` divides the value exactly — a faster alternative to
`% rhs == 0`. To strip all factors of a number, use `UBig::remove(&mut self, factor)`: it divides
out every occurrence of `factor`, returning the exponent (so `self = factor^k · rest` yields
`Some(k)`), or `None` when `factor` is 0, 1, or `self` is 0. `remove_word` is the single-word
specialization.

```rust
use dashu::integer::UBig;

let mut a = UBig::from(8u32) * 3u32; // 24 = 2³ · 3
assert_eq!(a.remove(&UBig::from(2u32)), Some(3));
assert_eq!(a, UBig::from(3u32));
assert!(UBig::from(10u32).is_multiple_of(&UBig::from(5u32)));
```

## Modular arithmetic

For repeated operations against a fixed modulus, precompute a `ConstDivisor` and reduce values into `Reduced`. Addition, subtraction, multiplication, exponentiation, square roots, and inversion then run against the precomputed modulus, and the result prints in `(mod N)` form.

```rust
use dashu::integer::{UBig, fast_div::ConstDivisor};

let ring = ConstDivisor::new(UBig::from(10000u32));
let x = ring.reduce(12345);
let y = ring.reduce(55443);
assert_eq!(format!("{}", x - y), "6902 (mod 10000)");
```

For repeated divisions of long dividends by the same modulus, such as in a remainder tree, use `new_with_reciprocal`. With 64-bit words, a modulus of at least 760 words enables reciprocal preparation by default. Construction can cost one extra division. For a modulus of `s` words, `%`, `div_rem` and `reduce` then process up to `s - 1` quotient words per block. Below the threshold and by default on narrower words, construction is equivalent to `ConstDivisor::new`.

```rust
use dashu::integer::{UBig, fast_div::ConstDivisor};

let t = UBig::ONE << 49_152;
let ring = ConstDivisor::new_with_reciprocal(&t - 3u8);
assert_eq!(t.sqr() % &ring, UBig::from(9u8));
```

For a prime modulus, `.sqrt()` returns the smaller of the two square roots of a quadratic residue, and `None` for a non-residue:

```rust
use dashu::integer::{UBig, fast_div::ConstDivisor};

let ring = ConstDivisor::new(UBig::from(17u8));
assert_eq!(ring.reduce(4).sqrt().map(|r| r.residue()), Some(UBig::from(2u8))); // 13² = 4 (mod 17)
assert!(ring.reduce(3).sqrt().is_none()); // 3 is a quadratic non-residue
```

The modulus does not have to be prime: a returned root is always a true square root, and `None` rules out a root only when the Jacobi symbol of the element is -1.

## Montgomery reducer

For **odd moduli**, `MontgomeryRepr` offers [Montgomery-form] modular arithmetic — an alternative to the Barrett-style `ConstDivisor`/`Reduced` above. A modular multiplication is an ordinary multiplication followed by a Montgomery reduction (REDC) instead of a division, so it is faster than Barrett whenever the REDC is cheaper than the division.

Montgomery multiplication, squaring, and exponentiation beat `Reduced` across roughly the 256–4096-bit range; beyond ~8 kbits the two are comparable. **For inverse-heavy workloads, prefer `Reduced`** — a Montgomery inverse must exit Montgomery form, run the extended GCD, and re-enter, whereas `Reduced` inverts directly.

```rust
use dashu::integer::{UBig, monty::MontgomeryRepr};

// A Mersenne prime (odd).
let p = UBig::from(2u8).pow(607) - UBig::ONE;
let ring = MontgomeryRepr::new(p.clone());

// reduce values into Montgomery form, then multiply / square / pow modularly
let a = ring.reduce(123);
assert_eq!(a.pow(&(p - UBig::ONE)), ring.reduce(1)); // Fermat: a^(p-1) = 1 (mod p)
```

`MontgomeryRepr::new(m)` requires `m` to be odd; `ring.reduce(x)` lifts `x` into Montgomery form, and the resulting `Montgomery` values support `+`, `-`, `*`, `.sqr()`, `.pow(&exp)`, `.sqrt()`, and `.inv()`.

[Montgomery-form]: https://en.wikipedia.org/wiki/Montgomery_modular_multiplication

## Diophantine approximation

Rational approximation of reals — the simplest rational within a tolerance, continued fractions — lives on `RBig`; see [Conversion](../convert.md#conversion-to-rbig) for `simplest_in` / `nearest`.
