# Changelog

## Unreleased

### Add
- The error function family, correctly rounded in every mode: `Context::{erf, erfc, erfcx,
  erfi}` and the `FBig`/`DBig` methods of the same names, forwarded by `CachedFBig`. `erfcx` is
  the scaled complementary error function `e^{x²}·erfc(x)` — the form that stays in range when
  `erfc` is combined with `e^{x²}`, as in the Gaussian-to-approximate-DP conversion — and `erfi`
  the imaginary error function `−i·erf(ix)`. Special values follow C99 F.10.2: `erf(±∞) = ±1`,
  `erfc(−∞) = 2`, `erfc(+∞) = erfcx(+∞) = +0`, `erfcx(−∞) = +∞`, `erfi(±∞) = ±∞`. A result
  that saturates onto `1` or `2` is decided outside the Ziv loop by the mode's verdict on the
  residual, as `tanh` does, and `erfc` keeps its true tiny value instead of flushing to zero.
- `Context::near_two_endpoint`, that short-circuit for a result saturating onto `2` (used by
  `erfc`), and the general verdict `Context::saturated_integer_endpoint` it shares with
  `near_one_endpoint` (both `#[doc(hidden)]`).

### Fix
- A power-series term divided by an integer wider than a machine word kept too large a radius:
  the divisor was cut to the word size on the radius side. With 16-bit words `sin`, `cos`,
  `sinh` and `cosh` meet such divisors from their 128th term on and `erf` from its 181st; in
  `erf`'s power series the inflated radii grew from term to term, so the evaluation never
  settled.
- A transcendental could come out one ulp off when its exact value lies within the error radius
  of the rounding boundary that a power of the base (`1`, `10`, `0.1`, …) shares with its
  neighbor toward zero. `ErrorBounds::error_bounds`, which the Ziv loop takes as the set of
  values rounding to a candidate, used `ulp` for both gaps around a value, but below `B^e` the
  floats are spaced `ulp/B` apart: the preimage of a power of the base reached `(B − 1)` ulps
  past that boundary under the directed modes and `(B − 1)/2` ulps under the nearest ones, and
  a ball straddling the true boundary was certified instead of retried. Most noticeable at a
  precision of one or two digits. Each gap is now taken from the neighbor it leads to.
- `error_bounds` under `HalfEven` had the tie rule the other way round: the two midpoints belong
  to the value whose `precision`-digit significand is even, which was tested as odd and read off
  the stored significand. Only a ball ending exactly on a midpoint was affected.
- `exp` of an argument with `|x| < B^(-p)/16` — the value is `1` plus a residual below half an
  ulp — is settled by the rounding mode directly: `1`, or the neighbor of `1` the residual
  points to. The Ziv loop could not certify it — its ball around `1` is symmetric, while under a
  directed mode the preimage of `1` and of either neighbor is one-sided — and kept retrying at
  a doubling working precision: `exp(-2^(-2^16))` took ten seconds under `Up`, and a larger exponent never
  finished, in every mode but the nearest ones.
- `exp` and `exp_m1` no longer divide the argument by `ln B` when `|x| < ½`, where the quotient
  is 0 or −1 by the sign alone: the division aligned `x` with `ln B` digit for digit and ran out
  of memory from about `2^(-2^40)` on. The overflow probe and a series power below the exponent
  range are handled the same way, and `erfcx` of so small an argument is `1` instead of an
  underflow error.
