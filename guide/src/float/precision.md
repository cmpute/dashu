## What precision is

An `FBig<R, B>` value is stored as `significand × B^exponent`, together with a
`Context<R>` that carries two settings:

- **precision** — the maximum number of significant base-`B` digits the
  significand may keep;
- **rounding mode** — what happens to the digits that do not fit (see
  [Rounding](./rounding.md)).

`Context::new(p)` creates a context with precision `p`; `p == 0` means
**unlimited precision** (no cap at all). Read the current cap with
`FBig::precision()`:

```rust
use dashu_float::{Context, DBig, Repr};
use dashu_float::round::mode::HalfAway;

let context = Context::<HalfAway>::new(20);
let a = DBig::from_repr(Repr::new(1234.into(), -2), context);
assert_eq!(a.precision(), 20);
```

## Where the precision comes from at construction

Most constructors pick the precision for you, inferred from the input; only
the context-based ones let you set it explicitly:

| Constructor | Result precision |
|---|---|
| `from_parts(significand, exponent)` | Inferred — the exact number of significant base-`B` digits in `significand` (at least 1) |
| `from_parts_const(sign, significand, exponent, min_precision)` | Inferred, or `max(inferred, min_precision)` when `min_precision` is `Some` |
| `from_repr(repr, context)` | Taken directly from the given `Context` |
| `From<integer>` | Inferred from the significant digits of the input (a zero counts as one digit) |
| `FromStr`, and the literal macros `fbig!`, `dbig!`, … | The digits written: `"2.3450"` has precision 5, `"0.00"` has precision 3 |
| `TryFrom<f32>` / `TryFrom<f64>` | The number of mantissa bits of the input (a zero counts as one digit) |
| Constants (`ONE`, `ZERO`, …) | Unlimited (`Context::new(0)`) |
| `from_repr_const(repr, precision)` | As given, `0` meaning unlimited |
| `Context::new(p)` + `Context::max(lhs, rhs)` | The explicit knobs; `max` picks the higher precision of two contexts |

```rust
use core::str::FromStr;
use dashu_base::Sign;
use dashu_float::{Context, DBig};
use dashu_float::round::mode::Zero;

// from_parts: precision inferred from the significand
let a = DBig::from_parts(1234.into(), -2);   // 12.34
assert_eq!(a.precision(), 4);                // "1234" has 4 digits

// from_parts_const: max(inferred, min_precision)
let b = DBig::from_parts_const(Sign::Negative, 1234, -2, Some(6));
assert_eq!(b.precision(), 6);

// parsing infers the precision from the significant digits
assert_eq!(DBig::from_str("2.3450")?.precision(), 5);

// a written zero has the digits written, a zero from a number has one digit
assert_eq!(DBig::from_str("0.00")?.precision(), 3);
assert_eq!(DBig::from(0u8).precision(), 1);

// constants are unlimited
assert_eq!(DBig::ONE.precision(), 0);

// Context::max picks the higher precision
let c1 = Context::<Zero>::new(10);
let c2 = Context::<Zero>::new(50);
assert_eq!(Context::max(c1, c2).precision(), 50);
# Ok::<(), dashu_base::ParseError>(())
```

## How operators propagate precision

Binary arithmetic (`+`, `-`, `*`, `/`) computes the result context as
`Context::max(lhs.context, rhs.context)` — the **higher** precision wins, and
the result is rounded to it. Mixing a 2-digit and a 30-digit value yields a
30-digit result:

```rust
# use core::str::FromStr;
# use dashu_float::DBig;
let lo = DBig::from_str("2.0")?;
let hi = DBig::from_str("1.23456789012345678901234567890")?; // 30 digits
assert_eq!(lo.precision(), 2);
assert_eq!(hi.precision(), 30);

let sum = lo + hi;
assert_eq!(sum.precision(), 30); // the higher precision wins
# Ok::<(), dashu_base::ParseError>(())
```

Other rules worth knowing:

- `Sum` over an iterator is **correctly rounded**: the addends are accumulated
  exactly and rounded once, at the `max` precision over the addends, instead
  of folding with `+` (which rounds at every step and can drop small
  addends). `Product` is a plain fold.
- `with_precision(p)` explicitly re-rounds to `p` digits. Widening is always
  exact; shrinking rounds per the context's rounding mode and returns a
  `Rounded` wrapper reporting whether the rounding was `Exact` or `Inexact`
  (with the direction):

```rust
# use core::str::FromStr;
# use dashu_base::Approximation::*;
# use dashu_float::DBig;
use dashu_float::round::Rounding::*;

let a = DBig::from_str("2.345")?;
assert_eq!(a.precision(), 4);
assert_eq!(a.clone().with_precision(3), Inexact(DBig::from_str("2.35")?, AddOne));
assert_eq!(a.clone().with_precision(5), Exact(DBig::from_str("2.345")?));
# Ok::<(), dashu_base::ParseError>(())
```

## Where the precision of a result comes from

The rule behind the examples above: **a result inherits its precision from its
operands, whatever its value.** Zero makes this visible, because it has no digits
to count — the precision of a zero records where it came from:

| A zero that is … | has precision |
|---|---|
| written down: `from_str("0.00")`, `dbig!(0.00)` | the number of digits written: 3 |
| built from a number: `DBig::from(0)`, `from_parts(0, 5)`, `try_from(0.0)` | 1, the single digit `0` |
| the constant `DBig::ZERO`, or `from_repr_const(repr, 0)` | unlimited |
| the result of an operation: `x - x`, `x * DBig::ZERO`, `ln(1)`, `sin(0)` | the operands' precision, as for any other result |
| the result of rounding every digit away: `DBig::from_str("1.234e-10")?.round()` | 1, never less |

The last two rows are what keeps a chain of operations working. An exact zero or
one (`ln(1)`, `exp(0)`, `powi(x, 0)`, …) is still the result of an operation: it
carries the precision it was produced at, not the unlimited precision of the
constant.

```rust
# use core::str::FromStr;
# use dashu_float::{DBig, FBig, round::mode};
let x = DBig::from_str("1.000")?; // precision 4
let zero = x.ln(); // ln(1) is exactly 0
assert_eq!(zero, DBig::ZERO);
assert_eq!(zero.precision(), 4); // the precision of `x`, not of `DBig::ZERO`
assert_eq!(zero.sin().precision(), 4); // the next function has a precision to work with

let tiny = DBig::from_str("1.234e-10")?; // precision 4
assert_eq!(tiny.round(), DBig::ZERO);
assert_eq!(tiny.round().precision(), 1); // every digit was rounded away, one digit is kept

let b = FBig::<mode::Zero, 2>::from_str("1.10")?; // 1.5, with three bits of precision
assert_eq!(b.to_decimal().value().precision(), 1); // less than one decimal digit: one is kept
# Ok::<(), dashu_base::ParseError>(())
```

Rounding to an integer (`round`, `trunc`, `floor`, `ceil`) and `fract` lower the
precision by the number of digits they drop, but never below 1. Converting to another
base (`with_base`, `to_decimal`, `to_binary`) derives the new precision from the old
one the same way: never below 1, so three bits still give one decimal digit. So a
value with a finite precision never becomes a value with unlimited precision through
an operation. That matters because the precision of a result is what the *next*
operation rounds to, and division and the transcendental functions panic on an
unlimited-precision operand (see [Unlimited precision](#unlimited-precision)).

## Unlimited precision

A value carries unlimited precision only if it was obtained through one of three
explicit routes:

- the predefined constants (`FBig::ZERO`, `FBig::ONE`, `FBig::INFINITY`, …);
- `with_precision(0)` on an existing value, or an explicit constructor given an
  unlimited context, such as `from_repr(repr, Context::new(0))`;
- `from_repr_const(repr, 0)` in a `const` context, with the `0` written out.

In particular the default value of a variable and the identity of an empty
iterator (`sum` over no elements) hand out the constant `ZERO`, which is
unlimited. Every other constructor and every operation result has a finite
precision, and only a value that is already unlimited can produce an unlimited
result.

`Context::new(0)` (equivalently `with_precision(0)`) sets **unlimited**
precision: no cap on the significand, so `+`, `-`, and `*` are exact whenever
the true result is finitely representable in the base — e.g. `0.1 + 0.2` in
base 10 keeps full precision, and a product never loses a digit. A parsed
value is **not** unlimited by itself (its precision is the number of digits
written, see the table above), so lift the cap with `with_precision(0)` first:

```rust
# use core::str::FromStr;
# use dashu_float::DBig;
let a = DBig::from_str("0.1")?.with_precision(0).value();
let b = DBig::from_str("0.2")?.with_precision(0).value();
let c = a + b;                   // exact: 0.3
assert_eq!(c, DBig::from_str("0.3")?);
assert_eq!(c.precision(), 0);    // still unlimited

// exact product: 9 × 2 = 18 ...
let nine = DBig::from_str("9")?.with_precision(0).value();
let two = DBig::from_str("2")?.with_precision(0).value();
assert_eq!(nine * two, DBig::from_str("18")?);
// ... while the parsed 1-digit operands round the result to 1 digit
assert_eq!(DBig::from_str("9")? * DBig::from_str("2")?, DBig::from_str("2e1")?);
# Ok::<(), dashu_base::ParseError>(())
```

Caveats:

- **Not every operation works at unlimited precision.** Division (`/`,
  `inv`) and the transcendentals (`exp`, `ln`, `sin`, …, roots) need a finite
  target to round to, and **panic** on an unlimited-precision operand — there
  is no rounding mode that can produce an infinite significand. `ulp()` /
  `ulp_lb()` likewise panic (there is no fixed unit to report).
- The common pattern is to hold a value at unlimited precision (e.g. a
  constant, or a parsed value after `with_precision(0)`) and call
  `with_precision(p)` before a lossy operation:

```rust
# use core::str::FromStr;
# use dashu_float::DBig;
let x = DBig::from_str("3.1415926535897932384626433832795028841971")?
    .with_precision(0)
    .value();                            // unlimited
let r = x.with_precision(20).value();    // round to 20 significant digits
let y = r / DBig::from(2u8);             // division is now allowed
assert_eq!(y.precision(), 20);
# Ok::<(), dashu_base::ParseError>(())
```

## Complex numbers: shared precision

`CBig` mirrors `FBig` but stores the real and imaginary parts over a **single
shared `Context`** — so there is exactly one precision and one rounding mode,
and the two parts structurally cannot disagree (the uniform-precision
invariant).

- `CBig::from_parts(re, im)` takes the **higher** of the two parts' contexts:

```rust
# use core::str::FromStr;
# use dashu::complex::CBig;
# use dashu::float::DBig;
let re = DBig::from_str("1.234567890123456789")?; // 19 digits
let im = DBig::from_str("2.0")?;                  // 2 digits
let z = CBig::from_parts(re, im);
assert_eq!(z.precision(), 19);                    // the larger context wins
# Ok::<(), dashu_base::ParseError>(())
```

- `CBig::from_parts_const(...)` takes an explicit `precision` argument instead
  of inferring.
- Arithmetic between `CBig` values keeps the shared context; operations
  against plain `FBig` parts follow the same "higher wins" rule, and a
  `CBig` result is correctly rounded per component (see
  [Rounding](./rounding.md)).
