Create an arbitrary precision float number ([dashu_float::DBig]), with base 10 rounding to the nearest, as a static reference.

The syntax of this macro is the same as the [dbig!][crate::dbig!], but the macro generates a **reference to** a immutable static `DBig` instance. Due to the limitation of const generics, the generated `DBig` instance will take as much as 4x (static) memory as a normal one, to support cross-platform definitions.

The static instance is the number that [dbig!][crate::dbig!] creates, whatever the size of the literal: its precision is determined by the length of digits in the input literal.

```rust
# use dashu_macros::{dbig, static_dbig};
# use dashu_float::DBig;
static A: &DBig = static_dbig!(12.34);
static B: &DBig = static_dbig!(12345678901234567890);
assert_eq!(*A, dbig!(12.34));
assert_eq!(*B, dbig!(12345678901234567890));
assert_eq!((A.precision(), B.precision()), (4, 20));
```
