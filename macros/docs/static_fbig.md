Create an arbitrary precision float number ([dashu_float::FBig]), with base 2 rounding towards zero, as a static reference.

The syntax of this macro is the same as the [fbig!][crate::fbig!], but the macro generates a **reference to** a immutable static `FBig` instance. Due to the limitation of const generics, the generated `FBig` instance will take as much as 4x (static) memory as a normal one, to support cross-platform definitions.

The static instance is the number that [fbig!][crate::fbig!] creates, whatever the size of the literal: its precision is determined by the length of digits in the input literal.

```rust
# use dashu_macros::{fbig, static_fbig};
# use dashu_float::FBig;
static A: &FBig = static_fbig!(0x1234p-4);
static B: &FBig = static_fbig!(0x123456789p-4);
assert_eq!(*A, fbig!(0x1234p-4));
assert_eq!(*B, fbig!(0x123456789p-4));
assert_eq!((A.precision(), B.precision()), (16, 36));
```
