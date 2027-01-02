use crate::utils::{Number, number, peel, unborrow};
use clippy_utils::{diagnostics::span_lint_and_help, is_in_const_context, is_in_test};
use rustc_hir::{AssignOpKind, BinOpKind, Expr, ExprKind, UnOp};
use rustc_lint::{LateContext, LateLintPass};
use rustc_middle::ty;
use rustc_session::{declare_lint, impl_lint_pass};

declare_lint! {
    /// Detect a computed primitive integer that is converted to a Dashu integer only to be the
    /// right operand of `+`, `-`, `*` or `/`, all of which take the primitive directly. Literals
    /// and tests are skipped: `IBig::from(2)` is as clear as `2u8`, and tests keep their operator
    /// coverage between converted and primitive operands.
    pub REDUNDANT_BIG_CONVERSION,
    Warn,
    "a primitive integer is converted to a Dashu integer only for an operator that takes it directly"
}

declare_lint! {
    /// Detect a `UBig` that is converted to an `IBig` only to be an operand of an operator
    /// that takes the `UBig` directly: `+`, `-`, `*`, `/` and the bit operators with the `IBig`
    /// on the other side, `%` with the `IBig` on the left, and the compound assignments of an
    /// `IBig`. Left alone are `%` with the converted integer on the left (the mixed operator
    /// returns the unsigned type), an operator whose both operands are converted (one of the
    /// conversions is needed), and comparisons, which do not mix the types. Tests are skipped
    /// like `REDUNDANT_BIG_CONVERSION`.
    pub REDUNDANT_SIGNED_CONVERSION,
    Warn,
    "an unsigned Dashu integer is converted to a signed one only for an operator that takes it directly"
}

pub struct Conversion;
impl_lint_pass!(Conversion => [REDUNDANT_BIG_CONVERSION, REDUNDANT_SIGNED_CONVERSION]);

/// Whether the right operand of the operator can be a primitive integer with the result
/// unchanged: it is still the Dashu integer. (`%` and the bit operators return the primitive
/// instead, and no operator takes a Dashu integer on the right of a primitive.)
fn takes_primitive(op: BinOpKind) -> bool {
    matches!(op, BinOpKind::Add | BinOpKind::Sub | BinOpKind::Mul | BinOpKind::Div)
}

fn takes_primitive_assign(op: AssignOpKind) -> bool {
    matches!(
        op,
        AssignOpKind::AddAssign
            | AssignOpKind::SubAssign
            | AssignOpKind::MulAssign
            | AssignOpKind::DivAssign
    )
}

/// Whether the operator takes a `UBig` against an `IBig` and returns an `IBig` whichever
/// side the `UBig` is on.
fn mixes_unsigned(op: BinOpKind) -> bool {
    matches!(
        op,
        BinOpKind::Add
            | BinOpKind::Sub
            | BinOpKind::Mul
            | BinOpKind::Div
            | BinOpKind::BitAnd
            | BinOpKind::BitOr
            | BinOpKind::BitXor
    )
}

/// Whether the compound assignment of an `IBig` takes the `UBig` on the right directly (the
/// result stays the left operand): the mixing operators and `%`.
fn mixes_unsigned_assign(op: AssignOpKind) -> bool {
    matches!(
        op,
        AssignOpKind::AddAssign
            | AssignOpKind::SubAssign
            | AssignOpKind::MulAssign
            | AssignOpKind::DivAssign
            | AssignOpKind::RemAssign
            | AssignOpKind::BitAndAssign
            | AssignOpKind::BitOrAssign
            | AssignOpKind::BitXorAssign
    )
}

fn primitive_integer(cx: &LateContext<'_>, expr: &Expr<'_>) -> bool {
    matches!(cx.typeck_results().expr_ty(expr).peel_refs().kind(), ty::Int(_) | ty::Uint(_))
}

/// A literal, negated or not.
fn literal(expr: &Expr<'_>) -> bool {
    match expr.kind {
        ExprKind::Lit(_) => true,
        ExprKind::Unary(UnOp::Neg, inner) => matches!(inner.kind, ExprKind::Lit(_)),
        _ => false,
    }
}

/// The argument of `expr` when it is a call of `From::from` itself (`IBig::from`), whatever a
/// function of another name or crate is called; the integer it produces has the type of `expr`.
fn from_call<'tcx>(cx: &LateContext<'tcx>, expr: &'tcx Expr<'tcx>) -> Option<&'tcx Expr<'tcx>> {
    let ExprKind::Call(func, [argument]) = expr.kind else {
        return None;
    };
    let def = cx.typeck_results().type_dependent_def_id(func.hir_id)?;
    let path = cx.get_def_path(def);
    let path: Vec<_> = path.iter().map(|s| s.as_str()).collect();
    matches!(path.as_slice(), ["core", "convert", "From", "from"]).then_some(argument)
}

/// The Dashu integer that `expr` converts a computed primitive integer into, when `expr` is
/// nothing but conversions: `from`, `from_word` or `from_dword` of `dashu-int`, nested or not.
/// A literal primitive does not count: the operators cannot infer the type of a bare one, so
/// converting it is the clearer spelling.
fn converted_primitive<'tcx>(cx: &LateContext<'tcx>, expr: &'tcx Expr<'tcx>) -> Option<Number> {
    let expr = peel(expr);
    let target = number(cx, expr)?;
    // only the Dashu integers have the operators with primitives
    if !matches!(target, Number::Unsigned | Number::Signed) {
        return None;
    }
    let argument = match from_call(cx, expr) {
        Some(argument) => argument,
        None => {
            let ExprKind::Call(func, [argument]) = expr.kind else {
                return None;
            };
            // the conversions of `dashu-int`, whatever a function of another name is called
            let def = cx.typeck_results().type_dependent_def_id(func.hir_id)?;
            let path = cx.get_def_path(def);
            let path: Vec<_> = path.iter().map(|s| s.as_str()).collect();
            if !matches!(path.as_slice(), ["dashu_int", .., "from_word" | "from_dword"]) {
                return None;
            }
            argument
        }
    };
    let argument = unborrow(argument);
    // `IBig::from(UBig::from_dword(k))` is a chain: only where it starts matters
    if converted_primitive(cx, argument).is_some() {
        return Some(target);
    }
    (primitive_integer(cx, argument) && !literal(argument)).then_some(target)
}

/// Whether `expr` is nothing but `IBig::from` of a `UBig` (a chain that starts at a primitive
/// integer counts as well; the caller leaves it to `REDUNDANT_BIG_CONVERSION`).
fn converted_unsigned<'tcx>(cx: &LateContext<'tcx>, expr: &'tcx Expr<'tcx>) -> bool {
    let expr = peel(expr);
    number(cx, expr) == Some(Number::Signed)
        && from_call(cx, expr)
            .is_some_and(|argument| number(cx, unborrow(argument)) == Some(Number::Unsigned))
}

fn check_primitive_conversion<'tcx>(cx: &LateContext<'tcx>, lhs: &Expr<'_>, rhs: &'tcx Expr<'tcx>) {
    let Some(converted) = converted_primitive(cx, rhs) else {
        return;
    };
    // Both sides must be the same Dashu integer, the only one the operator is defined for
    if number(cx, lhs) != Some(converted) {
        return;
    }
    span_lint_and_help(
        cx,
        REDUNDANT_BIG_CONVERSION,
        rhs.span,
        "this primitive integer is converted to a Dashu integer only for the operator",
        None,
        "the operator takes the primitive integer directly",
    );
}

fn check_signed_conversion(cx: &LateContext<'_>, converted: &Expr<'_>) {
    span_lint_and_help(
        cx,
        REDUNDANT_SIGNED_CONVERSION,
        converted.span,
        "this unsigned integer is converted to a signed one only for the operator",
        None,
        "the operator takes the unsigned integer directly",
    );
}

/// The operand of `lhs op rhs` that is a `UBig` converted for an `IBig` the operator takes it
/// against directly, if any.
fn converted_signed_operand<'tcx>(
    cx: &LateContext<'tcx>,
    op: BinOpKind,
    lhs: &'tcx Expr<'tcx>,
    rhs: &'tcx Expr<'tcx>,
) -> Option<&'tcx Expr<'tcx>> {
    // the candidates (converted operand, other operand): both sides for the mixing
    // operators, the right one for `%`
    let candidates = [(rhs, lhs), (lhs, rhs)];
    let count = if mixes_unsigned(op) {
        2
    } else if op == BinOpKind::Rem {
        1
    } else {
        0
    };
    candidates[..count].iter().find_map(|&(converted, other)| {
        (
            // a chain that starts at a primitive is the other lint's
            converted_unsigned(cx, converted)
                && converted_primitive(cx, converted).is_none()
                && number(cx, other) == Some(Number::Signed)
                // both operands converted: one of the conversions is needed
                && !converted_unsigned(cx, other)
        )
        .then_some(converted)
    })
}
impl<'tcx> LateLintPass<'tcx> for Conversion {
    fn check_expr(&mut self, cx: &LateContext<'tcx>, expr: &'tcx Expr<'tcx>) {
        if expr.span.from_expansion() || is_in_const_context(cx) || is_in_test(cx.tcx, expr.hir_id)
        {
            return;
        }
        match expr.kind {
            ExprKind::Binary(op, lhs, rhs) => {
                if takes_primitive(op.node) {
                    check_primitive_conversion(cx, lhs, rhs);
                }
                if let Some(converted) = converted_signed_operand(cx, op.node, lhs, rhs) {
                    check_signed_conversion(cx, converted);
                }
            }
            ExprKind::AssignOp(op, lhs, rhs) => {
                if takes_primitive_assign(op.node) {
                    check_primitive_conversion(cx, lhs, rhs);
                }
                if mixes_unsigned_assign(op.node)
                    && converted_unsigned(cx, rhs)
                    && converted_primitive(cx, rhs).is_none()
                    && number(cx, lhs) == Some(Number::Signed)
                {
                    check_signed_conversion(cx, rhs);
                }
            }
            _ => {}
        }
    }
}
