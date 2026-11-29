use crate::utils::{number, peel};
use clippy_utils::diagnostics::span_lint_and_help;
use rustc_hir::{Expr, ExprKind, Mutability};
use rustc_lint::{LateContext, LateLintPass};
use rustc_middle::ty;
use rustc_session::{declare_lint, declare_lint_pass};

declare_lint! {
    /// Detect a clone of a reference immediately consumed by `unsigned_abs`. The
    /// `UnsignedAbs` implementation on the reference type clones internally, so the
    /// outer clone copies only the reference itself. A clone on an owned receiver is
    /// not flagged: there it is the only copy, and on a field expression the direct
    /// call resolves to the by-value implementation and moves out of the borrow.
    pub REDUNDANT_CLONE_BEFORE_UNSIGNED_ABS,
    Warn,
    "a clone of a reference right before `unsigned_abs`"
}
declare_lint_pass!(RedundantClone => [REDUNDANT_CLONE_BEFORE_UNSIGNED_ABS]);

impl<'tcx> LateLintPass<'tcx> for RedundantClone {
    fn check_expr(&mut self, cx: &LateContext<'tcx>, expr: &'tcx Expr<'tcx>) {
        if expr.span.from_expansion() {
            return;
        }
        let ExprKind::MethodCall(abs_name, recv, [], _) = expr.kind else {
            return;
        };
        if abs_name.ident.name.as_str() != "unsigned_abs" {
            return;
        }
        let ExprKind::MethodCall(clone_name, inner, [], _) = peel(recv).kind else {
            return;
        };
        if clone_name.ident.name.as_str() != "clone" {
            return;
        }
        // only a clone of a (shared) reference is redundant
        let ty::Ref(_, _, Mutability::Not) = cx.typeck_results().expr_ty(inner).kind() else {
            return;
        };
        if number(cx, inner).is_none() {
            return;
        }
        span_lint_and_help(
            cx,
            REDUNDANT_CLONE_BEFORE_UNSIGNED_ABS,
            expr.span,
            "this clone copies only a reference; `unsigned_abs` on the reference clones internally",
            None,
            "remove the `.clone()` and call `unsigned_abs` on the reference directly",
        );
    }
}
