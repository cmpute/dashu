//! Implement zeroize traits.

use crate::{cbig::CBig, repr::Context};
use dashu_float::round::Round;
use dashu_int::Word;
use zeroize::Zeroize;

impl<R: Round> Zeroize for Context<R> {
    #[inline]
    fn zeroize(&mut self) {
        self.0.zeroize();
    }
}

impl<R: Round, const B: Word> Zeroize for CBig<R, B> {
    #[inline]
    fn zeroize(&mut self) {
        self.re.zeroize();
        self.im.zeroize();
        self.context.zeroize();
    }
}
