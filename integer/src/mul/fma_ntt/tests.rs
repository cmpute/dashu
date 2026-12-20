//! Checks that exercise private plans and execution paths.
mod common;
mod eight;
mod plans;
mod runtime;
mod three_four;

use super::*;
use super::{
    crt8::*, field::*, garner::*, layout::memory_requirement_chunked_envelope, pack::*, plan::*,
};
use crate::memory::MemoryAllocation;
