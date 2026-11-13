//! Structural analysis for SolidCraft: 3D frames (members, springs, supports, loads, load
//! combinations) solved by the direct stiffness method, a port of PyNite 3.2.1.
//!
//! PyNite's directions, local axes and signs are kept: axial force is positive in compression.
//! Units are N, mm, MPa (N/mm²) and N·mm. The crate has no workspace dependencies; every input is
//! checked ([`Model::validate`]) and every size is capped ([`MAX_NODES`], …): a bad model is a
//! [`StructError`], never a panic.
//!
//! PyNite is licensed under the MIT License:
//!
//! Copyright (c) 2018 D. Craig Brinck
//!
//! Permission is hereby granted, free of charge, to any person obtaining a copy
//! of this software and associated documentation files (the "Software"), to deal
//! in the Software without restriction, including without limitation the rights
//! to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
//! copies of the Software, and to permit persons to whom the Software is
//! furnished to do so, subject to the following conditions:
//!
//! The above copyright notice and this permission notice shall be included in all
//! copies or substantial portions of the Software.
//!
//! THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
//! IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
//! FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
//! AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
//! LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
//! OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
//! SOFTWARE.
#![deny(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::unimplemented, clippy::todo, clippy::unreachable)]
#![forbid(unsafe_code)]

mod error;
#[allow(dead_code)] // used by the assembler (Task 5)
mod fer;
mod geom;
#[allow(dead_code)] // used by the assembler (Task 3)
mod member;
mod model;
#[allow(dead_code)] // used by the assembler (Task 5)
mod rcm;
#[allow(dead_code)] // used by the assembler (Task 5)
mod skyline;
#[allow(dead_code)] // used by the assembler (Task 3)
mod spring;
mod validate;

pub use error::{FreeMotion, StructError};
pub use model::*;
