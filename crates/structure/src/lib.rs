//! Structural analysis for SolidCraft: 3D frames (members, springs, supports, loads, load
//! combinations), quad shells and rectangular plates solved by the direct stiffness method, a port of PyNite 3.2.1.
//!
//! PyNite's directions, local axes and signs are kept: axial force is positive in compression.
//! Use consistent units (the crate has none; SolidCraft uses N, mm, MPa). The crate has no
//! workspace dependencies; every input is checked ([`Model::validate`]) and every size is capped
//! ([`MAX_NODES`], …): a bad model is a [`StructError`], never a panic.
//!
//! [`analyze`] solves every selected combination into [`Results`], which keeps a copy of the
//! analysed model; [`Results::member`], [`Results::quad`] and [`Results::plate`] then give the
//! internal forces along a member (local axes, along its flexible length) or at a point of a shell
//! (always its local axes; membrane results are stresses).
//!
//! Quads and plates keep PyNite's weak drilling spring, which holds each node's rotation about the
//! element's normal to ground: flat shells balance exactly, folded or warped shells carry a small
//! statics residual (about 4.4e-6 on a folded angle, against the 1e-6 limit), so
//! [`Settings::statics_is_error`] can refuse them (see [`Quad`] and [`Plate`]).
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

mod analysis;
mod assemble;
mod beam_seg;
mod eigen;
mod error;
mod fer;
mod geom;
mod member;
mod modal;
mod model;
mod plate;
mod pushover;
mod quad;
mod rcm;
mod results;
mod skyline;
mod spring;
mod stability;
mod validate;

pub use analysis::analyze;
pub use error::{FreeMotion, StructError};
pub use modal::{MAX_MODES, ModalSettings, Modes, modes};
pub use model::*;
pub use plate::PlateView;
pub use pushover::{Control, Hinge, MAX_RETRIES, MAX_STEPS, PushCurve, PushPoint, PushStatus, Pushover, PushoverSettings, pushover};
pub use quad::QuadView;
pub use results::*;
