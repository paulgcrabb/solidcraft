//! Structural analysis for SolidCraft: 3D frames (members, springs, supports, loads, load
//! combinations) solved by the direct stiffness method, a port of PyNite 3.2.1.
//!
//! PyNite's directions, local axes and signs are kept: axial force is positive in compression.
//! Units are N, mm, MPa (N/mm²) and N·mm. The crate has no workspace dependencies; every input is
//! checked ([`Model::validate`]) and every size is capped ([`MAX_NODES`], …): a bad model is a
//! [`StructError`], never a panic.
//!
//! Copyright (c) 2018 D. Craig Brinck
//!
//! Permission is hereby granted, free of charge, to any person obtaining a copy of PyNite and its
//! associated documentation files, to deal in it without restriction, including the rights to use,
//! copy, modify, merge, publish, distribute, sublicense, and/or sell copies, subject to the
//! following conditions: the above copyright notice and this permission notice shall be included
//! in all copies or substantial portions. THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF
//! ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
//! FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT.
#![deny(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::unimplemented, clippy::todo, clippy::unreachable)]
#![forbid(unsafe_code)]

mod error;
mod geom;
mod model;
mod validate;

pub use error::{FreeMotion, StructError};
pub use model::*;
