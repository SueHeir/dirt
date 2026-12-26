//! Per-atom clump data, which also carries the rigid bodies through a checkpoint.

use std::any::Any;

use soil_core::{apply_permutation_in_place, AtomData, AtomDataRegistrationError};

use crate::{MultisphereBody, MultisphereBodyStore};

/// Values in the row of an atom that carries no body.
const ROW: usize = 4;

/// Per-atom clump membership and body-frame offset data.
///
/// Every atom gets these fields. For atoms not in a clump, `body_id` is 0.
/// Sub-spheres store their body-frame offset for position reconstruction.
#[derive(Clone, Default)]
pub struct ClumpAtom {
    /// Body ID this atom belongs to (0 = not in a clump).
    /// Encoded as f64 for AtomData compatibility; use as u32.
    pub body_id: Vec<f64>,

    /// Local offset from body COM in body frame [x, y, z].
    pub body_offset: Vec<[f64; 3]>,

    /// Packed bodies by row in ascending order; filled only while a checkpoint is written or read.
    bodies: Vec<(usize, Vec<f64>)>,

    /// Whether a checkpoint supplied the rows.
    unpacked: bool,
}

impl ClumpAtom {
    /// Creates an empty `ClumpAtom` column with no per-atom entries.
    pub fn new() -> Self {
        Self::default()
    }

    /// Attaches each body to the first of its local sub-spheres, for the next checkpoint.
    pub(crate) fn attach_bodies(&mut self, nlocal: usize, store: &MultisphereBodyStore) {
        self.bodies.clear();
        let mut attached = vec![false; store.bodies.len()];
        for (row, &id) in self.body_id[..nlocal].iter().enumerate() {
            let Some(index) = store.map(id as u32).filter(|&index| !attached[index]) else {
                continue;
            };
            attached[index] = true;
            let mut packed = Vec::new();
            store.bodies[index].pack(&mut packed);
            self.bodies.push((row, packed));
        }
    }

    /// Detaches the bodies once the checkpoint is written.
    pub(crate) fn detach_bodies(&mut self) {
        self.bodies.clear();
    }

    /// Takes the bodies that came with a checkpoint, or `None` if none was loaded.
    pub(crate) fn take_checkpoint_bodies(&mut self) -> Option<Vec<MultisphereBody>> {
        let bodies = std::mem::take(&mut self.bodies);
        std::mem::take(&mut self.unpacked).then(|| {
            let bodies = bodies.iter();
            bodies.map(|(_, b)| MultisphereBody::unpack(b).0).collect()
        })
    }
}

impl AtomData for ClumpAtom {
    fn as_any(&self) -> &dyn Any {
        self
    }

    fn as_any_mut(&mut self) -> &mut dyn Any {
        self
    }

    fn snapshot(&self) -> Box<dyn AtomData> {
        Box::new(self.clone())
    }

    fn len(&self) -> usize {
        self.body_id.len()
    }

    fn validate_rows(&self, expected: usize) -> Result<(), AtomDataRegistrationError> {
        for actual in [self.body_id.len(), self.body_offset.len()] {
            if actual != expected {
                return Err(AtomDataRegistrationError::RowCountMismatch {
                    type_name: std::any::type_name::<Self>(),
                    expected,
                    actual,
                });
            }
        }
        Ok(())
    }

    unsafe fn push_default(&mut self) {
        self.body_id.push(0.0);
        self.body_offset.push([0.0; 3]);
    }

    unsafe fn truncate(&mut self, n: usize) {
        self.body_id.truncate(n);
        self.body_offset.truncate(n);
    }

    unsafe fn swap_remove(&mut self, i: usize) {
        self.body_id.swap_remove(i);
        self.body_offset.swap_remove(i);
    }

    /// Wire format: `[body_id, offset[3]]`, or `[-body_id, offset[3], count, body × count]` for
    /// a row that carries its body.
    fn pack(&self, i: usize, buf: &mut Vec<f64>) {
        let body = self.bodies.binary_search_by_key(&i, |(row, _)| *row);
        buf.push(if body.is_ok() { -1.0 } else { 1.0 } * self.body_id[i]);
        buf.extend_from_slice(&self.body_offset[i]);
        if let Ok(body) = body {
            let packed = &self.bodies[body].1;
            buf.push(packed.len() as f64);
            buf.extend_from_slice(packed);
        }
    }

    unsafe fn unpack(&mut self, buf: &[f64]) -> usize {
        self.unpacked = true;
        self.body_id.push(buf[0].abs());
        self.body_offset.push([buf[1], buf[2], buf[3]]);
        if buf[0] >= 0.0 {
            return ROW;
        }
        let end = ROW + 1 + buf[ROW] as usize;
        self.bodies
            .push((self.body_id.len() - 1, buf[ROW + 1..end].to_vec()));
        end
    }

    unsafe fn apply_permutation(&mut self, perm: &[usize], n: usize) {
        // SAFETY: the caller upholds the same contract.
        unsafe { self.apply_permutation_with_scratch(perm, n, &mut Vec::new()) };
    }

    unsafe fn apply_permutation_with_scratch(
        &mut self,
        perm: &[usize],
        n: usize,
        visited: &mut Vec<bool>,
    ) {
        apply_permutation_in_place(&mut self.body_id, perm, n, visited);
        apply_permutation_in_place(&mut self.body_offset, perm, n, visited);
    }

    fn pack_forward(&self, i: usize, buf: &mut Vec<f64>) {
        buf.push(self.body_id[i]);
        buf.extend_from_slice(&self.body_offset[i]);
    }

    fn unpack_forward(&mut self, i: usize, buf: &[f64]) -> usize {
        self.body_id[i] = buf[0];
        self.body_offset[i] = [buf[1], buf[2], buf[3]];
        ROW
    }

    fn forward_comm_size(&self) -> usize {
        ROW
    }
}
