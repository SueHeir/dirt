//! Storage of [`DemAtom`] rows, which also carry the insertion record through a checkpoint.

use std::any::Any;

use soil_core::{apply_permutation_in_place, AtomData, AtomDataRegistrationError};

use crate::DemAtom;

/// Values of one row without an insertion record.
const ROW: usize = 17;

/// Insertion record that travels with the first row of a checkpoint.
#[derive(Clone, Default)]
pub(crate) struct CheckpointRecord {
    /// Set only while a checkpoint is written.
    outgoing: Vec<f64>,
    /// Record of the loaded rows; empty if they had none.
    loaded: Option<Vec<f64>>,
}

impl DemAtom {
    /// Lets the first row of the next checkpoint carry `record`, which must not be empty.
    pub(crate) fn attach_record(&mut self, record: Vec<f64>) {
        self.record.outgoing = record;
    }

    /// Removes the record after the checkpoint is written.
    pub(crate) fn detach_record(&mut self) {
        self.record.outgoing.clear();
    }

    /// Whether rows have come from a checkpoint or another rank.
    pub(crate) fn was_loaded(&self) -> bool {
        self.record.loaded.is_some()
    }

    /// Takes the record of a loaded checkpoint; `None` if no row was loaded.
    pub(crate) fn take_loaded_record(&mut self) -> Option<Vec<f64>> {
        self.record.loaded.take()
    }
}

/// Runs `$body` for every per-atom column in wire order.
macro_rules! for_each_column {
    ($dem:expr, |$column:ident| $body:expr) => {{
        let dem = $dem;
        for_each_column!(@ dem, $column, $body,
            radius density inv_inertia quaternion omega ang_mom torque body_id);
    }};
    (@ $dem:ident, $column:ident, $body:expr, $($field:ident)*) => {
        $({ let $column = &mut $dem.$field; $body; })*
    };
}

impl AtomData for DemAtom {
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
        self.radius.len()
    }

    fn validate_rows(&self, expected: usize) -> Result<(), AtomDataRegistrationError> {
        let rows = [
            self.radius.len(),
            self.density.len(),
            self.inv_inertia.len(),
            self.quaternion.len(),
            self.omega.len(),
            self.ang_mom.len(),
            self.torque.len(),
            self.body_id.len(),
        ];
        match rows.into_iter().find(|&actual| actual != expected) {
            None => Ok(()),
            Some(actual) => Err(AtomDataRegistrationError::RowCountMismatch {
                type_name: std::any::type_name::<Self>(),
                expected,
                actual,
            }),
        }
    }

    unsafe fn push_default(&mut self) {
        for_each_column!(self, |column| column.push(Default::default()));
    }

    unsafe fn truncate(&mut self, n: usize) {
        for_each_column!(self, |column| column.truncate(n));
    }

    unsafe fn swap_remove(&mut self, i: usize) {
        for_each_column!(self, |column| column.swap_remove(i));
    }

    /// Wire format: the 17 column values. In the first row of a checkpoint with an insertion
    /// record the radius is negative, and the length of the record and the record follow.
    fn pack(&self, i: usize, buf: &mut Vec<f64>) {
        let record = Some(&self.record.outgoing).filter(|record| i == 0 && !record.is_empty());
        let sign = if record.is_some() { -1.0 } else { 1.0 };
        buf.extend([sign * self.radius[i], self.density[i], self.inv_inertia[i]]);
        buf.extend(self.quaternion[i]);
        buf.extend(self.omega[i]);
        buf.extend(self.ang_mom[i]);
        buf.extend(self.torque[i]);
        buf.push(self.body_id[i]);
        if let Some(record) = record {
            buf.push(record.len() as f64);
            buf.extend(record);
        }
    }

    unsafe fn unpack(&mut self, buf: &[f64]) -> usize {
        self.radius.push(buf[0].abs());
        self.density.push(buf[1]);
        self.inv_inertia.push(buf[2]);
        self.quaternion.push([buf[3], buf[4], buf[5], buf[6]]);
        self.omega.push([buf[7], buf[8], buf[9]]);
        self.ang_mom.push([buf[10], buf[11], buf[12]]);
        self.torque.push([buf[13], buf[14], buf[15]]);
        self.body_id.push(buf[16]);
        let loaded = self.record.loaded.get_or_insert_default();
        if buf[0] >= 0.0 {
            return ROW;
        }
        let end = ROW + 1 + buf[ROW] as usize;
        *loaded = buf[ROW + 1..end].to_vec();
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
        for_each_column!(self, |column| apply_permutation_in_place(
            column, perm, n, visited
        ));
    }

    fn pack_forward(&self, i: usize, buf: &mut Vec<f64>) {
        buf.extend(self.omega[i]);
        buf.push(self.body_id[i]);
    }

    fn unpack_forward(&mut self, i: usize, buf: &[f64]) -> usize {
        self.omega[i] = [buf[0], buf[1], buf[2]];
        self.body_id[i] = buf[3];
        self.forward_comm_size()
    }

    fn forward_comm_size(&self) -> usize {
        4
    }

    fn pack_reverse(&self, i: usize, buf: &mut Vec<f64>) {
        buf.extend(self.torque[i]);
    }

    fn unpack_reverse(&mut self, i: usize, buf: &[f64]) -> usize {
        for (torque, part) in self.torque[i].iter_mut().zip(buf) {
            *torque += part;
        }
        self.reverse_comm_size()
    }

    fn reverse_comm_size(&self) -> usize {
        3
    }

    fn zero(&mut self, n: usize) {
        self.torque.resize(n, [0.0; 3]);
        self.torque[..n].fill([0.0; 3]);
    }
}
