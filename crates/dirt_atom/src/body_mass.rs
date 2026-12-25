//! Whole-body mass of clump spheres, which sets their contact damping.

use std::any::Any;

use soil_core::{apply_permutation_in_place, Atom, AtomData, AtomDataRegistrationError};

use crate::DemAtom;

/// Mass of the rigid body that each atom belongs to, or 0 for an independent sphere.
///
/// `Atom::mass` of a clump sphere is only its share of the body mass. `ClumpPlugin` registers
/// this column, so runs without clumps do not carry it. Migration, sorting and ghost creation
/// move it with the atom. Checkpoints leave it out, which keeps their format unchanged;
/// [`BodyMass::sum_shares`] restores it.
#[derive(Clone, Default)]
pub struct BodyMass {
    /// Body mass of each atom (kg).
    pub mass: Vec<f64>,
}

impl BodyMass {
    /// Sets the body mass of every local atom to the sum of the local shares of its body.
    pub fn sum_shares(&mut self, atoms: &Atom, dem: &DemAtom) {
        let nlocal = atoms.nlocal() as usize;
        self.mass[..nlocal].fill(0.0);
        let mut spheres: Vec<usize> = (0..nlocal).filter(|&i| dem.body_id[i] > 0.0).collect();
        // Adding in tag order makes the sum independent of the atom order.
        spheres.sort_unstable_by_key(|&i| (dem.body_id[i] as u32, atoms.tag[i]));
        for body in spheres.chunk_by(|&i, &j| dem.body_id[i] == dem.body_id[j]) {
            let mass = body.iter().map(|&i| atoms.mass[i] as f64).sum();
            for &i in body {
                self.mass[i] = mass;
            }
        }
    }

    /// Returns the body mass of atom `i`, or `None` for an independent sphere.
    #[inline]
    pub fn get(&self, i: usize) -> Option<f64> {
        Some(self.mass[i]).filter(|&mass| mass > 0.0)
    }
}

/// Mass that atom `i` contributes to contact damping: the whole body for a clump sphere.
#[inline]
pub fn damping_mass(atoms: &Atom, bodies: Option<&BodyMass>, i: usize) -> f64 {
    bodies
        .and_then(|bodies| bodies.get(i))
        .unwrap_or(atoms.mass[i] as f64)
}

/// Reduced mass that damps a contact between atoms `i` and `j`; see [`damping_mass`].
#[inline]
pub fn reduced_damping_mass(atoms: &Atom, bodies: Option<&BodyMass>, i: usize, j: usize) -> f64 {
    let inverse = |i: usize| match bodies.and_then(|bodies| bodies.get(i)) {
        Some(mass) => 1.0 / mass,
        None if atoms.inv_mass[i] as f64 > 0.0 => atoms.inv_mass[i] as f64,
        None => 1.0 / atoms.mass[i] as f64,
    };
    1.0 / (inverse(i) + inverse(j))
}

impl AtomData for BodyMass {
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
        self.mass.len()
    }

    fn validate_rows(&self, expected: usize) -> Result<(), AtomDataRegistrationError> {
        if self.mass.len() == expected {
            return Ok(());
        }
        Err(AtomDataRegistrationError::RowCountMismatch {
            type_name: std::any::type_name::<Self>(),
            expected,
            actual: self.mass.len(),
        })
    }

    unsafe fn push_default(&mut self) {
        self.mass.push(0.0);
    }

    unsafe fn truncate(&mut self, n: usize) {
        self.mass.truncate(n);
    }

    unsafe fn swap_remove(&mut self, i: usize) {
        self.mass.swap_remove(i);
    }

    fn pack(&self, i: usize, buf: &mut Vec<f64>) {
        buf.push(self.mass[i]);
    }

    unsafe fn unpack(&mut self, buf: &[f64]) -> usize {
        self.mass.push(buf[0]);
        1
    }

    unsafe fn apply_permutation(&mut self, perm: &[usize], n: usize) {
        apply_permutation_in_place(&mut self.mass, perm, n, &mut Vec::new());
    }

    fn in_restart_buffers(&self) -> bool {
        false
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use soil_core::{AtomDataRegistry, ParticleStore, Real};

    /// `(body id, share)` of each atom; body 0 marks an independent sphere.
    const SPHERES: [(f64, f64); 6] = [
        (0.0, 7.0),
        (1.0, 0.1),
        (1.0, 0.2),
        (1.0, 0.3),
        (2.0, 5.0),
        (2.0, 6.0),
    ];

    fn spheres(shares: &[(f64, f64)]) -> (Atom, AtomDataRegistry) {
        let mut atoms = Atom::new();
        let mut registry = AtomDataRegistry::new();
        registry.register_for_atoms(DemAtom::new(), &atoms).unwrap();
        registry
            .register_for_atoms(BodyMass::default(), &atoms)
            .unwrap();
        for (i, &(body, share)) in shares.iter().enumerate() {
            ParticleStore::new(&mut atoms, &registry)
                .push_default_local(i as u64 + 1)
                .unwrap();
            atoms.tag[i] = i as u32;
            atoms.mass[i] = share as Real;
            atoms.inv_mass[i] = (1.0 / share) as Real;
            registry.expect_mut::<DemAtom>("test").body_id[i] = body;
        }
        (atoms, registry)
    }

    fn sum_shares(atoms: &Atom, registry: &AtomDataRegistry) {
        let dem = registry.expect::<DemAtom>("test");
        let mut bodies = registry.expect_mut::<BodyMass>("test");
        bodies.sum_shares(atoms, &dem);
    }

    #[test]
    fn body_mass_follows_a_sorted_atom_and_does_not_depend_on_the_order() {
        let (mut atoms, registry) = spheres(&SPHERES);
        sum_shares(&atoms, &registry);
        let mass = registry.expect::<BodyMass>("test").mass.clone();
        assert_eq!(mass[0], 0.0);
        assert!((mass[1] - 0.6).abs() < 4.0 * Real::EPSILON as f64);
        assert_eq!(mass[4..], [11.0, 11.0]);

        ParticleStore::new(&mut atoms, &registry)
            .apply_permutation(&[3, 5, 0, 2, 4, 1], &mut Vec::new())
            .unwrap();
        let expected: Vec<f64> = atoms.tag.iter().map(|&tag| mass[tag as usize]).collect();
        assert_eq!(registry.expect::<BodyMass>("test").mass, expected);
        sum_shares(&atoms, &registry);
        assert_eq!(registry.expect::<BodyMass>("test").mass, expected);
    }

    #[test]
    fn checkpoints_do_not_hold_the_body_mass() {
        let (_, registry) = spheres(&SPHERES);
        assert_eq!(registry.pack_all_for_restart(SPHERES.len()).len(), 1);
    }

    #[test]
    fn independent_spheres_keep_their_reduced_mass_bit_for_bit() {
        let (atoms, registry) = spheres(&[(0.0, 0.3), (0.0, 0.7)]);
        let bodies = registry.expect::<BodyMass>("test");
        let expected = 1.0 / (atoms.inv_mass[0] as f64 + atoms.inv_mass[1] as f64);
        for bodies in [None, Some(&*bodies)] {
            assert_eq!(reduced_damping_mass(&atoms, bodies, 0, 1), expected);
            assert_eq!(damping_mass(&atoms, bodies, 1), atoms.mass[1] as f64);
        }
    }
}
