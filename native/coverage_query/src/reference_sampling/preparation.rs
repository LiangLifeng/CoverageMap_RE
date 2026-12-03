//! Fused reference candidate summaries and compact, ordered mate membership.
//!
//! This module owns no NPZ data and persists nothing to disk. Validation
//! populates it in the same pass that validates CSR and computes unit bases.
//! A single active Prepared handle materializes exact ordered row indices.
//! Every resident bitmap byte is charged to the sampling workspace.
use super::{checked_add, checked_mul, reserve, narrow, CandidateIds, IntArray, Prepared, Result};
use std::{mem::align_of, slice};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Summary {
    count: usize,
    available: u64,
    min_mass: u64,
}
impl Summary {
    const EMPTY: Self = Self { count: 0, available: 0, min_mass: u64::MAX };
    // The caller has checked the total geometry mass against i64::MAX and
    // validated a nonempty CSR row. Each side is a subset of that total.
    #[inline]
    fn record(&mut self, mass: u64) {
        self.count += 1;
        self.available += mass;
        self.min_mass = self.min_mass.min(mass);
    }
}

pub(super) struct FusedCandidates {
    units: usize,
    mask: u32,
    roles: IntArray,
    summaries: [Summary; 3],
    members: [Option<Vec<u64>>; 2],
}
impl FusedCandidates {
    pub(super) fn new(units: usize, mask: u32, roles: IntArray,
                      budget: usize) -> Result<Self> {
        if mask & !7 != 0 { return Err("invalid candidate side mask".into()); }
        roles.check()?;
        if roles.len != units { return Err("invalid mate-side dimensions".into()); }
        let mut result = Self {
            units, mask, roles, summaries: [Summary::EMPTY; 3],
            members: [None, None],
        };
        let words = checked_add(units, 63)? / 64;
        let sides = ((mask >> 1) & 3).count_ones() as usize;
        // Keep the optional membership cache small; never replace the old
        // single-worker admission with an unconditional extra allocation.
        // If the bitmaps do not fit, still collect summaries in the same pass.
        let bytes = checked_mul(checked_mul(words, sides)?, 8)?;
        if sides > 0 && bytes <= budget / 8 {
            for side in 1..=2 {
                if mask & (1 << side) == 0 { continue; }
                let Ok(mut bits) = reserve::<u64>(words) else {
                    result.clear_members();
                    break;
                };
                bits.resize(words, 0u64);
                result.members[side-1] = Some(bits);
            }
            if result.bitmap_bytes()? > budget / 8 { result.clear_members(); }
        }
        Ok(result)
    }
    #[inline]
    pub(super) fn record(&mut self, row: usize, side: usize, mass: u64) {
        if self.mask & 1 != 0 { self.summaries[0].record(mass); }
        if side > 0 && self.mask & (1 << side) != 0 {
            self.summaries[side].record(mass);
            if let Some(bits) = &mut self.members[side-1] {
                bits[row >> 6] |= 1u64 << (row & 63);
            }
        }
    }
    pub(super) fn bitmap_bytes(&self) -> Result<usize> {
        let mut bytes = 0;
        for bits in self.members.iter().flatten() {
            bytes = checked_add(bytes, checked_mul(bits.capacity(), 8)?)?;
        }
        Ok(bytes)
    }
    pub(super) fn clear_members(&mut self) {
        self.members = [None, None];
    }

    // The fallback reads only the already-validated role buffer. Dispatch on
    // dtype once rather than calling IntArray::get for every read unit.
    fn visit_typed<T: Copy + PartialEq>(roles: IntArray, side: T,
                                        emit: &mut impl FnMut(usize) -> Result<()>) -> Result<()> {
        if roles.len == 0 { return Ok(()); }
        if roles.address % align_of::<T>() != 0 {
            return Err("unaligned mate-side buffer".into());
        }
        let values = unsafe { slice::from_raw_parts(roles.address as *const T, roles.len) };
        for (i, &value) in values.iter().enumerate() {
            if value == side { emit(i)?; }
        }
        Ok(())
    }
    fn visit(&self, side: usize, mut emit: impl FnMut(usize) -> Result<()>) -> Result<()> {
        if let Some(bits) = &self.members[side-1] {
            for (word, &stored) in bits.iter().enumerate() {
                let mut mask = stored;
                while mask != 0 {
                    let i = word * 64 + mask.trailing_zeros() as usize;
                    if i >= self.units { return Err("invalid membership padding bit".into()); }
                    emit(i)?;
                    mask &= mask - 1;
                }
            }
            return Ok(());
        }
        let roles = self.roles;
        macro_rules! visit {
            ($ty:ty) => { Self::visit_typed::<$ty>(roles, side as $ty, &mut emit) };
        }
        match roles.code {
            1 => visit!(u8), -1 => visit!(i8),
            2 => visit!(u16), -2 => visit!(i16),
            4 => visit!(u32), -4 => visit!(i32),
            8 => visit!(u64), -8 => visit!(i64),
            _ => Err("unsupported mate-side dtype".into()),
        }
    }
    pub(super) fn materialize(&mut self, roles: IntArray, side: i32,
                              target: u64, budget: usize) -> Result<Prepared> {
        roles.check()?;
        if roles.address != self.roles.address || roles.len != self.roles.len
            || roles.code != self.roles.code {
            return Err("prepared geometry belongs to another mate-side buffer".into());
        }
        if !matches!(side, 0 | 1 | 2) || self.mask & (1 << side) == 0 {
            return Err("mate side was not requested during geometry preparation".into());
        }
        let side = side as usize;
        let summary = self.summaries[side];
        let mut result = Prepared {
            ids: CandidateIds::All(self.units),
            units: self.units, count: summary.count, available: summary.available,
            min_mass: summary.min_mass, resident_bytes: self.bitmap_bytes()?,
        };
        // Include one active permutation, its evidence buffers and the
        // candidate index; if necessary evict optional bitmaps first.
        let index_bytes = if side == 0 { 0 } else {
            checked_mul(summary.count, result.width())?
        };
        let required = checked_add(index_bytes, result.worker_bytes(target)?)?;
        if required > budget {
            return Err("native sampling workspace cannot admit one exact draw; increase native memory budget".into());
        }
        if result.resident_bytes > budget - required {
            self.clear_members();
            result.resident_bytes = 0;
        }
        if side == 0 {
            if summary.count != self.units { return Err("invalid all-unit summary".into()); }
        } else if narrow(self.units) {
            let mut ids = reserve::<u32>(summary.count)?;
            self.visit(side, |i| {
                if ids.len() >= summary.count { return Err("candidate count changed".into()); }
                ids.push(i as u32);
                Ok(())
            })?;
            if ids.len() != summary.count { return Err("candidate count changed".into()); }
            result.ids = CandidateIds::Narrow(ids);
        } else {
            let mut ids = reserve::<u64>(summary.count)?;
            self.visit(side, |i| {
                if ids.len() >= summary.count { return Err("candidate count changed".into()); }
                ids.push(i as u64);
                Ok(())
            })?;
            if ids.len() != summary.count { return Err("candidate count changed".into()); }
            result.ids = CandidateIds::Wide(ids);
        }
        // Charge the allocator's actual retained capacity, not just lengths.
        if result.bytes()? > budget - result.worker_bytes(target)? {
            self.clear_members();
            result.resident_bytes = 0;
            if result.bytes()? > budget - result.worker_bytes(target)? {
                return Err("native candidate allocation exceeds workspace".into());
            }
        }
        Ok(result)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use super::super::MIB;

    fn view<T>(values: &[T], code: i32) -> IntArray {
        IntArray {address: values.as_ptr() as usize, len: values.len(), code}
    }
    fn ids(c: &Prepared) -> Vec<u64> {
        match &c.ids {
            CandidateIds::All(n) => (0..*n as u64).collect(),
            CandidateIds::Narrow(v) => v.iter().map(|&i| i as u64).collect(),
            CandidateIds::Wide(v) => v.clone(),
        }
    }
    #[test]
    fn bitmap_and_role_scan_match_exact_order_and_summary() {
        let roles: Vec<i16> = (0..193).map(|i| (i % 3) as i16).collect();
        let masses: Vec<u64> = (0..193).map(|i| i % 17 + 1).collect();
        let r = view(&roles, -2);
        for prep_budget in [0, 64*MIB] {
            let mut fused = FusedCandidates::new(roles.len(), 7, r, prep_budget).unwrap();
            for i in 0..roles.len() { fused.record(i, roles[i] as usize, masses[i]); }
            assert_eq!(fused.bitmap_bytes().unwrap() > 0, prep_budget != 0);
            for side in 0..=2 {
                let oracle = Prepared::new(view(&masses, 8), r, side, 64*MIB).unwrap();
                let c = fused.materialize(r, side, 100, 64*MIB).unwrap();
                assert_eq!(ids(&c), ids(&oracle));
                assert_eq!((c.count,c.available,c.min_mass),
                           (oracle.count,oracle.available,oracle.min_mass));
            }
        }
    }
    #[test]
    fn boundary_sizes_and_all_only_have_no_mate_cache() {
        for n in [0usize,1,63,64,65,127,128,129,193] {
            let roles: Vec<u8> = (0..n).map(|i| (i%3) as u8).collect();
            let masses: Vec<u64> = (0..n).map(|i| (i%7 + 1) as u64).collect();
            let r = view(&roles,1);
            for mask in [0u32,1,2,4,6,7] {
                let mut p = FusedCandidates::new(n,mask,r,64*MIB).unwrap();
                for i in 0..n { p.record(i,roles[i] as usize,masses[i]); }
                if mask & 6 == 0 { assert_eq!(p.bitmap_bytes().unwrap(),0); }
                for side in 0..=2 {
                    if mask & (1 << side) == 0 {
                        assert!(p.materialize(r,side,1,64*MIB).is_err());
                    } else {
                        let c = p.materialize(r,side,1,64*MIB).unwrap();
                        let oracle = Prepared::new(view(&masses,8),r,side,64*MIB).unwrap();
                        assert_eq!(ids(&c),ids(&oracle));
                        assert_eq!((c.count,c.available,c.min_mass),
                                   (oracle.count,oracle.available,oracle.min_mass));
                    }
                }
            }
        }
    }

    #[test]
    fn fallback_all_integer_role_widths() {
        let masses = [2u64,4,7,1,2];
        macro_rules! check {
            ($ty:ty,$code:expr) => {{
                let roles = [2 as $ty,0,1,2,1];
                let r=view(&roles,$code);
                let mut p=FusedCandidates::new(5,6,r,0).unwrap();
                for i in 0..5 { p.record(i,roles[i] as usize,masses[i]); }
                for side in 1..=2 {
                    let c=p.materialize(r,side,1,64*MIB).unwrap();
                    let old=Prepared::new(view(&masses,8),r,side,64*MIB).unwrap();
                    assert_eq!(ids(&c),ids(&old));
                    assert_eq!((c.count,c.available,c.min_mass),(old.count,old.available,old.min_mass));
                }
            }};
        }
        check!(i8,-1); check!(u8,1);
        check!(i16,-2); check!(u16,2);
        check!(i32,-4); check!(u32,4);
        check!(i64,-8); check!(u64,8);
    }

    #[test]
    fn evict_optional_membership_to_admit_a_draw() {
        let roles = [1u8; 129];
        let r = view(&roles, 1);
        let mut fused = FusedCandidates::new(roles.len(), 6, r, 64*MIB).unwrap();
        for i in 0..roles.len() { fused.record(i, 1, 10); }
        let c = fused.materialize(r, 1, 10, 64*MIB).unwrap();
        let budget = 129*4 + c.worker_bytes(10).unwrap();
        drop(c);
        assert!(fused.bitmap_bytes().unwrap() > 0);
        let c = fused.materialize(r, 1, 10, budget).unwrap();
        assert_eq!(fused.bitmap_bytes().unwrap(), 0);
        assert_eq!(c.resident_bytes, 0);
        assert_eq!(c.workers(10,budget,8).unwrap(),1);
        assert_eq!(c.count,129);
        let empty = fused.materialize(r,2,10,64*MIB).unwrap();
        assert_eq!((empty.count,empty.available,empty.min_mass),(0,0,u64::MAX));
        assert!(fused.materialize(r,0,10,64*MIB).is_err());
    }
}
