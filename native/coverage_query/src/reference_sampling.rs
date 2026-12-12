//! Native reference geometry validation and exact NumPy-compatible sampling.
//! NPZ and metadata remain the existing external contract. Integer buffers
//! are borrowed only for the duration of a synchronous FFI call.
use super::{checked_add, checked_mul, guarded, input, output, Engine, Result, MIB};
use std::{ffi::c_void, ptr, slice, thread};
mod preparation;
use preparation::FusedCandidates;

#[repr(C)]
#[derive(Clone, Copy)]
pub struct IntArray {
    address: usize,
    len: usize,
    // Signed dtype: -1/-2/-4/-8; unsigned dtype: 1/2/4/8.
    code: i32,
}
impl IntArray {
    fn check(self) -> Result<()> {
        let width = self.code.unsigned_abs() as usize;
        if !matches!(width, 1 | 2 | 4 | 8)
            || self.len > isize::MAX as usize / width
            || (self.len != 0 && self.address == 0)
            || self.address.checked_add(self.len * width).is_none() {
            return Err("invalid native integer array".into());
        }
        Ok(())
    }
    #[inline]
    fn get(self, i: usize) -> Result<u64> {
        if i >= self.len { return Err("native array index out of range".into()); }
        let width = self.code.unsigned_abs() as usize;
        let p = (self.address + i * width) as *const u8;
        // The Python adapter owns native-endian, contiguous buffers and keeps
        // them alive and immutable until every worker has joined.
        let v = unsafe {
            match self.code {
                1 => *p as u64,
                2 => ptr::read_unaligned(p.cast::<u16>()) as u64,
                4 => ptr::read_unaligned(p.cast::<u32>()) as u64,
                8 => ptr::read_unaligned(p.cast::<u64>()),
                -1 => u64::try_from(*p.cast::<i8>()).map_err(|_| "negative integer metadata")?,
                -2 => u64::try_from(ptr::read_unaligned(p.cast::<i16>())).map_err(|_| "negative integer metadata")?,
                -4 => u64::try_from(ptr::read_unaligned(p.cast::<i32>())).map_err(|_| "negative integer metadata")?,
                -8 => u64::try_from(ptr::read_unaligned(p.cast::<i64>())).map_err(|_| "negative integer metadata")?,
                _ => return Err("unsupported integer dtype".into()),
            }
        };
        Ok(v)
    }
    unsafe fn u64_slice<'a>(self) -> Result<&'a [u64]> {
        if self.code != 8 || self.address % 8 != 0 {
            return Err("profile input must be aligned native u64".into());
        }
        if self.len == 0 { return Ok(&[]); }
        Ok(slice::from_raw_parts(self.address as *const u64, self.len))
    }
}

// Array order: starts, ends, indptr, source IDs, read counts, segment counts,
// fragment IDs, mate sides, and (for sampling only) derived unit bases.
fn validate_geometry(a: &[IntArray], genome: u64, masses: &mut [u64],
                     budget: usize) -> Result<u64> {
    validate_geometry_and_prepare(a, genome, masses, budget, None)
}

fn validate_geometry_and_prepare(a: &[IntArray], genome: u64, masses: &mut [u64],
                                 budget: usize, mut prepared: Option<&mut FusedCandidates>) -> Result<u64> {
    for &v in a { v.check()?; }
    if genome == 0 || a[0].len != a[1].len || a[2].len == 0 {
        return Err("invalid native geometry dimensions".into());
    }
    let n = a[2].len - 1;
    if masses.len() != n || a[3..8].iter().any(|v| v.len != n)
        || a[2].get(0)? != 0 || a[2].get(n)? != a[0].len as u64 {
        return Err("invalid native geometry pointers or metadata lengths".into());
    }
    let mut total = 0u64;
    let mut start = 0usize;
    let mut previous_source = None;
    let mut ordered = true;
    for (i, mass) in masses.iter_mut().enumerate() {
        let end = usize::try_from(a[2].get(i + 1)?).map_err(|_| "pointer overflow")?;
        if end <= start || end > a[0].len { return Err("invalid unit pointers".into()); }
        let mut bases = 0u64;
        for b in start..end {
            let (s, t) = (a[0].get(b)?, a[1].get(b)?);
            if s >= t || t > genome { return Err("invalid aligned block coordinates".into()); }
            bases = bases.checked_add(t - s).ok_or("unit mass overflow")?;
        }
        start = end;
        let source = a[3].get(i)?;
        if previous_source.map_or(false, |p| p >= source) { ordered = false; }
        previous_source = Some(source);
        let reads = a[4].get(i)?;
        let side = a[7].get(i)?;
        if reads == 0 || a[5].get(i)? < reads || side > 2 {
            return Err("invalid cached unit metadata".into());
        }
        a[6].get(i)?; // Reject negative fragment IDs.
        total = total.checked_add(bases).ok_or("total mass overflow")?;
        if total > i64::MAX as u64 { return Err("aligned-base total exceeds int64".into()); }
        *mass = bases;
        if let Some(p) = prepared.as_deref_mut() {
            p.record(i, side as usize, bases);
        }
    }
    // Sealed current archives are strictly ordered. Preserve the old acceptance
    // of arbitrary unique source order without changing the original arrays.
    if !ordered {
        let required = checked_mul(n, 8)?;
        if required > budget {
            return Err("unordered source-ID validation exceeds native workspace".into());
        }
        // Sorting a historical unordered archive is a temporary allocation.
        // Evict optional membership before sorting if its coexistence would
        // exceed the same budget; keep all fused summaries.
        if let Some(p) = prepared.as_deref_mut() {
            if p.bitmap_bytes()? > budget - required { p.clear_members(); }
        }
        let mut ids = Vec::new();
        ids.try_reserve_exact(n).map_err(|e| e.to_string())?;
        for i in 0..n { ids.push(a[3].get(i)?); }
        ids.sort_unstable();
        if ids.windows(2).any(|w| w[0] == w[1]) {
            return Err("duplicate source IDs in geometry".into());
        }
    }
    Ok(total)
}

enum CandidateIds {
    All(usize),
    Narrow(Vec<u32>),
    Wide(Vec<u64>),
}
pub struct Prepared {
    ids: CandidateIds,
    units: usize,
    count: usize,
    available: u64,
    min_mass: u64,
    // Optional fused membership still resident in the owning pool.
    resident_bytes: usize,
}
fn narrow(n: usize) -> bool { n.saturating_sub(1) <= u32::MAX as usize }
fn reserve<T>(n: usize) -> Result<Vec<T>> {
    let mut v = Vec::new();
    v.try_reserve_exact(n).map_err(|e| e.to_string())?;
    Ok(v)
}
impl Prepared {
    fn new(bases: IntArray, roles: IntArray, side: i32, budget: usize) -> Result<Self> {
        bases.check()?;
        roles.check()?;
        if bases.len != roles.len || !matches!(side, 0 | 1 | 2) {
            return Err("invalid candidate dimensions or mate side".into());
        }
        let n = bases.len;
        let mut count = 0usize;
        let mut available = 0u64;
        let mut min_mass = u64::MAX;
        for i in 0..n {
            if side != 0 && roles.get(i)? != side as u64 { continue; }
            let mass = bases.get(i)?;
            if mass == 0 { return Err("zero-mass sampling unit".into()); }
            available = available.checked_add(mass).ok_or("candidate mass overflow")?;
            min_mass = min_mass.min(mass);
            count += 1;
        }
        let width = if narrow(n) { 4 } else { 8 };
        if side != 0 && checked_mul(count, width)? > budget {
            return Err("candidate index exceeds native workspace".into());
        }
        let ids = if side == 0 {
            CandidateIds::All(n)
        } else if narrow(n) {
            let mut ids = reserve(count)?;
            for i in 0..n { if roles.get(i)? == side as u64 { ids.push(i as u32); } }
            CandidateIds::Narrow(ids)
        } else {
            let mut ids = reserve(count)?;
            for i in 0..n { if roles.get(i)? == side as u64 { ids.push(i as u64); } }
            CandidateIds::Wide(ids)
        };
        Ok(Self { ids, units: n, count, available, min_mass, resident_bytes: 0 })
    }
    fn width(&self) -> usize { if narrow(self.units) { 4 } else { 8 } }
    fn bytes(&self) -> Result<usize> {
        let index_bytes = match &self.ids {
            CandidateIds::All(_) => 0,
            CandidateIds::Narrow(v) => checked_mul(v.capacity(), 4)?,
            CandidateIds::Wide(v) => checked_mul(v.capacity(), 8)?,
        };
        checked_add(index_bytes, self.resident_bytes)
    }
    // All eligible masses are positive. The first target crossing cannot need
    // more than ceil(target / min_mass) selected units.
    fn prefix_bound(&self, target: u64) -> usize {
        if self.count == 0 || target == 0 { return 0; }
        let k = target / self.min_mass + (target % self.min_mass != 0) as u64;
        self.count.min(usize::try_from(k).unwrap_or(usize::MAX))
    }
    fn worker_bytes(&self, target: u64) -> Result<usize> {
        let perm = if target == 0 { 0 } else { checked_mul(self.count, self.width())? };
        // Selected IDs and temporary fragment IDs, plus worker stack/overhead.
        checked_add(checked_add(perm, checked_mul(self.prefix_bound(target), 16)?)?, 3*MIB)
    }
    fn workers(&self, target: u64, budget: usize, max_threads: usize) -> Result<usize> {
        let left = budget.checked_sub(self.bytes()?).ok_or("candidate workspace exhausted")?;
        let n = (left / self.worker_bytes(target)?).min(max_threads);
        if n == 0 { return Err("native sampling workspace cannot admit one exact draw; increase native memory budget".into()); }
        Ok(n)
    }
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct Job {
    state: usize,
    next32: usize,
    next64: usize,
    target: u64,
    tolerance: u64,
}
impl Job {
    fn check(self) -> Result<()> {
        if self.state == 0 || self.next32 == 0 || self.next64 == 0
            || self.target > i64::MAX as u64 || self.tolerance > i64::MAX as u64 {
            return Err("invalid PCG64 sampling job".into());
        }
        Ok(())
    }
}

#[repr(C)]
#[derive(Clone, Copy, Default)]
pub struct Evidence {
    profile: u64,
    units: u64,
    actual: u64,
    available: u64,
    reads: u64,
    fragments: u64,
    segments: u64,
    blocks: u64,
    sha256: [u8; 32],
}
struct Draw {
    ids: Vec<u64>,
    evidence: Evidence,
}
#[inline]
fn shuffle_range<T>(order: &mut [T], mut last: usize, stop: usize, mut next: impl FnMut() -> u64) {
    // NumPy's random_interval mask is constant between powers of two. Keep
    // every descending swap and retry, including the original RNG calls.
    while last > stop {
        let mask = u64::MAX >> (last as u64).leading_zeros();
        let floor = stop.max((mask >> 1) as usize);
        for i in (floor + 1..=last).rev() {
            let j = loop {
                let index = (next() & mask) as usize;
                if index <= i { break index; }
            };
            order.swap(i, j);
        }
        last = floor;
    }
}

fn shuffle<T>(order: &mut [T], job: Job) {
    let last = order.len().saturating_sub(1);
    if last == 0 { return; }
    let u32_last = u32::MAX as usize;
    let state = job.state as *mut c_void;
    // NumPy chooses the callback by the interval bound, independent of the
    // stored index type. The FFI entry points validate the borrowed PCG64 job.
    unsafe {
        if last > u32_last {
            let next: unsafe extern "C" fn(*mut c_void) -> u64 = std::mem::transmute(job.next64);
            shuffle_range(order, last, u32_last, || next(state));
        }
        let next: unsafe extern "C" fn(*mut c_void) -> u32 = std::mem::transmute(job.next32);
        shuffle_range(order, last.min(u32_last), 0, || u64::from(next(state)));
    }
}

fn sample_order<T: Copy + Into<u64>>(mut order: Vec<T>, bases: IntArray,
                                     job: Job, bound: usize) -> Result<(Vec<u64>, u64)> {
    kernel_timed!(Shuffle, shuffle(&mut order, job));
    kernel_timed!(NearestPrefix, {
        let mut selected = reserve(bound)?;
        kernel_buffer!(SelectedIdsBuffer, selected, true);
        let mut actual = 0u64;
        for item in order {
            let id = item.into();
            let mass = bases.get(usize::try_from(id).map_err(|_| "unit index overflow")?)?;
            let after = actual.checked_add(mass).ok_or("draw mass overflow")?;
            if after >= job.target {
                // Never select an empty prefix; ties favor the shorter prefix.
                if selected.is_empty() || job.target - actual > after - job.target {
                    selected.push(id);
                    actual = after;
                }
                break;
            }
            selected.push(id);
            actual = after;
        }
        Ok((selected, actual))
    })
}
fn clone_ids<T: Copy>(values: &[T]) -> Result<Vec<T>> {
    let mut v = kernel_timed!(PermutationAllocation, reserve(values.len()))?;
    kernel_buffer!(PermutationBuffer, v, true);
    kernel_timed!(PermutationInitialization, v.extend_from_slice(values));
    Ok(v)
}
fn sample(c: &Prepared, a: &[IntArray], job: Job) -> Result<Draw> {
    job.check()?;
    let mut evidence = Evidence { profile: u64::MAX, ..Evidence::default() };
    if job.target == 0 || c.count == 0 {
        return Ok(Draw { ids: Vec::new(), evidence });
    }
    let bound = c.prefix_bound(job.target);
    let (ids, actual) = match &c.ids {
        CandidateIds::All(n) if narrow(*n) => {
            let mut order = kernel_timed!(PermutationAllocation, reserve(*n))?;
            kernel_buffer!(PermutationBuffer, order, true);
            kernel_timed!(PermutationInitialization, order.extend((0..*n).map(|i| i as u32)));
            sample_order(order, a[8], job, bound)?
        }
        CandidateIds::All(n) => {
            let mut order = kernel_timed!(PermutationAllocation, reserve(*n))?;
            kernel_buffer!(PermutationBuffer, order, true);
            kernel_timed!(PermutationInitialization, order.extend((0..*n).map(|i| i as u64)));
            sample_order(order, a[8], job, bound)?
        }
        CandidateIds::Narrow(v) => sample_order(clone_ids(v)?, a[8], job, bound)?,
        CandidateIds::Wide(v) => sample_order(clone_ids(v)?, a[8], job, bound)?,
    };
    evidence.units = ids.len() as u64;
    evidence.actual = actual;
    evidence.available = c.available;
    let mut fragments = kernel_timed!(EvidenceAggregation, {
        let mut fragments = reserve(ids.len())?;
        kernel_buffer!(FragmentIdsBuffer, fragments, true);
        for &id in &ids {
            let i = usize::try_from(id).map_err(|_| "unit index overflow")?;
            evidence.reads = evidence.reads.checked_add(a[4].get(i)?).ok_or("read count overflow")?;
            evidence.segments = evidence.segments.checked_add(a[5].get(i)?).ok_or("segment count overflow")?;
            evidence.blocks = evidence.blocks.checked_add(a[2].get(i+1)?.checked_sub(a[2].get(i)?)
                .ok_or("invalid unit pointer")?).ok_or("block count overflow")?;
            fragments.push(a[6].get(i)?);
        }
        fragments
    });
    kernel_timed!(FragmentDeduplication, {
        fragments.sort_unstable();
        fragments.dedup();
    });
    evidence.fragments = fragments.len() as u64;
    evidence.sha256 = kernel_timed!(SelectedIdSha256, sha256_ids(a[3], &ids))?;
    Ok(Draw { ids, evidence })
}

// SHA-256 over the existing ordered little-endian int64 source-ID byte
// contract, without allocating a second selected-ID byte array.
fn compress(h: &mut [u32; 8], block: &[u8; 64]) {
    const K: [u32; 64] = [
        0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,
        0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,
        0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,
        0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,
        0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,
        0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,
        0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,
        0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2,
    ];
    let mut w = [0u32; 64];
    for i in 0..16 { w[i] = u32::from_be_bytes(block[4*i..4*i+4].try_into().unwrap()); }
    for i in 16..64 {
        let s0 = w[i-15].rotate_right(7) ^ w[i-15].rotate_right(18) ^ (w[i-15] >> 3);
        let s1 = w[i-2].rotate_right(17) ^ w[i-2].rotate_right(19) ^ (w[i-2] >> 10);
        w[i] = w[i-16].wrapping_add(s0).wrapping_add(w[i-7]).wrapping_add(s1);
    }
    let [mut a, mut b, mut c, mut d, mut e, mut f, mut g, mut z] = *h;
    for i in 0..64 {
        let s1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
        let ch = (e & f) ^ ((!e) & g);
        let t1 = z.wrapping_add(s1).wrapping_add(ch).wrapping_add(K[i]).wrapping_add(w[i]);
        let s0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
        let maj = (a & b) ^ (a & c) ^ (b & c);
        let t2 = s0.wrapping_add(maj);
        z=g; g=f; f=e; e=d.wrapping_add(t1); d=c; c=b; b=a; a=t1.wrapping_add(t2);
    }
    for (x, y) in h.iter_mut().zip([a,b,c,d,e,f,g,z]) { *x = x.wrapping_add(y); }
}
fn sha256_ids(source: IntArray, ids: &[u64]) -> Result<[u8; 32]> {
    let mut h = [0x6a09e667u32,0xbb67ae85,0x3c6ef372,0xa54ff53a,
                 0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19];
    let mut block = [0u8; 64];
    let mut used = 0usize;
    for &id in ids {
        let b = source.get(usize::try_from(id).map_err(|_| "source ID index overflow")?)?.to_le_bytes();
        block[used..used+8].copy_from_slice(&b);
        used += 8;
        if used == 64 { compress(&mut h, &block); block = [0;64]; used=0; }
    }
    block[used] = 0x80;
    if used >= 56 { compress(&mut h, &block); block=[0;64]; }
    let bits = (ids.len() as u64).checked_mul(64).ok_or("SHA256 length overflow")?;
    block[56..].copy_from_slice(&bits.to_be_bytes());
    compress(&mut h, &block);
    let mut digest = [0u8;32];
    for (i,v) in h.iter().enumerate() { digest[4*i..4*i+4].copy_from_slice(&v.to_be_bytes()); }
    Ok(digest)
}

// Unit windows use the scorer's already reserved dense profile workspace;
// non-unit windows retain half of the event/tile budget for profile events.
fn sampling_budget(e: &Engine) -> usize {
    if e.unit_windows { e.event_budget } else { e.event_budget / 2 }
}
#[no_mangle]
pub extern "C" fn cm_sampling_abi() -> u32 { 2 }

// Run the same shuffle on a small known axis at adapter admission. This
// fails closed if the installed NumPy version changes its permutation ABI
// or RNG-consumption semantics.
#[no_mangle]
pub unsafe extern "C" fn cm_permutation_probe(job: Job, n: usize, order: *mut u64) -> i32 {
    guarded(-1, || {
        job.check()?;
        if n > 65536 { return Err("permutation probe too large".into()); }
        if n == 0 { return Ok(0); }
        let out=output(order,n)?;
        for (i,v) in out.iter_mut().enumerate() { *v=i as u64; }
        shuffle(out,job);
        Ok(0)
    })
}

#[no_mangle]
pub unsafe extern "C" fn cm_validate_geometry(e: *const Engine, arrays: *const IntArray,
    genome: u64, bases: *mut u64, n: usize, total: *mut u64) -> i32 {
    guarded(-1, || {
        let e = e.as_ref().ok_or("null engine")?;
        let a = input(arrays, 8)?;
        let masses = if n == 0 { &mut [] } else { output(bases, n)? };
        output(total, 1)?[0] = validate_geometry(a, genome, masses, sampling_budget(e))?;
        Ok(0)
    })
}
// V2.1: return the compact, pool-owned candidate preparation only after
// the entire archive has passed the original numeric validation contract.
#[no_mangle]
pub unsafe extern "C" fn cm_prepare_geometry(e: *const Engine, arrays: *const IntArray,
    genome: u64, bases: *mut u64, n: usize, total: *mut u64, mask: u32) -> *mut FusedCandidates {
    guarded(ptr::null_mut(), || {
        let e = e.as_ref().ok_or("null engine")?;
        let a = input(arrays, 8)?;
        let masses = if n == 0 { &mut [] } else { output(bases, n)? };
        let budget = sampling_budget(e);
        let mut prepared = FusedCandidates::new(n, mask, a[7], budget)?;
        output(total, 1)?[0] = if mask == 0 {
            validate_geometry(a, genome, masses, budget)?
        } else {
            validate_geometry_and_prepare(a, genome, masses, budget, Some(&mut prepared))?
        };
        Ok(Box::into_raw(Box::new(prepared)))
    })
}
#[no_mangle]
pub unsafe extern "C" fn cm_preparation_free(p: *mut FusedCandidates) {
    if !p.is_null() { drop(Box::from_raw(p)); }
}
#[no_mangle]
pub unsafe extern "C" fn cm_preparation_bytes(p: *const FusedCandidates) -> usize {
    guarded(usize::MAX, || p.as_ref().ok_or("null geometry preparation")?.bitmap_bytes())
}
#[no_mangle]
pub unsafe extern "C" fn cm_candidates_from_geometry(e: *const Engine, p: *mut FusedCandidates,
    roles: IntArray, side: i32, target: u64) -> *mut Prepared {
    guarded(ptr::null_mut(), || {
        let e = e.as_ref().ok_or("null engine")?;
        let p = p.as_mut().ok_or("null geometry preparation")?;
        let budget = sampling_budget(e);
        let mut candidate = p.materialize(roles, side, target, budget)?;
        // An optional bitmap must not cost a worker slot. Once the current
        // ordered index is materialized, drop membership if keeping it would
        // reduce the exact sampler's admissible batch width. Later sides can
        // still use the already-fused summaries plus the typed role scan.
        if candidate.resident_bytes != 0 {
            let with_cache = candidate.workers(target, budget, e.threads)?;
            let resident = candidate.resident_bytes;
            candidate.resident_bytes = 0;
            if candidate.workers(target, budget, e.threads)? > with_cache {
                p.clear_members();
            } else {
                candidate.resident_bytes = resident;
            }
        }
        Ok(Box::into_raw(Box::new(candidate)))
    })
}
// Retain the V2 entry point for isolated oracle/diagnostic tests; the V2.1
// production adapter no longer scans masses through this path.
#[no_mangle]
pub unsafe extern "C" fn cm_candidates_new(e: *const Engine, bases: IntArray,
    roles: IntArray, side: i32) -> *mut Prepared {
    guarded(ptr::null_mut(), || {
        let e = e.as_ref().ok_or("null engine")?;
        Ok(Box::into_raw(Box::new(Prepared::new(bases, roles, side, sampling_budget(e))?)))
    })
}
#[no_mangle]
pub unsafe extern "C" fn cm_candidates_free(c: *mut Prepared) {
    if !c.is_null() { drop(Box::from_raw(c)); }
}
#[no_mangle]
pub unsafe extern "C" fn cm_sampling_workers(e: *const Engine, c: *const Prepared, target: u64) -> usize {
    guarded(0, || {
        let e=e.as_ref().ok_or("null engine")?;
        c.as_ref().ok_or("null candidates")?.workers(target, sampling_budget(e), e.threads)
    })
}
#[no_mangle]
pub unsafe extern "C" fn cm_sample_profiles(e: *mut Engine, c: *const Prepared,
    arrays: *const IntArray, jobs: *const Job, n: usize, results: *mut Evidence) -> i32 {
    guarded(-1, || {
        #[cfg(feature = "kernel-timing")]
        let _batch_timer = super::kernel_timing::Timer::start(super::kernel_timing::Phase::SamplingBatch);
        let e=e.as_mut().ok_or("null engine")?;
        let c=c.as_ref().ok_or("null candidates")?;
        let a=input(arrays, 9)?;
        for &v in a { v.check()?; }
        if a[8].len != c.units || a[7].len != c.units || n == 0 || n > e.threads {
            return Err("invalid sampling batch".into());
        }
        let jobs=input(jobs,n)?;
        let mut states=Vec::new();
        let mut bytes=c.bytes()?;
        for &j in jobs {
            j.check()?;
            if states.contains(&j.state) { return Err("duplicate RNG state in batch".into()); }
            states.push(j.state);
            bytes=checked_add(bytes,c.worker_bytes(j.target)?)?;
        }
        if bytes > sampling_budget(e) { return Err("sampling batch exceeds native workspace".into()); }
        let starts=a[0].u64_slice()?;
        let ends=a[1].u64_slice()?;
        let indptr=a[2].u64_slice()?;
        // All RNG states are independent and owned by the caller. Worker
        // results are joined in input order, then the existing scorer is
        // mutated only by the calling thread. No concurrent spool writes.
        let draws = kernel_timed!(WorkerPhase, if n == 1 {
            vec![sample(c,a,jobs[0])?]
        } else {
            thread::scope(|scope| -> Result<Vec<Draw>> {
                let handles: Vec<_> = kernel_timed!(ThreadSpawn, jobs.iter().copied().map(|j|
                    scope.spawn(move || sample(c,a,j))).collect());
                kernel_timed!(ThreadJoin, {
                    let mut draws=Vec::with_capacity(n);
                    for h in handles { draws.push(h.join().map_err(|_| "native sampling worker panic")??); }
                    Ok(draws)
                })
            })?
        });
        let old=e.event_budget;
        if !e.unit_windows { e.event_budget=old/2; }
        let result = (|| -> Result<()> {
            let out=output(results,n)?;
            for (i,mut draw) in draws.into_iter().enumerate() {
                if !draw.ids.is_empty() {
                    let p=kernel_timed!(EngineAdd, e.add(starts,ends,indptr,&draw.ids))?;
                    if e.profiles[p].sum != draw.evidence.actual {
                        return Err("native draw/profile aligned mass mismatch".into());
                    }
                    draw.evidence.profile=p as u64;
                }
                out[i]=draw.evidence;
            }
            Ok(())
        })();
        e.event_budget=old;
        result?;
        Ok(0)
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    fn view(v: &[u64]) -> IntArray { IntArray {address:v.as_ptr() as usize,len:v.len(),code:8} }
    #[test]
    fn geometry_mass_and_unsorted_unique() {
        let (s,t,p,ids,r,f,m) = ([0,3,4],[2,5,8],[0,1,3],[9,1],[1,2],[5,5],[1,2]);
        let a=[view(&s),view(&t),view(&p),view(&ids),view(&r),view(&r),view(&f),view(&m)];
        let mut mass=[0;2];
        assert_eq!(validate_geometry(&a,8,&mut mass,MIB).unwrap(),8);
        assert_eq!(mass,[2,6]);
        let bad=[9,9];
        let mut a=a; a[3]=view(&bad);
        assert!(validate_geometry(&a,8,&mut mass,MIB).is_err());
    }
    #[test]
    fn sha256_empty() {
        let expected=[0xe3,0xb0,0xc4,0x42,0x98,0xfc,0x1c,0x14,0x9a,0xfb,0xf4,0xc8,0x99,0x6f,0xb9,0x24,
                      0x27,0xae,0x41,0xe4,0x64,0x9b,0x93,0x4c,0xa4,0x95,0x99,0x1b,0x78,0x52,0xb8,0x55];
        assert_eq!(sha256_ids(view(&[]),&[]).unwrap(),expected);
    }
    #[test]
    fn capacity_and_workspace() {
        let c=Prepared::new(view(&[2,4,7]),view(&[1,2,1]),1,32*MIB).unwrap();
        assert_eq!((c.count,c.available,c.min_mass),(2,9,2));
        assert_eq!(c.prefix_bound(3),2);
        assert!(c.workers(3,1,8).is_err());
        assert_eq!(c.workers(3,64*MIB,8).unwrap(),8);
    }
}
