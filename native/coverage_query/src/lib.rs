//! Exact integer geometry and bounded-scratch scoring. No third-party Rust crates.
//! Linux C ABI 1, with a separately versioned native reference sampling extension.
#[cfg(feature = "kernel-timing")]
mod kernel_timing;

macro_rules! kernel_timed {
    ($phase:ident, $work:expr) => {{
        #[cfg(feature = "kernel-timing")]
        let _timer = crate::kernel_timing::Timer::start(crate::kernel_timing::Phase::$phase);
        $work
    }};
}

macro_rules! kernel_buffer {
    ($phase:ident, $buffer:expr, $allocated:expr) => {
        #[cfg(feature = "kernel-timing")]
        crate::kernel_timing::buffer(crate::kernel_timing::Phase::$phase, &$buffer, $allocated);
    };
}

mod reference_sampling;
use std::cell::RefCell;
use std::ffi::{c_char, c_void, CStr, CString};
use std::fs::{File, OpenOptions};
use std::io::{BufWriter, Read, Seek, SeekFrom, Write};
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::slice;
use std::ptr;

type Result<T> = std::result::Result<T, String>;
const MIB: usize = 1024 * 1024;
const MAX_EXACT: u128 = 1u128 << 53;

thread_local! {
    static ERROR: RefCell<CString> = RefCell::new(CString::new("").unwrap());
}
fn error(s: String) {
    ERROR.with(|e| *e.borrow_mut() = CString::new(s.replace('\0', "?")).unwrap());
}
fn guarded<T>(fail: T, f: impl FnOnce() -> Result<T>) -> T {
    match catch_unwind(AssertUnwindSafe(f)) {
        Ok(Ok(v)) => v,
        Ok(Err(e)) => { error(e); fail }
        Err(_) => { error("panic in coverage native engine".into()); fail }
    }
}
fn io<T>(r: std::io::Result<T>) -> Result<T> { r.map_err(|e| e.to_string()) }
fn checked_mul(a: usize, b: usize) -> Result<usize> {
    a.checked_mul(b).ok_or_else(|| "size overflow".into())
}
fn checked_add(a: usize, b: usize) -> Result<usize> {
    a.checked_add(b).ok_or_else(|| "size overflow".into())
}
fn path(p: *const c_char) -> Result<String> {
    if p.is_null() { return Err("null path".into()); }
    unsafe { CStr::from_ptr(p) }.to_str().map(str::to_owned).map_err(|e| e.to_string())
}
unsafe fn input<'a, T>(p: *const T, n: usize) -> Result<&'a [T]> {
    if n == 0 { return Ok(&[]); }
    if p.is_null() || n > isize::MAX as usize / std::mem::size_of::<T>() {
        return Err("invalid input buffer".into());
    }
    Ok(slice::from_raw_parts(p, n))
}
unsafe fn output<'a, T>(p: *mut T, n: usize) -> Result<&'a mut [T]> {
    if p.is_null() || n == 0 || n > isize::MAX as usize / std::mem::size_of::<T>() {
        return Err("invalid output buffer".into());
    }
    Ok(slice::from_raw_parts_mut(p, n))
}
#[no_mangle]
pub extern "C" fn cm_abi() -> u32 { 1 }
#[no_mangle]
pub extern "C" fn cm_error() -> *const c_char { ERROR.with(|e| e.borrow().as_ptr()) }

type Dgemm = unsafe extern "C" fn(i32,i32,i32,i32,i32,i32,f64,*const f64,i32,*const f64,i32,f64,*mut f64,i32);
type SetThreads = unsafe extern "C" fn(i32);
type GetConfig = unsafe extern "C" fn() -> *const c_char;
#[link(name = "dl")]
extern "C" {
    fn dlopen(name: *const c_char, flags: i32) -> *mut c_void;
    fn dlsym(handle: *mut c_void, name: *const c_char) -> *mut c_void;
    fn dlclose(handle: *mut c_void) -> i32;
}
struct Blas { handle: *mut c_void, dgemm: Dgemm }
impl Blas {
    fn open(name: &str, threads: usize) -> Result<Self> {
        let name = CString::new(name).map_err(|e| e.to_string())?;
        let h = unsafe { dlopen(name.as_ptr(), 2) }; // RTLD_NOW, RTLD_LOCAL
        if h.is_null() { return Err("cannot load explicit BLAS library".into()); }
        let d = unsafe { dlsym(h, b"cblas_dgemm\0".as_ptr().cast()) };
        // Require an explicit thread setter; do not silently oversubscribe Slurm.
        let setter = unsafe { dlsym(h, b"openblas_set_num_threads\0".as_ptr().cast()) };
        let config = unsafe { dlsym(h, b"openblas_get_config\0".as_ptr().cast()) };
        let get_threads = unsafe { dlsym(h, b"openblas_get_num_threads\0".as_ptr().cast()) };
        if d.is_null() || setter.is_null() || config.is_null() || get_threads.is_null() {
            unsafe { dlclose(h); }
            return Err("BLAS must be LP64 OpenBLAS (cblas_dgemm, thread/config symbols)".into());
        }
        let get: GetConfig = unsafe { std::mem::transmute(config) };
        let description = unsafe { CStr::from_ptr(get()) }.to_string_lossy();
        if description.contains("USE64BITINT") || description.contains("INTERFACE64") {
            unsafe { dlclose(h); }
            return Err("ILP64 OpenBLAS is not supported by this ABI".into());
        }
        let set: SetThreads = unsafe { std::mem::transmute(setter) };
        unsafe { set(threads as i32); }
        let actual: unsafe extern "C" fn()->i32 = unsafe { std::mem::transmute(get_threads) };
        let count=unsafe { actual() };
        if count<1 || count>threads as i32 {
            unsafe { dlclose(h); }
            return Err("OpenBLAS active thread count exceeds task CPU contract".into());
        }
        Ok(Self { handle: h, dgemm: unsafe { std::mem::transmute(d) } })
    }
}
impl Drop for Blas { fn drop(&mut self) { unsafe { dlclose(self.handle); } } }

#[derive(Debug)]
struct Profile {
    offset: u64,
    width: usize,
    sum: u64,
    sq: u128,
    covered: u64,
    bits: Vec<Vec<u64>>,
    counts: Vec<u64>,
}
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Score {
    pub intersection: u64,
    pub union: u64,
    pub pearson: f64,
}
struct Engine {
    edges: Vec<u64>,
    taus: Vec<f64>,
    threshold_map: Vec<usize>,
    unit_windows: bool,
    cap: usize,
    threads: usize,
    tile: usize,
    event_budget: usize,
    disk_limit: u64,
    file: File,
    written: u64,
    profiles: Vec<Profile>,
    gram: Option<Vec<f64>>,
    finished: bool,
    blas: Option<Blas>,
}

fn selected_blocks(indptr: &[u64], blocks: usize, id: u64) -> Result<std::ops::Range<usize>> {
    let i = usize::try_from(id).map_err(|_| "unit index overflow")?;
    if i >= indptr.len()-1 || indptr[i]>=indptr[i+1] || indptr[i+1]>blocks as u64 {
        return Err("invalid selected unit pointer".into());
    }
    Ok(indptr[i] as usize..indptr[i+1] as usize)
}

impl Engine {
    fn new(edges: &[u64], taus: &[f64], cap: usize, memory_mib: usize,
           scratch_mib: usize, threads: usize, spool: &str, blas: &str) -> Result<Self> {
        if edges.len() < 2 || edges[0] != 0 || edges.windows(2).any(|w| w[1] <= w[0])
            || taus.is_empty() || taus.iter().any(|t| !t.is_finite() || *t < 0.0 || *t > 1.0)
            || cap < 2 || cap > i32::MAX as usize || threads == 0 || threads > i32::MAX as usize {
            return Err("invalid engine dimensions or thresholds".into());
        }
        let w = edges.len()-1;
        let unit_windows = edges.last().copied() == Some(w as u64);
        let threshold_map = if unit_windows { vec![0; taus.len()] } else { (0..taus.len()).collect() };
        let unique = if unit_windows { vec![0.0] } else { taus.to_vec() };
        let words = checked_add(w, 63)? / 64;
        let bit_bytes = checked_mul(checked_mul(checked_mul(cap, words)?, unique.len())?, 8)?;
        // Reserve the full profile cap, Gram and pair-score tables, per-draw buffers,
        // and metadata. Geometry owned by the caller and BLAS internals are additional.
        let base = checked_add(bit_bytes, checked_mul(checked_mul(cap, cap)?, 32)?)?;
        let base = checked_add(base, checked_mul(w, 32)?)?;
        let base = checked_add(base, checked_mul(checked_mul(cap, unique.len())?, 128)?)?;
        let base = checked_add(base, 32*MIB)?;
        let budget = checked_mul(memory_mib, MIB)?;
        let left = budget.checked_sub(base).ok_or_else(|| format!(
            "native workspace budget too small: reserve {} MiB before tiles/events", (base+MIB-1)/MIB))?;
        let per_col = checked_add(checked_mul(cap, 8)?, 8)?;
        let tile = (left / per_col).min(65536).min(w);
        if tile == 0 { return Err("no space for native Gram tile".into()); }
        let disk_limit = checked_mul(scratch_mib, MIB)? as u64;
        if disk_limit == 0 { return Err("scratch budget is zero".into()); }
        let file = io(OpenOptions::new().read(true).write(true).create_new(true).open(spool))?;
        let blas = if blas.is_empty() { None } else { Some(Blas::open(blas, threads)?) };
        Ok(Self { edges: edges.to_vec(), taus: unique, threshold_map, unit_windows, cap,
            threads, tile, event_budget: left, disk_limit, file, written: 0,
            profiles: Vec::with_capacity(cap), gram: None, finished: false, blas })
    }
    fn w(&self) -> usize { self.edges.len()-1 }
    fn add(&mut self, starts: &[u64], ends: &[u64], indptr: &[u64], ids: &[u64]) -> Result<usize> {
        if self.finished || self.profiles.len() >= self.cap || starts.len()!=ends.len()
            || indptr.is_empty() || indptr[0]!=0 || indptr.last().copied()!=Some(starts.len() as u64) {
            return Err("invalid or exhausted geometry/profile axis".into());
        }
        let w = self.w();
        let g = self.edges[w];
        let mut mass = vec![0u64; w];
        kernel_buffer!(ProfileMassBuffer, mass, true);
        let words=(w+63)/64;
        let mut bits=vec![vec![0u64; words]; self.taus.len()];
        let mut counts=vec![0u64; self.taus.len()];
        let (mut sum,mut sq,mut covered,mut max)=(0u64,0u128,0u64,0u64);
        let mut expected = 0u64;
        if self.unit_windows {
            let mut diff = vec![0i64; w+1];
            kernel_buffer!(ProfileDepthBuffer, diff, true);
            for &id in ids {
                for k in selected_blocks(indptr, starts.len(), id)? {
                    let (a,b) = (starts[k],ends[k]);
                    if a>=b || b>g { return Err("invalid selected interval".into()); }
                    expected = expected.checked_add(b-a).ok_or("aligned mass overflow")?;
                    diff[a as usize] = diff[a as usize].checked_add(1).ok_or("depth overflow")?;
                    diff[b as usize] = diff[b as usize].checked_sub(1).ok_or("depth overflow")?;
                }
            }
            // For a one-base window every positive depth meets every admitted
            // breadth threshold. Form the occupancy bits and exact moments
            // while writing the depths that will be spooled for Gram scoring.
            let mut depth = 0i64;
            for ((values, changes), occupied) in mass.chunks_mut(64).zip(diff[..w].chunks(64))
                .zip(bits[0].iter_mut())
            {
                let mut word = 0u64;
                for (bit, (value, &change)) in values.iter_mut().zip(changes).enumerate() {
                    depth = depth.checked_add(change).ok_or("depth overflow")?;
                    if depth < 0 { return Err("negative sweep depth".into()); }
                    let d = depth as u64;
                    *value = d;
                    sum = sum.checked_add(d).ok_or("aligned mass overflow")?;
                    sq = sq.checked_add((d as u128) * (d as u128)).ok_or("square sum overflow")?;
                    max = max.max(d);
                    word |= u64::from(d > 0) << bit;
                }
                *occupied = word;
                covered += u64::from(word.count_ones());
            }
            counts[0] = covered;
            if depth.checked_add(diff[w]) != Some(0) { return Err("unbalanced events".into()); }
        } else {
            let mut breadth = vec![0u64; w];
            kernel_buffer!(ProfileBreadthBuffer, breadth, true);
            let mut event_count = 0usize;
            for &id in ids {
                event_count = checked_add(event_count, selected_blocks(indptr, starts.len(), id)?.len())?;
            }
            let n = checked_mul(event_count, 2)?;
            if checked_mul(n, std::mem::size_of::<(u64,i64)>())? > self.event_budget {
                return Err("selected interval events exceed native memory budget".into());
            }
            let mut events = Vec::with_capacity(n);
            for &id in ids {
                let i=id as usize;
                for k in indptr[i] as usize..indptr[i+1] as usize {
                    let (a,b)=(starts[k],ends[k]);
                    if a>=b || b>g { return Err("invalid selected interval".into()); }
                    expected=expected.checked_add(b-a).ok_or("aligned mass overflow")?;
                    events.push((a,1i64)); events.push((b,-1i64));
                }
            }
            events.sort_unstable_by_key(|v| v.0);
            let (mut previous,mut depth,mut bin)=(0u64,0i64,0usize);
            let mut i=0;
            while i<events.len() {
                let pos=events[i].0;
                if depth>0 && pos>previous {
                    let mut at=previous;
                    while at<pos {
                        while self.edges[bin+1]<=at { bin+=1; }
                        let end=pos.min(self.edges[bin+1]);
                        let length=end-at;
                        mass[bin]=mass[bin].checked_add(length.checked_mul(depth as u64).ok_or("mass overflow")?).ok_or("mass overflow")?;
                        breadth[bin]=breadth[bin].checked_add(length).ok_or("breadth overflow")?;
                        at=end;
                    }
                }
                while i<events.len() && events[i].0==pos {
                    depth=depth.checked_add(events[i].1).ok_or("depth overflow")?;
                    i+=1;
                }
                if depth<0 { return Err("negative sweep depth".into()); }
                previous=pos;
            }
            if depth!=0 { return Err("unbalanced events".into()); }
            for (i,&value) in mass.iter().enumerate() {
                sum=sum.checked_add(value).ok_or("aligned mass overflow")?;
                sq=sq.checked_add((value as u128)*(value as u128)).ok_or("square sum overflow")?;
                max=max.max(value);
                let b=breadth[i];
                covered=covered.checked_add(b).ok_or("breadth overflow")?;
                let width=self.edges[i+1]-self.edges[i];
                if b>width { return Err("breadth exceeds window".into()); }
                for (k,&tau) in self.taus.iter().enumerate() {
                    if (tau==0.0 && b>0) || (tau>0.0 && b as f64 / width as f64 >= tau) {
                        bits[k][i/64] |= 1u64 << (i%64);
                        counts[k]+=1;
                    }
                }
            }
        }
        if sum!=expected || sum>i64::MAX as u64 { return Err("aligned-base mass mismatch/overflow".into()); }
        // Integer Gram entries must be exactly representable in binary64. Fail closed outside
        // this contract, never silently approximate a large-depth profile.
        if sq>MAX_EXACT { return Err("profile square sum exceeds exact integer Gram domain (2^53)".into()); }
        let width=if max<=u8::MAX as u64 {1} else if max<=u16::MAX as u64 {2}
                  else if max<=u32::MAX as u64 {4} else {8};
        let bytes=checked_mul(w,width)? as u64;
        let offset=self.written;
        let end=offset.checked_add(bytes).ok_or("scratch offset overflow")?;
        if end>self.disk_limit { return Err("native compact profile spool exceeds scratch budget".into()); }
        kernel_timed!(ProfileSpool, {
            io(self.file.seek(SeekFrom::Start(offset)))?;
            let mut writer=BufWriter::with_capacity(256*1024,&mut self.file);
            let mut buffer=Vec::with_capacity(65536*width);
            for block in mass.chunks(65536) {
                buffer.clear();
                match width {
                    1 => buffer.extend(block.iter().map(|&v| v as u8)),
                    2 => for &v in block { buffer.extend_from_slice(&(v as u16).to_le_bytes()); },
                    4 => for &v in block { buffer.extend_from_slice(&(v as u32).to_le_bytes()); },
                    _ => for &v in block { buffer.extend_from_slice(&v.to_le_bytes()); },
                }
                io(writer.write_all(&buffer))?;
            }
            io(writer.flush())?;
        });
        self.written=end;
        let id=self.profiles.len();
        self.profiles.push(Profile{offset,width,sum,sq,covered,bits,counts});
        Ok(id)
    }
    fn read_row(file: &mut File, p: &Profile, start: usize, row: &mut [f64], bytes: &mut Vec<u8>) -> Result<()> {
        let len=checked_mul(row.len(),p.width)?;
        bytes.resize(len,0);
        let offset=p.offset.checked_add(checked_mul(start,p.width)? as u64).ok_or("scratch offset overflow")?;
        io(file.seek(SeekFrom::Start(offset)))?;
        io(file.read_exact(bytes))?;
        match p.width {
            1 => for (out,&v) in row.iter_mut().zip(bytes.iter()) { *out=v as f64; },
            2 => for (out,v) in row.iter_mut().zip(bytes.chunks_exact(2)) { *out=u16::from_le_bytes([v[0],v[1]]) as f64; },
            4 => for (out,v) in row.iter_mut().zip(bytes.chunks_exact(4)) { *out=u32::from_le_bytes(v.try_into().unwrap()) as f64; },
            _ => for (out,v) in row.iter_mut().zip(bytes.chunks_exact(8)) { *out=u64::from_le_bytes(v.try_into().unwrap()) as f64; },
        }
        Ok(())
    }
    fn finish(&mut self, complete: bool) -> Result<()> {
        if self.finished { return Err("native engine already finalized".into()); }
        self.finished=true;
        if !complete { return Ok(()); }
        let p=self.profiles.len();
        if p<2 { return Err("no profiles for Gram matrix".into()); }
        let w=self.w();
        // Scalar kernel is an independent small-test oracle, not an unannounced large-job fallback.
        if self.blas.is_none() && (p as u128)*(p as u128)*(w as u128)>100_000_000 {
            return Err("large Gram requires explicitly configured threaded LP64 BLAS".into());
        }
        let mut gram=vec![0f64;checked_mul(p,p)?];
        let mut a=vec![0f64;checked_mul(p,self.tile)?];
        let mut bytes=Vec::new();
        for start in (0..w).step_by(self.tile) {
            let n=self.tile.min(w-start);
            for (i,profile) in self.profiles.iter().enumerate() {
                Self::read_row(&mut self.file,profile,start,&mut a[i*n..(i+1)*n],&mut bytes)?;
            }
            if let Some(blas)=&self.blas {
                unsafe {
                    (blas.dgemm)(101,111,112,p as i32,p as i32,n as i32,1.0,
                        a.as_ptr(),n as i32,a.as_ptr(),n as i32,1.0,gram.as_mut_ptr(),p as i32);
                }
            } else {
                for i in 0..p {
                    for j in i..p {
                        let value=a[i*n..(i+1)*n].iter().zip(&a[j*n..(j+1)*n]).map(|(x,y)| x*y).sum::<f64>();
                        gram[i*p+j]+=value;
                        if i!=j { gram[j*p+i]+=value; }
                    }
                }
            }
        }
        for i in 0..p {
            if gram[i*p+i] != self.profiles[i].sq as f64 {
                return Err("Gram diagonal failed integer mass-square conservation".into());
            }
        }
        self.gram=Some(gram);
        Ok(())
    }
    fn dot(&mut self,i:usize,j:usize) -> Result<f64> {
        if i>=self.profiles.len() || j>=self.profiles.len() { return Err("invalid profile ID".into()); }
        if let Some(gram)=&self.gram { return Ok(gram[i*self.profiles.len()+j]); }
        if i==j { return Ok(self.profiles[i].sq as f64); }
        let mut a=vec![0f64;self.tile]; let mut b=vec![0f64;self.tile]; let mut bytes=Vec::new();
        let mut dot=0f64;
        for start in (0..self.w()).step_by(self.tile) {
            let n=self.tile.min(self.w()-start);
            Self::read_row(&mut self.file,&self.profiles[i],start,&mut a[..n],&mut bytes)?;
            Self::read_row(&mut self.file,&self.profiles[j],start,&mut b[..n],&mut bytes)?;
            dot+=a[..n].iter().zip(&b[..n]).map(|(x,y)|x*y).sum::<f64>();
        }
        Ok(dot)
    }
    fn score(&mut self,i:usize,j:usize,t:usize) -> Result<Score> {
        let t=*self.threshold_map.get(t).ok_or("invalid threshold ID")?;
        let dot=self.dot(i,j)?;
        Ok(pair(&self.profiles[i],&self.profiles[j],t,dot,self.w()))
    }
    fn null(&self, ids:&[u64], threshold:usize, j:&mut [f64], r:&mut [f64]) -> Result<()> {
        let t=*self.threshold_map.get(threshold).ok_or("invalid threshold ID")?;
        let gram=self.gram.as_ref().ok_or("complete Gram required for null scores")?;
        let n=ids.len();
        if n<2 || ids.iter().any(|&x|x>=self.profiles.len() as u64) { return Err("invalid null draw axis".into()); }
        let mut unique=ids.to_vec(); unique.sort_unstable(); unique.dedup();
        let u=unique.len(); let p=self.profiles.len(); let w=self.w();
        let index:Vec<usize>=ids.iter().map(|id|unique.binary_search(id).unwrap()).collect();
        let mut pairs=vec![(f64::NAN,f64::NAN);checked_mul(u,u)?];
        let rows=(u+self.threads.min(u)-1)/self.threads.min(u);
        let profiles=&self.profiles; let unique_ref=&unique;
        std::thread::scope(|scope| {
            for (chunk,values) in pairs.chunks_mut(rows*u).enumerate() {
                scope.spawn(move || {
                    for (local,row) in values.chunks_mut(u).enumerate() {
                        let a=chunk*rows+local; let i=unique_ref[a] as usize;
                        for b in a..u {
                            let k=unique_ref[b] as usize;
                            let s=pair(&profiles[i],&profiles[k],t,gram[i*p+k],w);
                            row[b]=(if s.union==0 { f64::NAN } else { s.intersection as f64/s.union as f64 },s.pearson);
                        }
                    }
                });
            }
        });
        j.fill(0.0); r.fill(0.0);
        // Restore EVERY original slot, including repeated profiles. Preserve the old
        // upper-triangle reduction order; a slot never compares against itself.
        for a in 0..n {
            for b in a+1..n {
                let (x,y)=(index[a].min(index[b]),index[a].max(index[b]));
                let (sj,sr)=pairs[x*u+y];
                j[a]+=sj; j[b]+=sj; r[a]+=sr; r[b]+=sr;
            }
        }
        for i in 0..n { j[i]/=(n-1) as f64; r[i]/=(n-1) as f64; }
        Ok(())
    }
}
#[cfg(target_arch="x86_64")]
#[target_feature(enable="popcnt")]
unsafe fn intersection_popcnt(a:&[u64],b:&[u64])->u64 {
    a.iter().zip(b).map(|(x,y)|(x&y).count_ones() as u64).sum()
}
fn intersection(a:&[u64],b:&[u64])->u64 {
    #[cfg(target_arch="x86_64")]
    if std::is_x86_feature_detected!("popcnt") {
        return unsafe { intersection_popcnt(a,b) };
    }
    a.iter().zip(b).map(|(x,y)|(x&y).count_ones() as u64).sum()
}
fn pair(a:&Profile,b:&Profile,t:usize,dot:f64,w:usize)->Score {
    let intersection=intersection(&a.bits[t],&b.bits[t]);
    let union=a.counts[t]+b.counts[t]-intersection;
    let n=w as u128;
    let va=n*a.sq-(a.sum as u128)*(a.sum as u128);
    let vb=n*b.sq-(b.sum as u128)*(b.sum as u128);
    let pearson=if va==0 || vb==0 { f64::NAN } else {
        let cross=(n*(dot as u128)) as i128 - ((a.sum as u128)*(b.sum as u128)) as i128;
        let numerator=cross as f64/w as f64;
        let denom=(va as f64/w as f64).sqrt()*(vb as f64/w as f64).sqrt();
        numerator/(denom+1e-12)
    };
    Score{intersection,union,pearson}
}

#[no_mangle]
pub unsafe extern "C" fn cm_probe(blas:*const c_char,threads:usize)->i32 {
    guarded(-1,||{
        let name=path(blas)?;
        if threads==0 || threads>i32::MAX as usize { return Err("invalid thread count".into()); }
        if !name.is_empty() { let _probe=Blas::open(&name,threads)?; }
        Ok(0)
    })
}
#[no_mangle]
pub unsafe extern "C" fn cm_new(edges:*const u64, ne:usize, taus:*const f64, nt:usize,
    cap:usize, memory_mib:usize, scratch_mib:usize, threads:usize, spool:*const c_char, blas:*const c_char)->*mut Engine {
    guarded(ptr::null_mut(),||Ok(Box::into_raw(Box::new(Engine::new(input(edges,ne)?,input(taus,nt)?,
        cap,memory_mib,scratch_mib,threads,&path(spool)?,&path(blas)?)?))))
}
#[no_mangle]
pub unsafe extern "C" fn cm_free(e:*mut Engine) { if !e.is_null() { drop(Box::from_raw(e)); } }
#[no_mangle]
pub unsafe extern "C" fn cm_add(e:*mut Engine, starts:*const u64, ends:*const u64, nb:usize,
    indptr:*const u64, np:usize, ids:*const u64, ni:usize, profile:*mut u64)->i32 {
    guarded(-1,||{
        let e=e.as_mut().ok_or("null engine")?;
        output(profile,1)?[0]=e.add(input(starts,nb)?,input(ends,nb)?,input(indptr,np)?,input(ids,ni)?)? as u64;
        Ok(0)
    })
}
#[no_mangle]
pub unsafe extern "C" fn cm_stats(e:*mut Engine, id:usize, threshold:usize, values:*mut u64)->i32 {
    guarded(-1,||{
        let e=e.as_ref().ok_or("null engine")?;
        let p=e.profiles.get(id).ok_or("invalid profile ID")?;
        let t=*e.threshold_map.get(threshold).ok_or("invalid threshold ID")?;
        output(values,3)?.copy_from_slice(&[p.sum,p.covered,p.counts[t]]);
        Ok(0)
    })
}
#[no_mangle]
pub unsafe extern "C" fn cm_finish(e:*mut Engine,complete:i32)->i32 {
    guarded(-1,||{ e.as_mut().ok_or("null engine")?.finish(complete!=0)?; Ok(0) })
}
#[no_mangle]
pub unsafe extern "C" fn cm_pair(e:*mut Engine,i:usize,j:usize,t:usize,s:*mut Score)->i32 {
    guarded(-1,||{ output(s,1)?[0]=e.as_mut().ok_or("null engine")?.score(i,j,t)?; Ok(0) })
}
#[no_mangle]
pub unsafe extern "C" fn cm_null(e:*mut Engine,ids:*const u64,n:usize,t:usize,j:*mut f64,r:*mut f64)->i32 {
    guarded(-1,||{ e.as_ref().ok_or("null engine")?.null(input(ids,n)?,t,output(j,n)?,output(r,n)?)?; Ok(0) })
}
#[no_mangle]
pub unsafe extern "C" fn cm_spool_bytes(e:*mut Engine)->u64 { e.as_ref().map(|e|e.written).unwrap_or(0) }


#[cfg(test)]
mod tests {
    use super::*;
    fn fixture(edges:&[u64], cap:usize, name:&str) -> (Engine,std::path::PathBuf) {
        let path=std::env::temp_dir().join(format!("cm-rust-{}-{}.spool",std::process::id(),name));
        let engine=Engine::new(edges,&[0.0,0.5,1.0],cap,128,64,2,path.to_str().unwrap(),"").unwrap();
        (engine,path)
    }
    #[test]
    fn known_integer_geometry_and_pair() {
        let (mut e,path)=fixture(&[0,1,2,3,4,5,6],4,"unit");
        let a=e.add(&[0,2],&[4,5],&[0,1,2],&[0,1]).unwrap();
        let b=e.add(&[1,4],&[3,6],&[0,1,2],&[0,1]).unwrap();
        assert_eq!(e.profiles[a].sum,7);
        assert_eq!(e.profiles[a].sq,11);
        assert_eq!(e.profiles[a].covered,5);
        assert_eq!(e.profiles[b].sum,4);
        assert_eq!(e.profiles[b].covered,4);
        e.finish(true).unwrap();
        let s=e.score(a,b,2).unwrap();
        assert_eq!((s.intersection,s.union),(3,6));
        // a=[1,1,2,2,1,0], b=[0,1,1,0,1,1], cross dot=4.
        let expected=(4.0-7.0*4.0/6.0)/(((11.0f64-49.0/6.0).sqrt()*(4.0f64-16.0/6.0).sqrt())+1e-12);
        assert!((s.pearson-expected).abs()<1e-14);
        let (mut j,mut r)=([0.0;3],[0.0;3]);
        e.null(&[a as u64,b as u64,a as u64],0,&mut j,&mut r).unwrap();
        assert_eq!(j,[0.75,0.5,0.75]);
        let aa=e.score(a,a,0).unwrap().pearson;
        assert!((r[0]-(aa+s.pearson)/2.0).abs()<1e-14);
        assert!((r[1]-s.pearson).abs()<1e-14);
        drop(e);std::fs::remove_file(path).unwrap();
    }
    #[test]
    fn unit_profile_fuses_depth_and_occupancy_across_words() {
        let edges: Vec<_> = (0..=129).collect();
        let (mut e, path) = fixture(&edges, 3, "unit_words");
        let id = e.add(&[62, 126, 63], &[66, 129, 65], &[0, 2, 3], &[1, 0]).unwrap();
        let profile = &e.profiles[id];
        assert_eq!((profile.sum, profile.sq, profile.covered), (9, 13, 7));
        assert_eq!(profile.counts, [7]);
        assert_eq!(profile.bits, [vec![3 << 62, 3 | (3 << 62), 1]]);
        let mut row = [0.0; 129];
        Engine::read_row(&mut e.file, profile, 0, &mut row, &mut Vec::new()).unwrap();
        let expected: Vec<_> = (0..129).map(|base| {
            let depth = [(62..66), (126..129), (63..65)].iter().filter(|r| r.contains(&base)).count();
            depth as f64
        }).collect();
        assert_eq!(row.as_slice(), expected.as_slice());
        drop(e);
        std::fs::remove_file(path).unwrap();
    }
    #[test]
    fn uneven_bins_and_exact_breadth() {
        let (mut e,path)=fixture(&[0,3,5,6],3,"bins");
        let a=e.add(&[0,2],&[4,5],&[0,1,2],&[0,1]).unwrap();
        assert_eq!(e.profiles[a].sum,7);
        assert_eq!(e.profiles[a].sq,25); // [4,3,0]
        assert_eq!(e.profiles[a].covered,5);
        assert_eq!(e.profiles[a].counts,[2,2,2]);
        let b=e.add(&[5],&[6],&[0,1],&[0]).unwrap();
        e.finish(true).unwrap();
        assert_eq!(e.score(a,b,1).unwrap().intersection,0);
        assert_eq!(e.score(a,b,1).unwrap().union,3);
        drop(e);std::fs::remove_file(path).unwrap();
    }
    #[test]
    fn degenerate_and_partial() {
        let (mut e,path)=fixture(&[0,1,2],3,"constant");
        let a=e.add(&[0],&[2],&[0,1],&[0]).unwrap();
        let b=e.add(&[],&[],&[0],&[]).unwrap();
        e.finish(false).unwrap();
        let s=e.score(a,b,0).unwrap();
        assert_eq!((s.intersection,s.union),(0,2));
        assert!(s.pearson.is_nan());
        drop(e);std::fs::remove_file(path).unwrap();
    }
}
