//! Opt-in NHB trace. Default builds compile out the entire timing interface.
//! Event timestamps have a shared monotonic origin. CPU is per calling thread.
use super::{guarded, output};
use std::ffi::{c_int, c_long};
use std::sync::{Mutex, OnceLock};
use std::time::Instant;

#[cfg(not(all(target_os = "linux", target_pointer_width = "64")))]
compile_error!("kernel-timing requires 64-bit Linux");

#[repr(u64)]
#[derive(Clone, Copy)]
pub(super) enum Phase {
    SamplingBatch = 1,
    WorkerPhase,
    ThreadSpawn,
    ThreadJoin,
    PermutationAllocation,
    PermutationInitialization,
    Shuffle,
    NearestPrefix,
    EvidenceAggregation,
    FragmentDeduplication,
    SelectedIdSha256,
    EngineAdd,
    ProfileSpool,
    PermutationBuffer,
    SelectedIdsBuffer,
    FragmentIdsBuffer,
    ProfileMassBuffer,
    ProfileBreadthBuffer,
    ProfileDepthBuffer,
}

#[repr(C)]
#[derive(Clone, Copy)]
pub struct Event {
    phase: u64,
    start_ns: u64,
    end_ns: u64,
    thread_cpu_ns: u64,
    capacity_bytes: u64,
    allocations: u64,
}

#[repr(C)]
struct Timespec {
    seconds: c_long,
    nanoseconds: c_long,
}

extern "C" {
    fn clock_gettime(clock: c_int, result: *mut Timespec) -> c_int;
}

const THREAD_CPU_CLOCK: c_int = 3;
const MAX_EVENTS: usize = 1 << 20;
static ORIGIN: OnceLock<Instant> = OnceLock::new();
static EVENTS: Mutex<Vec<Event>> = Mutex::new(Vec::new());

fn wall_ns() -> u64 {
    ORIGIN.get_or_init(Instant::now).elapsed().as_nanos() as u64
}

fn cpu_ns() -> Option<u64> {
    let mut time = Timespec { seconds: 0, nanoseconds: 0 };
    let code = unsafe { clock_gettime(THREAD_CPU_CLOCK, &mut time) };
    (code == 0).then(|| time.seconds as u64 * 1_000_000_000 + time.nanoseconds as u64)
}

fn record(event: Event) {
    let mut events = EVENTS.lock().unwrap();
    if events.len() < MAX_EVENTS {
        events.push(event);
    }
}

pub(super) struct Timer {
    phase: Phase,
    start_ns: u64,
    cpu_start_ns: Option<u64>,
}

impl Timer {
    pub(super) fn start(phase: Phase) -> Self {
        Self { phase, start_ns: wall_ns(), cpu_start_ns: cpu_ns() }
    }
}

impl Drop for Timer {
    fn drop(&mut self) {
        let end_ns = wall_ns();
        let cpu = self.cpu_start_ns.zip(cpu_ns()).map_or(u64::MAX, |(a, b)| b - a);
        record(Event { phase: self.phase as u64, start_ns: self.start_ns, end_ns,
                       thread_cpu_ns: cpu, capacity_bytes: 0, allocations: 0 });
    }
}

pub(super) fn buffer<T>(phase: Phase, buffer: &Vec<T>, allocated: bool) {
    let bytes = buffer.capacity() * std::mem::size_of::<T>();
    let now = wall_ns();
    record(Event { phase: phase as u64, start_ns: now, end_ns: now, thread_cpu_ns: 0,
                   capacity_bytes: bytes as u64, allocations: u64::from(bytes > 0 && allocated) });
}

// Diagnostic callers read once after the synchronous query has finished.
#[no_mangle]
pub extern "C" fn cm_kernel_timing_count() -> usize {
    guarded(usize::MAX, || {
        let events = EVENTS.lock().unwrap();
        if events.len() == MAX_EVENTS { return Err("kernel trace capacity exhausted".into()); }
        Ok(events.len())
    })
}

#[no_mangle]
pub unsafe extern "C" fn cm_kernel_timing_copy(events_out: *mut Event, len: usize) -> i32 {
    guarded(-1, || {
        let events = EVENTS.lock().unwrap();
        if len != events.len() || len >= MAX_EVENTS {
            return Err("kernel trace changed or is incomplete".into());
        }
        if len != 0 {
            output(events_out, len)?.copy_from_slice(&events);
        }
        Ok(0)
    })
}
