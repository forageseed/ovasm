//! Per-stage wall time, process CPU time, and resident memory sampling.

use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Condvar, Mutex};
use std::thread::{self, JoinHandle};
use std::time::{Duration, Instant};

use serde::{Deserialize, Serialize};
use serde_json::Value;

const SAMPLE_INTERVAL: Duration = Duration::from_millis(200);

/// Timing and memory record for one pipeline step or submodule phase.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StageRecord {
    pub stage: String,
    pub elapsed_seconds: f64,
    pub cpu_seconds: Option<f64>,
    pub stage_peak_rss_mb: Option<f64>,
    pub peak_rss_mb: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub detail: Option<Value>,
}

/// Current process resident memory in KiB (Linux RSS or Windows working set).
pub fn vm_rss_kb() -> Option<u64> {
    #[cfg(target_os = "linux")]
    {
        parse_proc_status_kb("VmRSS:")
    }
    #[cfg(windows)]
    {
        windows::memory().map(|m| m.working_set / 1024)
    }
    #[cfg(not(any(target_os = "linux", windows)))]
    {
        None
    }
}

/// Current process resident memory in MiB.
#[allow(dead_code)]
pub fn vm_rss_mb() -> Option<f64> {
    vm_rss_kb().map(|kb| kb as f64 / 1024.0)
}

/// Process peak resident memory in MiB.
pub fn vm_hwm_mb() -> Option<f64> {
    #[cfg(target_os = "linux")]
    {
        parse_proc_status_kb("VmHWM:").map(|kb| kb as f64 / 1024.0)
    }
    #[cfg(windows)]
    {
        windows::memory().map(|m| m.peak_working_set as f64 / (1024.0 * 1024.0))
    }
    #[cfg(not(any(target_os = "linux", windows)))]
    {
        None
    }
}

/// Ask glibc on Linux to return free heap arenas to the OS between heavy stages.
pub fn trim_allocator() {
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    {
        extern "C" {
            fn malloc_trim(pad: usize) -> i32;
        }
        unsafe {
            let _ = malloc_trim(0);
        }
    }
}

/// Total user + system CPU seconds consumed by the current process.
pub fn cpu_seconds() -> Option<f64> {
    #[cfg(target_os = "linux")]
    {
        #[repr(C)]
        #[derive(Default)]
        struct TimeVal {
            tv_sec: isize,
            tv_usec: isize,
        }
        #[repr(C)]
        #[derive(Default)]
        struct Rusage {
            ru_utime: TimeVal,
            ru_stime: TimeVal,
            _rest: [isize; 14],
        }
        extern "C" {
            fn getrusage(who: i32, usage: *mut Rusage) -> i32;
        }
        let mut usage = Rusage::default();
        // RUSAGE_SELF == 0 on Linux.
        let rc = unsafe { getrusage(0, &mut usage) };
        if rc != 0 {
            return None;
        }
        let user = usage.ru_utime.tv_sec as f64 + usage.ru_utime.tv_usec as f64 * 1e-6;
        let sys = usage.ru_stime.tv_sec as f64 + usage.ru_stime.tv_usec as f64 * 1e-6;
        Some(user + sys)
    }
    #[cfg(windows)]
    {
        windows::cpu_seconds()
    }
    #[cfg(not(any(target_os = "linux", windows)))]
    {
        None
    }
}

#[cfg(target_os = "linux")]
fn parse_proc_status_kb(key: &str) -> Option<u64> {
    let text = std::fs::read_to_string("/proc/self/status").ok()?;
    let line = text.lines().find(|l| l.starts_with(key))?;
    line.split_whitespace().nth(1)?.parse::<u64>().ok()
}

#[cfg(windows)]
mod windows {
    use std::ffi::c_void;
    use std::mem::size_of;

    #[repr(C)]
    #[derive(Default)]
    struct FileTime {
        low: u32,
        high: u32,
    }

    impl FileTime {
        fn seconds(&self) -> f64 {
            ((u64::from(self.high) << 32) | u64::from(self.low)) as f64 * 1e-7
        }
    }

    #[repr(C)]
    #[derive(Default)]
    struct ProcessMemoryCounters {
        size: u32,
        page_faults: u32,
        peak_working_set: usize,
        working_set: usize,
        pool_and_pagefile: [usize; 6],
    }

    #[link(name = "kernel32")]
    extern "system" {
        fn GetCurrentProcess() -> *mut c_void;
        fn GetProcessTimes(
            process: *mut c_void,
            creation: *mut FileTime,
            exit: *mut FileTime,
            kernel: *mut FileTime,
            user: *mut FileTime,
        ) -> i32;
        fn K32GetProcessMemoryInfo(
            process: *mut c_void,
            counters: *mut ProcessMemoryCounters,
            size: u32,
        ) -> i32;
    }

    pub(super) struct Memory {
        pub working_set: u64,
        pub peak_working_set: u64,
    }

    pub(super) fn memory() -> Option<Memory> {
        let size = size_of::<ProcessMemoryCounters>() as u32;
        let mut counters = ProcessMemoryCounters { size, ..Default::default() };
        // The pseudo-handle needs no close. The output matches PROCESS_MEMORY_COUNTERS.
        let ok = unsafe { K32GetProcessMemoryInfo(GetCurrentProcess(), &mut counters, size) };
        (ok != 0).then(|| Memory {
            working_set: counters.working_set as u64,
            peak_working_set: counters.peak_working_set as u64,
        })
    }

    pub(super) fn cpu_seconds() -> Option<f64> {
        let [mut creation, mut exit, mut kernel, mut user] = [(); 4].map(|()| FileTime::default());
        let ok = unsafe { GetProcessTimes(GetCurrentProcess(), &mut creation, &mut exit, &mut kernel, &mut user) };
        (ok != 0).then(|| kernel.seconds() + user.seconds())
    }
}

/// RAII stage timer and 200 ms resident-memory peak tracker.
pub struct StageGuard {
    stage: String,
    start: Instant,
    cpu_start: Option<f64>,
    peak_kb: Arc<AtomicU64>,
    stop: Arc<(Mutex<bool>, Condvar)>,
    sampler: Option<JoinHandle<()>>,
}

impl StageGuard {
    pub fn start(stage: impl Into<String>) -> Self {
        let stage = stage.into();
        crate::run_log::detail(format_args!("[ovasm::stage] {stage} | start"));
        let initial_kb = vm_rss_kb().unwrap_or(0);
        let peak_kb = Arc::new(AtomicU64::new(initial_kb));
        let stop = Arc::new((Mutex::new(false), Condvar::new()));
        let sampler = if initial_kb > 0 {
            let peak = Arc::clone(&peak_kb);
            let stop_flag = Arc::clone(&stop);
            Some(thread::spawn(move || {
                let (lock, cvar) = &*stop_flag;
                let mut stopped = lock.lock().unwrap();
                while !*stopped {
                    let (next, _) = cvar.wait_timeout(stopped, SAMPLE_INTERVAL).unwrap();
                    stopped = next;
                    if let Some(kb) = vm_rss_kb() {
                        peak.fetch_max(kb, Ordering::Relaxed);
                    }
                }
            }))
        } else {
            None
        };
        Self {
            stage,
            start: Instant::now(),
            cpu_start: cpu_seconds(),
            peak_kb,
            stop,
            sampler,
        }
    }

    fn shutdown(&mut self) {
        if let Some(kb) = vm_rss_kb() {
            self.peak_kb.fetch_max(kb, Ordering::Relaxed);
        }
        {
            let (lock, cvar) = &*self.stop;
            if let Ok(mut stopped) = lock.lock() {
                *stopped = true;
                cvar.notify_all();
            }
        }
        if let Some(handle) = self.sampler.take() {
            let _ = handle.join();
        }
    }

    pub fn finish(self) -> StageRecord {
        self.into_record(None)
    }

    pub fn finish_with(self, detail: Value) -> StageRecord {
        self.into_record(Some(detail))
    }

    fn into_record(mut self, detail: Option<Value>) -> StageRecord {
        self.shutdown();
        let elapsed_seconds = self.start.elapsed().as_secs_f64();
        let cpu_end = cpu_seconds();
        let cpu_seconds = match (self.cpu_start, cpu_end) {
            (Some(a), Some(b)) => Some((b - a).max(0.0)),
            _ => None,
        };
        let kb = self.peak_kb.load(Ordering::Relaxed);
        let record = StageRecord {
            stage: std::mem::take(&mut self.stage),
            elapsed_seconds,
            cpu_seconds,
            stage_peak_rss_mb: (kb > 0).then(|| kb as f64 / 1024.0),
            peak_rss_mb: vm_hwm_mb(),
            detail,
        };
        crate::run_log::detail(format_args!(
            "[ovasm::stage] {} | done | wall: {} | CPU: {} | sampled RSS peak: {}",
            record.stage, crate::run_log::elapsed(record.elapsed_seconds),
            crate::run_log::duration(record.cpu_seconds), crate::run_log::memory(record.stage_peak_rss_mb)
        ));
        if let Some(detail) = &record.detail {
            crate::run_log::detail(format_args!("[ovasm::stage] {} | counters: {detail}", record.stage));
        }
        record
    }
}

impl Drop for StageGuard {
    fn drop(&mut self) {
        self.shutdown();
        if !self.stage.is_empty() {
            crate::run_log::detail(format_args!(
                "[ovasm::stage] {} | interrupted | wall: {}",
                self.stage, crate::run_log::elapsed(self.start.elapsed().as_secs_f64())
            ));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stage_guard_records_elapsed_and_wakes_promptly() {
        let wall = Instant::now();
        let guard = StageGuard::start("unit_test_stage");
        std::thread::sleep(Duration::from_millis(10));
        let rec = guard.finish();
        assert_eq!(rec.stage, "unit_test_stage");
        assert!(rec.elapsed_seconds >= 0.005);
        assert!(
            wall.elapsed() < Duration::from_millis(150),
            "StageGuard shutdown blocked instead of waking on Condvar"
        );
        if cfg!(any(target_os = "linux", windows)) {
            assert!(rec.cpu_seconds.is_some());
            assert!(rec.stage_peak_rss_mb.unwrap_or(0.0) > 0.0);
        } else {
            assert!(rec.cpu_seconds.is_none());
            assert!(rec.stage_peak_rss_mb.is_none());
        }
    }
}
