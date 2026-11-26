//! Per-stage wall time, CPU time, and stage-local `VmRSS` sampling.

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

/// Current process resident set size (`VmRSS`) in KiB on Linux.
pub fn vm_rss_kb() -> Option<u64> {
    #[cfg(target_os = "linux")]
    {
        parse_proc_status_kb("VmRSS:")
    }
    #[cfg(not(target_os = "linux"))]
    {
        None
    }
}

/// Current process resident set size (`VmRSS`) in MiB on Linux.
#[allow(dead_code)]
pub fn vm_rss_mb() -> Option<f64> {
    vm_rss_kb().map(|kb| kb as f64 / 1024.0)
}

/// Process high-water mark RSS (`VmHWM`) in MiB on Linux.
pub fn vm_hwm_mb() -> Option<f64> {
    #[cfg(target_os = "linux")]
    {
        parse_proc_status_kb("VmHWM:").map(|kb| kb as f64 / 1024.0)
    }
    #[cfg(not(target_os = "linux"))]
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
    #[cfg(not(target_os = "linux"))]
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

/// RAII stage timer + 200 ms `VmRSS` peak tracker (wakes immediately on drop/finish).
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
        let initial_kb = vm_rss_kb().unwrap_or(0);
        let peak_kb = Arc::new(AtomicU64::new(initial_kb));
        let stop = Arc::new((Mutex::new(false), Condvar::new()));
        let sampler = if cfg!(target_os = "linux") {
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
        let stage_peak_rss_mb = if cfg!(target_os = "linux") {
            let kb = self.peak_kb.load(Ordering::Relaxed);
            (kb > 0).then(|| kb as f64 / 1024.0)
        } else {
            None
        };
        StageRecord {
            stage: std::mem::take(&mut self.stage),
            elapsed_seconds,
            cpu_seconds,
            stage_peak_rss_mb,
            peak_rss_mb: vm_hwm_mb(),
            detail,
        }
    }
}

impl Drop for StageGuard {
    fn drop(&mut self) {
        self.shutdown();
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
        if cfg!(target_os = "linux") {
            assert!(rec.cpu_seconds.is_some());
            assert!(rec.stage_peak_rss_mb.unwrap_or(0.0) > 0.0);
        } else {
            assert!(rec.cpu_seconds.is_none());
            assert!(rec.stage_peak_rss_mb.is_none());
        }
    }
}
