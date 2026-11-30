//! Timestamped progress for native assembly runs. The terminal keeps its
//! existing progress format so callers can continue parsing stderr.
use std::fmt;
use std::fs::{self, File, OpenOptions};
use std::io::Write;
use std::path::Path;
use std::sync::Mutex;
use std::time::{Instant, SystemTime, UNIX_EPOCH};

use anyhow::Result;

pub(crate) const NAME: &str = "ovasm.log";
pub(crate) const BUILD_COMMIT: Option<&str> = option_env!("OVASM_BUILD_COMMIT");
pub(crate) const BUILD_DIRTY: Option<&str> = option_env!("OVASM_BUILD_DIRTY");

#[derive(Clone)]
pub(crate) struct Timing {
    pub start_time_utc: String,
    pub end_time_utc: String,
    pub elapsed: String,
    pub seconds: f64,
    pub cpu_seconds: Option<f64>,
    pub peak_rss_mib: Option<f64>,
    pub log_written: bool,
}

struct ActiveRun {
    file: Option<File>,
    start_time_utc: String,
    clock: Instant,
    cpu_start: Option<f64>,
    timing: Option<Timing>,
}

static ACTIVE: Mutex<Option<ActiveRun>> = Mutex::new(None);

fn timestamp(at: SystemTime) -> String {
    let epoch = at.duration_since(UNIX_EPOCH).unwrap_or_default();
    let seconds = epoch.as_secs();
    // Convert UTC days since the Unix epoch to the proleptic Gregorian date.
    let day = (seconds / 86_400) as i64 + 719_468;
    let era = day.div_euclid(146_097);
    let day_of_era = day - era * 146_097;
    let year_of_era = (day_of_era - day_of_era / 1460 + day_of_era / 36_524
        - day_of_era / 146_096) / 365;
    let day_of_year = day_of_era - (365 * year_of_era + year_of_era / 4 - year_of_era / 100);
    let month_of_year = (5 * day_of_year + 2) / 153;
    let date = day_of_year - (153 * month_of_year + 2) / 5 + 1;
    let month = month_of_year + if month_of_year < 10 { 3 } else { -9 };
    let year = 400 * era + year_of_era + i64::from(month <= 2);
    let h = seconds / 3600 % 24;
    let min = seconds / 60 % 60;
    let s = seconds % 60;
    let ms = epoch.subsec_millis();
    format!("{year:04}-{month:02}-{date:02}T{h:02}:{min:02}:{s:02}.{ms:03}Z")
}

pub(crate) fn elapsed(seconds: f64) -> String {
    if seconds > 3600.0 {
        let s = seconds.round() as u64;
        format!("{} h {:02} min {:02} s", s / 3600, s / 60 % 60, s % 60)
    } else if seconds > 300.0 {
        format!("{:.2} min", seconds / 60.0)
    } else {
        format!("{seconds:.3} s")
    }
}

pub(crate) fn duration(seconds: Option<f64>) -> String {
    seconds.map_or_else(|| "unavailable".into(), elapsed)
}

pub(crate) fn memory(mib: Option<f64>) -> String {
    match mib {
        Some(mib) if mib >= 1024.0 => format!("{:.3} GiB", mib / 1024.0),
        Some(mib) => format!("{mib:.2} MiB"),
        None => "unavailable".into(),
    }
}

pub(crate) fn arguments() -> Vec<String> {
    std::env::args_os().map(|arg| arg.to_string_lossy().into_owned()).collect()
}

pub(crate) fn command(args: &[String]) -> String {
    let mut command = String::new();
    for (i, arg) in args.iter().enumerate() {
        if i > 0 {
            command.push(' ');
        }
        if !arg.is_empty() && arg.bytes().all(|b| {
            b.is_ascii_alphanumeric() || b"_./:=@+,-".contains(&b) || (cfg!(windows) && b == b'\\')
        }) {
            command.push_str(arg);
        } else {
            if cfg!(windows) && i == 0 {
                command.push_str("& ");
            }
            command.push('\'');
            command.push_str(&arg.replace('\'', if cfg!(windows) { "''" } else { "'\\''" }));
            command.push('\'');
        }
    }
    command
}

impl ActiveRun {
    fn line(&mut self, at: &str, message: &str) {
        let Some(file) = &mut self.file else { return; };
        for line in message.split('\n') {
            if let Err(error) = writeln!(file, "{at} {}", line.trim_end_matches('\r')) {
                std::eprintln!("[ovasm] cannot write {NAME}: {error}");
                self.file = None;
                break;
            }
        }
    }
}

pub(crate) fn emit(args: fmt::Arguments<'_>) {
    let mut current = ACTIVE.lock().unwrap_or_else(std::sync::PoisonError::into_inner);
    if let Some(run) = current.as_mut() {
        let message = args.to_string();
        run.line(&timestamp(SystemTime::now()), &message);
        std::eprintln!("{message}");
    } else {
        std::eprintln!("{args}");
    }
}

pub(crate) fn detail(args: fmt::Arguments<'_>) {
    let mut current = ACTIVE.lock().unwrap_or_else(std::sync::PoisonError::into_inner);
    if let Some(run) = current.as_mut().filter(|run| run.file.is_some()) {
        run.line(&timestamp(SystemTime::now()), &args.to_string());
    }
}

pub(crate) fn finish(status: &str) -> Option<Timing> {
    let mut current = ACTIVE.lock().unwrap_or_else(std::sync::PoisonError::into_inner);
    let run = current.as_mut()?;
    if let Some(timing) = &run.timing {
        return Some(timing.clone());
    }
    let seconds = run.clock.elapsed().as_secs_f64();
    let cpu_seconds = crate::metrics::cpu_seconds()
        .zip(run.cpu_start)
        .map(|(end, start)| (end - start).max(0.0));
    let mut timing = Timing {
        start_time_utc: run.start_time_utc.clone(),
        end_time_utc: timestamp(SystemTime::now()),
        elapsed: elapsed(seconds),
        seconds,
        cpu_seconds,
        peak_rss_mib: crate::metrics::vm_hwm_mb(),
        log_written: false,
    };
    let message = format!("[ovasm:main] Assembly finished ({status}) in {}", timing.elapsed);
    run.line(&timing.end_time_utc, &message);
    std::eprintln!("{message}");
    let resources = format!(
        "[ovasm:main] Real time: {} | CPU: {} | Peak RSS: {}",
        timing.elapsed, duration(timing.cpu_seconds), memory(timing.peak_rss_mib)
    );
    run.line(&timing.end_time_utc, &resources);
    std::eprintln!("{resources}");
    timing.log_written = run.file.is_some();
    run.timing = Some(timing.clone());
    Some(timing)
}

pub(crate) fn record(out: &Path, work: impl FnOnce() -> Result<()>) -> Result<()> {
    {
        let mut current = ACTIVE.lock().unwrap_or_else(std::sync::PoisonError::into_inner);
        if current.is_some() {
            return Err(anyhow::anyhow!("another assembly run is already logging in this process"));
        }
        let at = timestamp(SystemTime::now());
        let clock = Instant::now();
        let cpu_start = crate::metrics::cpu_seconds();
        let file = match fs::create_dir_all(out)
            .and_then(|()| OpenOptions::new().create(true).append(true).open(out.join(NAME)))
        {
            Ok(file) => Some(file),
            Err(error) => {
                std::eprintln!("[ovasm] cannot open {}: {error}", out.join(NAME).display());
                None
            }
        };
        let mut run = ActiveRun { file, start_time_utc: at.clone(), clock, cpu_start, timing: None };
        run.line(&at, &format!("[ovasm:main] Assembly started | PID {}", std::process::id()));
        let cmd = format!("[ovasm:main] CMD: {}", command(&arguments()));
        run.line(&at, &cmd);
        std::eprintln!("{cmd}");
        let cwd = std::env::current_dir().ok();
        run.line(&at, &format!(
            "[ovasm:main] Build: {} | commit: {} | modified source: {} | {}-{} | cwd: {}",
            env!("CARGO_PKG_VERSION"), BUILD_COMMIT.unwrap_or("unavailable"),
            BUILD_DIRTY.unwrap_or("unavailable"), std::env::consts::OS, std::env::consts::ARCH,
            cwd.as_deref().map_or_else(|| "unavailable".into(), |p| p.display().to_string()),
        ));
        *current = Some(run);
    }
    let outcome = work();
    if let Err(error) = &outcome {
        emit(format_args!("[ovasm] Error: {error:#}"));
        let unreported = ACTIVE.lock().unwrap_or_else(std::sync::PoisonError::into_inner)
            .as_ref().filter(|run| run.timing.is_none()).map(|run| run.clock.elapsed().as_secs_f64());
        if let Some(seconds) = unreported {
            let report = Err(anyhow::anyhow!("{error:#}"));
            if let Err(write_error) = crate::result::write(out, &report, seconds) {
                emit(format_args!("[ovasm] cannot write a failure report: {write_error:#}"));
            }
        }
    }
    finish(if outcome.is_ok() { "complete" } else { "failed" });
    ACTIVE.lock().unwrap_or_else(std::sync::PoisonError::into_inner).take();
    outcome
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::time::Duration;

    #[test]
    fn run_log_formats_utc_and_elapsed_thresholds() {
        assert_eq!(timestamp(UNIX_EPOCH), "1970-01-01T00:00:00.000Z");
        assert_eq!(
            timestamp(UNIX_EPOCH + Duration::from_millis(951_782_400_125)),
            "2000-02-29T00:00:00.125Z"
        );
        assert_eq!(elapsed(300.0), "300.000 s");
        assert_eq!(elapsed(301.0), "5.02 min");
        assert_eq!(elapsed(3600.0), "60.00 min");
        assert_eq!(elapsed(3661.0), "1 h 01 min 01 s");
    }

    #[test]
    fn command_quotes_paths_and_metacharacters() {
        let args = ["ovasm", "run", "hifi", "--reads", "sample one's.fq.gz", "", "$value"]
            .map(str::to_owned);
        let expected = if cfg!(windows) {
            "ovasm run hifi --reads 'sample one''s.fq.gz' '' '$value'"
        } else {
            "ovasm run hifi --reads 'sample one'\\''s.fq.gz' '' '$value'"
        };
        assert_eq!(command(&args), expected);
    }
}
