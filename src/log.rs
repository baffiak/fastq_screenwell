//! Run log: every message goes to stderr and to fastq_screenwell.log.

use std::fs::File;
use std::io::Write;
use std::sync::{Mutex, OnceLock};
use std::time::Instant;

static LOG: OnceLock<(Mutex<File>, Instant)> = OnceLock::new();

pub fn init(f: File, t0: Instant) {
    let _ = LOG.set((Mutex::new(f), t0));
}

pub fn msg(m: &str) {
    let t = LOG.get().map(|l| l.1.elapsed().as_secs_f64()).unwrap_or(0.0);
    let line = format!("[{:>8.1}s] {}", t, m);
    eprintln!("{line}");
    if let Some((f, _)) = LOG.get() {
        if let Ok(mut f) = f.lock() {
            let _ = writeln!(f, "{line}");
        }
    }
}

/// Log the reason and stop the run.
pub fn fatal(m: &str) -> ! {
    msg(&format!("ERROR: {m}"));
    std::process::exit(2)
}

/// (current, peak) resident memory in bytes, from /proc/self/status.
pub fn rss() -> (u64, u64) {
    let s = std::fs::read_to_string("/proc/self/status").unwrap_or_default();
    let get = |key: &str| {
        s.lines()
            .find(|l| l.starts_with(key))
            .and_then(|l| l.split_whitespace().nth(1))
            .and_then(|v| v.parse::<u64>().ok())
            .map(|kb| kb * 1024)
            .unwrap_or(0)
    };
    (get("VmRSS:"), get("VmHWM:"))
}

/// Reset the peak (VmHWM) to the current resident memory; false if not supported.
pub fn reset_peak() -> bool {
    std::fs::write("/proc/self/clear_refs", "5").is_ok()
}

/// Log real memory for a stage next to the prediction (GB), then reset the peak.
pub fn mem(stage: &str, predicted: f64) {
    let (cur, peak) = rss();
    let gb = |b: u64| b as f64 / 1e9;
    msg(&format!(
        "memory {stage}: peak {:.1} GB, now {:.1} GB; predicted peak {:.1} GB",
        gb(peak),
        gb(cur),
        predicted
    ));
    reset_peak();
}
