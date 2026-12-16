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
