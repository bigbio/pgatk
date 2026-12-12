//! Minimal stderr logger matching pgatk's Python log line shape.
//!
//! Log text is not part of the byte-for-byte parity contract (timestamps and
//! Python module names differ), but the level, logger name and message values
//! are useful for diagnosing parity runs.

use std::sync::atomic::{AtomicU8, Ordering};

use chrono::Local;
use serde_yaml::Value;

use crate::config::{as_string, lookup};

const DEBUG: u8 = 10;
const INFO: u8 = 20;
const WARNING: u8 = 30;
const ERROR: u8 = 40;

static LEVEL: AtomicU8 = AtomicU8::new(DEBUG);
const LOGGER_NAME: &str = "pgatk.toolbox.general";

pub fn set_level(level: u8) {
    LEVEL.store(level, Ordering::Relaxed);
}

pub fn level_from_name(name: &str) -> u8 {
    match name.to_ascii_uppercase().as_str() {
        "DEBUG" => DEBUG,
        "INFO" => INFO,
        "WARNING" | "WARN" => WARNING,
        "ERROR" => ERROR,
        _ => DEBUG,
    }
}

/// Configure the level from a service config's `logger.loglevel` value.
pub fn init_from_config(root: &Value) {
    if let Some(level) = lookup(root, &["logger", "loglevel"]).and_then(as_string) {
        set_level(level_from_name(&level));
    }
}

pub fn enabled(level: u8) -> bool {
    level >= LEVEL.load(Ordering::Relaxed)
}

pub fn log(level: u8, message: &str) {
    if !enabled(level) {
        return;
    }
    let label = match level {
        DEBUG => "DEBUG",
        INFO => "INFO",
        WARNING => "WARNING",
        ERROR => "ERROR",
        _ => "INFO",
    };
    let now = Local::now();
    let ts = format!(
        "{},{:03}",
        now.format("%Y-%m-%d %H:%M:%S"),
        now.timestamp_subsec_millis()
    );
    eprintln!("{ts} [{label:>7}][{LOGGER_NAME:>28}] {message}");
}

pub fn debug(message: &str) {
    log(DEBUG, message);
}

pub fn info(message: &str) {
    log(INFO, message);
}

pub fn warning(message: &str) {
    log(WARNING, message);
}

pub fn error(message: &str) {
    log(ERROR, message);
}
