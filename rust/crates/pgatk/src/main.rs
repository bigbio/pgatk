use std::process::ExitCode;

use pgatk::cli::VERSION;
use pgatk::{run_argv, RunError};

fn main() -> ExitCode {
    let raw: Vec<String> = std::env::args().skip(1).collect();

    // Click's global version flag is `--version` only (no `-V`).
    if raw.first().map(String::as_str) == Some("--version") {
        println!("pgatk, version {VERSION}");
        return ExitCode::SUCCESS;
    }

    match run_argv(raw) {
        Ok(()) => ExitCode::SUCCESS,
        Err(RunError::Clap(err)) => {
            let _ = err.print();
            ExitCode::from(if err.use_stderr() { 2 } else { 0 })
        }
        Err(RunError::Command(err)) => {
            let message = format!("{err:#}");
            let message = message.strip_prefix("error: ").unwrap_or(&message);
            eprintln!("Error: {message}");
            ExitCode::from(1)
        }
    }
}
