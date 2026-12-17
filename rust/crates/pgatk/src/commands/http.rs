//! Shared HTTP agents for all downloaders and API clients.
//!
//! The `ureq` crate is built with `proxy-from-env` and `native-certs`, so
//! every agent created here honours `HTTP_PROXY`/`HTTPS_PROXY`/`NO_PROXY` and
//! verifies TLS against the operating system trust store.

use std::sync::OnceLock;
use std::time::Duration;

const CONNECT_TIMEOUT: Duration = Duration::from_secs(30);
const IO_TIMEOUT: Duration = Duration::from_secs(300);

fn configured_agent() -> ureq::Agent {
    ureq::AgentBuilder::new()
        // A total timeout would abort multi-gigabyte downloads. Bound
        // connection setup and inactivity instead; callers use a per-request
        // `.timeout(...)` when they need a total deadline for small API calls.
        .timeout_connect(CONNECT_TIMEOUT)
        .timeout_read(IO_TIMEOUT)
        .timeout_write(IO_TIMEOUT)
        .build()
}

/// Agent for file downloads and long-lived archive transfers.
pub fn download_agent() -> &'static ureq::Agent {
    static AGENT: OnceLock<ureq::Agent> = OnceLock::new();
    AGENT.get_or_init(configured_agent)
}

/// Agent for JSON API calls. Callers set a per-request timeout where needed.
pub fn api_agent() -> &'static ureq::Agent {
    static AGENT: OnceLock<ureq::Agent> = OnceLock::new();
    AGENT.get_or_init(configured_agent)
}
