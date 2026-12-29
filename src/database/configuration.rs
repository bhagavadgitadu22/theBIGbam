//! Memory detection, DuckDB budgets, and bulk-write connection settings.

use anyhow::{Context, Result};
use duckdb::Connection;

pub(crate) fn detect_available_memory_gb() -> (u64, &'static str) {
    let mut limits = scheduler_memory_limits();
    limits.extend(cgroup_memory_limits());
    if let Some(gb) = physical_memory_gb() {
        limits.push((gb, "procmeminfo"));
    }
    limits
        .into_iter()
        .min_by_key(|(gb, _)| *gb)
        .unwrap_or((16, "default"))
}

/// Preserve scheduler precedence when multiple limits have the same value.
fn scheduler_memory_limits() -> Vec<(u64, &'static str)> {
    let mut limits = Vec::new();
    if let Ok(val) = std::env::var("SLURM_MEM_PER_NODE") {
        if let Ok(mb) = val.trim().parse::<u64>() {
            if mb > 0 {
                limits.push((mb / 1024, "SLURM_MEM_PER_NODE"));
            }
        }
    }
    if let (Ok(per_cpu), Ok(cpus)) = (
        std::env::var("SLURM_MEM_PER_CPU"),
        std::env::var("SLURM_JOB_CPUS_PER_NODE"),
    ) {
        if let (Ok(mb), Ok(n)) = (
            per_cpu.trim().parse::<u64>(),
            cpus.trim()
                .split(|c: char| !c.is_ascii_digit())
                .next()
                .unwrap_or("")
                .parse::<u64>(),
        ) {
            if mb > 0 && n > 0 {
                limits.push((mb.saturating_mul(n) / 1024, "SLURM_MEM_PER_CPU"));
            }
        }
    }
    limits
}

fn cgroup_memory_limits() -> Vec<(u64, &'static str)> {
    let mut limits = Vec::new();
    if let Ok(cgroup_info) = std::fs::read_to_string("/proc/self/cgroup") {
        // Check v2 before v1, preserving the original order for equal limits.
        for line in cgroup_info.lines() {
            if line.starts_with("0::/") {
                if let Some(gb) = read_cgroup_limit(
                    line.trim_start_matches("0::"),
                    "/sys/fs/cgroup",
                    "memory.max",
                    parse_cgroupv2_limit,
                ) {
                    limits.push((gb, "cgroup-v2"));
                }
            }
        }
        for line in cgroup_info.lines() {
            let parts: Vec<&str> = line.splitn(3, ':').collect();
            if parts.len() == 3 && parts[1].split(',').any(|c| c == "memory") {
                if let Some(gb) = read_cgroup_limit(
                    parts[2],
                    "/sys/fs/cgroup/memory",
                    "memory.limit_in_bytes",
                    parse_cgroupv1_limit,
                ) {
                    limits.push((gb, "cgroup-v1"));
                }
            }
        }
    }
    limits
}

fn physical_memory_gb() -> Option<u64> {
    let contents = std::fs::read_to_string("/proc/meminfo").ok()?;
    contents
        .lines()
        .filter(|line| line.starts_with("MemTotal:"))
        .filter_map(|line| line.split_whitespace().nth(1)?.parse::<u64>().ok())
        .map(|kb| kb / (1024 * 1024))
        .min()
}

/// Find the strictest limit across the process cgroup and all its ancestors.
fn read_cgroup_limit(
    cgroup_path: &str,
    root: &str,
    filename: &str,
    parse_limit: fn(&str) -> Option<u64>,
) -> Option<u64> {
    let mut dir = format!("{root}{cgroup_path}");
    let mut limit: Option<u64> = None;
    loop {
        if let Ok(contents) = std::fs::read_to_string(format!("{dir}/{filename}")) {
            if let Some(gb) = parse_limit(&contents) {
                limit = Some(limit.map_or(gb, |old| old.min(gb)));
            }
        }
        if dir == root {
            break;
        }
        dir = match dir.rsplit_once('/') {
            Some((parent, _)) if !parent.is_empty() => parent.to_string(),
            _ => break,
        };
    }
    limit
}

fn parse_cgroupv2_limit(contents: &str) -> Option<u64> {
    contents
        .trim()
        .parse::<u64>()
        .ok()
        .map(|bytes| bytes / (1024 * 1024 * 1024))
}

fn parse_cgroupv1_limit(contents: &str) -> Option<u64> {
    let bytes = contents.trim().parse::<u64>().ok()?;
    (bytes > 0 && bytes < u64::MAX / 2).then_some(bytes / (1024 * 1024 * 1024))
}

/// Keep a reserve for Rust allocations, allocator overhead, and worker processes.
fn memory_budget_mib(total: u64, rss: u64, requested: Option<u64>) -> Result<u64> {
    let reserve = (total / 5).max(256);
    let headroom = total.saturating_sub(rss).saturating_sub(reserve);
    anyhow::ensure!(
        headroom >= 128,
        "Insufficient memory headroom for DuckDB: total {total} MiB, RSS {rss} MiB"
    );
    // Allow large jobs to retain growing indexes without giving DuckDB the
    // whole allocation. Explicit requests still respect RSS and the reserve.
    let desired = requested.unwrap_or((total / 4).min(128 * 1024));
    anyhow::ensure!(desired > 0, "DuckDB memory budget must be positive");
    Ok(desired.min(headroom).max(1))
}

pub(crate) fn duckdb_memory_budget() -> Result<(u64, u64, &'static str)> {
    let (total_gb, source) = detect_available_memory_gb();
    let rss_mib = std::fs::read_to_string("/proc/self/status")
        .ok()
        .and_then(|s| {
            s.lines()
                .find(|l| l.starts_with("VmRSS:"))
                .and_then(|l| l.split_whitespace().nth(1))
                .and_then(|v| v.parse::<u64>().ok())
        })
        .unwrap_or(0)
        / 1024;
    let requested = std::env::var("THEBIGBAM_DUCKDB_MEMORY_GB")
        .ok()
        .map(|v| {
            v.parse::<u64>()
                .context("THEBIGBAM_DUCKDB_MEMORY_GB must be a positive integer")
        })
        .transpose()?
        .map(|gb| gb.saturating_mul(1024));
    Ok((
        memory_budget_mib(total_gb * 1024, rss_mib, requested)?,
        total_gb,
        source,
    ))
}

pub(crate) fn configure_for_bulk_writes(conn: &Connection) -> Result<()> {
    conn.execute_batch(
        "SET threads TO 1; SET preserve_insertion_order=false; SET wal_autocheckpoint='1GB'",
    )?;
    let (mib, total_gb, source) = duckdb_memory_budget()?;
    eprintln!("DuckDB memory_limit: {mib} MiB (total {total_gb} GiB from {source}; Rust/worker reserve applied)");
    conn.execute_batch(&format!("SET memory_limit='{mib}MiB'"))
        .context("Failed to set DuckDB memory limit")?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cgroup_versions_preserve_their_unlimited_and_zero_conventions() {
        assert_eq!(parse_cgroupv2_limit("max\n"), None);
        assert_eq!(parse_cgroupv2_limit("0"), Some(0));
        assert_eq!(parse_cgroupv1_limit("0"), None);
        assert_eq!(parse_cgroupv1_limit(&u64::MAX.to_string()), None);
        for parse in [parse_cgroupv1_limit, parse_cgroupv2_limit] {
            assert_eq!(parse("invalid"), None);
            assert_eq!(parse(" 3221225472\n"), Some(3));
            assert_eq!(parse("536870912"), Some(0));
        }
    }

    #[test]
    fn cgroup_ancestors_use_the_strictest_limit_for_both_versions() {
        let directory = tempfile::tempdir().unwrap();
        let root = directory.path().to_str().unwrap();
        std::fs::create_dir_all(directory.path().join("parent/worker")).unwrap();
        for (filename, parse) in [
            (
                "memory.max",
                parse_cgroupv2_limit as fn(&str) -> Option<u64>,
            ),
            ("memory.limit_in_bytes", parse_cgroupv1_limit),
        ] {
            let write = |path: &str, contents: &str| {
                std::fs::write(directory.path().join(path).join(filename), contents).unwrap();
            };
            write("", "8589934592");
            write("parent", "3221225472");
            // A missing process limit must not hide the parent limit.
            assert_eq!(
                read_cgroup_limit("/parent/worker", root, filename, parse),
                Some(3)
            );
            write("parent/worker", "1073741824");
            assert_eq!(
                read_cgroup_limit("/parent/worker", root, filename, parse),
                Some(1)
            );
            // Invalid or unlimited limits must not hide the root limit.
            write("parent", "invalid");
            write("parent/worker", "max");
            assert_eq!(
                read_cgroup_limit("/parent/worker", root, filename, parse),
                Some(8)
            );
        }
    }

    #[test]
    fn memory_budget_reserves_rust_and_worker_headroom() {
        for (allocation, budget) in [(8, 2), (32, 8), (64, 16), (128, 32), (256, 64), (683, 128)] {
            assert_eq!(
                memory_budget_mib(allocation * 1024, 0, None).unwrap(),
                budget * 1024
            );
        }
        let total = 273 * 1024;
        assert_eq!(
            memory_budget_mib(total, 172_033, None).unwrap(),
            total - 172_033 - total / 5
        );
        for requested in [4 * 1024, 160 * 1024] {
            assert_eq!(
                memory_budget_mib(683 * 1024, 0, Some(requested)).unwrap(),
                requested
            );
        }
        assert_eq!(memory_budget_mib(1024, 0, None).unwrap(), 256);
        assert_eq!(
            memory_budget_mib(10_000, 7_000, Some(8_000)).unwrap(),
            1_000
        );
        assert!(memory_budget_mib(1024, 900, None).is_err());
        assert!(memory_budget_mib(1024, 0, Some(0)).is_err());
    }
}
