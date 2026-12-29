#[cfg(feature = "mimalloc")]
#[global_allocator]
static GLOBAL: mimalloc::MiMalloc = mimalloc::MiMalloc;

/// The limit for glibc's malloc arenas. Without one, there are up to eight for every CPU, and each
/// keeps memory of its own. With a single one the threads wait for each other. With four, the
/// memory use was still below upstream's for pairs of 150 bases (133 against 139 MB, `-t 8`).
///
/// It must be in the environment when malloc starts. An in-process `mallopt` was too late.
/// Users can override it by setting `MALLOC_ARENA_MAX`.
#[cfg(all(target_os = "linux", target_env = "gnu"))]
const ARENAS: &str = "4";

fn main() {
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    if std::env::var_os("MALLOC_ARENA_MAX").is_none() {
        use std::os::unix::process::CommandExt;

        // If the dynamic loader was started by hand, this is the loader.
        let is_program = |exe: &std::path::PathBuf| {
            !(exe.file_name()).is_some_and(|name| name.to_string_lossy().starts_with("ld-"))
        };
        if let Some(exe) = std::env::current_exe().ok().filter(is_program) {
            let mut args = std::env::args_os();
            let mut command = std::process::Command::new(exe);
            if let Some(name) = args.next() {
                command.arg0(name);
            }
            let err = command.args(args).env("MALLOC_ARENA_MAX", ARENAS).exec();
            eprintln!("[W::bwa-mem2-rs] failed to re-exec with MALLOC_ARENA_MAX={ARENAS}: {err}");
        }
    }

    let argv: Result<Vec<String>, _> = std::env::args_os().map(|arg| arg.into_string()).collect();
    let argv = match argv {
        Ok(argv) => argv,
        Err(arg) => {
            eprintln!("ERROR: argument {arg:?} is not valid UTF-8");
            std::process::exit(1);
        }
    };

    // Disable trim by raising M_TRIM_THRESHOLD to its maximum (effectively never returns
    // memory to the OS via sbrk, just keeps it for reuse). Trim shows up at ~1% on long runs
    // (700K reads) even after the arena fix; with a long-lived process there's no benefit to
    // returning memory to the OS, since we'll just allocate again.
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    unsafe {
        if std::env::var_os("MALLOC_TRIM_THRESHOLD_").is_none() {
            libc::mallopt(libc::M_TRIM_THRESHOLD, libc::c_int::MAX);
        }
    }

    std::process::exit(bwa_mem2_pure_rs::cli_main(&argv));
}
