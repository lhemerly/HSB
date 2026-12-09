//! Local, bounded execution of trusted cardiovascular solvers. Research only.

fn main() {
    if let Err(error) = hemo_sim::cli_main() {
        eprintln!("hemo-sim: {error}");
        std::process::exit(1);
    }
}
