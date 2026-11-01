//! Generate two HEART single-cell trajectories for the pinned CEPS reference.
//! This is a numerical research comparison, not a tissue or clinical simulator.
use hemo_electrophysiology::beeler_reuter::{self as br, State};
use std::{
    env,
    fs::OpenOptions,
    io::{BufWriter, Write},
    path::PathBuf,
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = env::args_os().skip(1);
    let output = PathBuf::from(
        args.next()
            .ok_or("usage: br77_ceps_reference NEW_OUTPUT.csv")?,
    );
    if args.next().is_some() {
        return Err("usage: br77_ceps_reference NEW_OUTPUT.csv".into());
    }
    let mut out = BufWriter::new(
        OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(output)?,
    );
    writeln!(
        out,
        "time_ms,coarse_voltage_mv,fine_voltage_mv,ceps_rounded_voltage_mv"
    )?;
    let mut coarse = State::default();
    let mut fine = State::default();
    let mut ceps = State::default();
    for i in 1..=50_000 {
        // The ith sample represents ((i-1)*0.01, i*0.01] ms; stimulus is
        // active over [10,11), with edges represented exactly by indices.
        let stimulus = if (1001..=1100).contains(&i) { 0.5 } else { 0.0 };
        for _ in 0..10 {
            coarse = br::step(coarse, 0.001, stimulus)?;
        }
        for _ in 0..20 {
            fine = br::step(fine, 0.0005, stimulus)?;
        }
        for _ in 0..20 {
            ceps = br::step_with_variant(
                ceps,
                0.0005,
                stimulus,
                br::EquationVariant::CepsRoundedRates,
            )?;
        }
        writeln!(
            out,
            "{:.2},{:.15},{:.15},{:.15}",
            i as f64 * 0.01,
            coarse.voltage_mv,
            fine.voltage_mv,
            ceps.voltage_mv
        )?;
    }
    out.flush()?;
    Ok(())
}
