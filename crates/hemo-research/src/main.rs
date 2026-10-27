use hemo_research::{file_sha256, read_manifest, run_bundle, verify_bundle};
use std::{error::Error, path::Path};

fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<_> = std::env::args().collect();
    match args.get(1).map(String::as_str) {
        Some("run") if args.len()==4 => {
            let input=read_manifest(Path::new(&args[2]))?;let digest=file_sha256(&std::env::current_exe()?)?;
            let result=run_bundle(&input,Path::new(&args[3]),&digest,None)?;
            if result.request_failed {return Err("comparison request failed; details saved in report".into());}
            println!("comparison bundle created");
        }
        Some("verify") if args.len()==3 => {verify_bundle(Path::new(&args[2]))?;println!("bundle checksums and basic schema verified; authenticity is not established");}
        Some("replay") if args.len()==4 => {
            let source=Path::new(&args[2]);let original=verify_bundle(source)?;let digest=file_sha256(&std::env::current_exe()?)?;
            if digest!=original.executable_sha256 {return Err("replay requires the same executable SHA-256".into());}
            let input=read_manifest(&source.join("manifest.json"))?;
            if hemo_research::sha256(&input)!=original.manifest_sha256 {return Err("source manifest changed after verification".into());}
            let result=run_bundle(&input,Path::new(&args[3]),&digest,Some(&original.report_sha256))?;
            if result.request_failed || result.replay_matches!=Some(true) {return Err("replay did not reproduce the completed report".into());}
            println!("replay report matches byte for byte");
        }
        Some("sensitivity") if args.len()==5 => {
            hemo_research::sensitivity::analyze_bundle(Path::new(&args[2]),Path::new(&args[3]),Path::new(&args[4]),&std::env::current_exe()?)?;
            println!("paired scenario analysis saved");
        }
        _=>return Err("usage: hemo-research run MANIFEST OUTPUT_DIR | verify BUNDLE_DIR | replay BUNDLE_DIR OUTPUT_DIR | sensitivity BUNDLE_DIR SELECTION OUTPUT".into()),
    }
    Ok(())
}
