//! The scan window and the relative floor's density exponent.

use sim_core::spec::*;
use sim_core::Simulator;

fn fixture_spec() -> SimSpec {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/../../apps/desktop/e2e/data/02-18-20_jurkat_td_rep2_fract7.rt44-45.simspec.json"
    );
    SimSpec::read(path).expect("fixture spec")
}

#[test]
fn no_peak_is_reported_outside_the_scan_window() {
    let mut spec = fixture_spec();
    let open = Simulator::new(&spec).unwrap().simulate_scan(10).unwrap();
    assert!(open.mz.iter().any(|&m| m < 700.0) && open.mz.iter().any(|&m| m > 1500.0));

    spec.instrument.mz_range = Some(SimMzRange { min: 700.0, max: 1500.0 });
    let sim = Simulator::new(&spec).unwrap();
    for s in [0, 10, 21] {
        let scan = sim.simulate_scan(s).unwrap();
        assert!(!scan.mz.is_empty());
        assert!(scan.mz.iter().all(|&m| (700.0..=1500.0).contains(&m)), "scan {s}");
    }
}

#[test]
fn inside_the_window_the_scan_is_unchanged() {
    // Without jitter, whose per-peak draws shift when out-of-window signal is dropped, the noise
    // draws are the same with or without a window.
    let mut spec = fixture_spec();
    spec.noise.as_mut().unwrap().jitter.enabled = false;
    let open = Simulator::new(&spec).unwrap().simulate_scan(10).unwrap();
    spec.instrument.mz_range = Some(SimMzRange { min: 700.0, max: 1500.0 });
    let windowed = Simulator::new(&spec).unwrap().simulate_scan(10).unwrap();
    let inside = |s: &flashlfq_core::peak_indexing::Scan| -> Vec<(f64, f64)> {
        s.mz.iter().zip(&s.intensity).filter(|(&m, _)| (750.0..1450.0).contains(&m)).map(|(&m, &y)| (m, y)).collect()
    };
    assert_eq!(inside(&open), inside(&windowed));
}

#[test]
fn a_negative_density_exponent_thins_raised_scans() {
    let mut spec = fixture_spec();
    let count = |spec: &SimSpec| -> usize {
        Simulator::new(spec).unwrap().simulate_run().iter().map(|s| s.mz.len()).sum()
    };
    let relative = |exp| SimRelativeFloor { reference: SimFloorReference::Tic, fraction: 5e-5, density_exponent: exp };
    spec.noise.as_mut().unwrap().floor.relative_floor = Some(relative(0.0));
    let flat = count(&spec);
    spec.noise.as_mut().unwrap().floor.relative_floor = Some(relative(-0.17));
    let thinned = count(&spec);
    assert!(thinned < flat * 9 / 10, "{thinned} vs {flat}");
}

#[test]
fn older_specs_read_without_the_new_fields_and_round_trip() {
    let spec = fixture_spec();
    assert_eq!(spec.instrument.mz_range, None);
    assert_eq!(spec.noise.unwrap().floor.relative_floor, None);
    // Absent fields stay absent on write, so an older reader sees the spec it wrote.
    let json = spec.to_json().unwrap();
    assert!(!json.contains("mzRange") && !json.contains("relativeFloor"));

    let mut edited = spec.clone();
    edited.instrument.mz_range = Some(SimMzRange { min: 600.0, max: 2000.0 });
    edited.noise.as_mut().unwrap().floor.relative_floor =
        Some(SimRelativeFloor { reference: SimFloorReference::Tic, fraction: 5e-5, density_exponent: -0.17 });
    assert_eq!(SimSpec::from_json(&edited.to_json().unwrap()).unwrap(), edited);
}
