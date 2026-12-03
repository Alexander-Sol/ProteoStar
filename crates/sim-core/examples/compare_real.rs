//! Compares a simulated run against the real run it was fitted to: peak counts, dynamic range
//! (base peak / weakest peak) and the distribution of intensities relative to each scan's base
//! peak.
//!
//! `cargo run -p sim-core --release --example compare_real -- <real.mzML> <spec.simspec.json> [ref=tic frac=5e-5 exp=-0.17 window=auto]`
//!
//! Optional overrides: `ref`/`frac`/`exp` set `noise.floor.relativeFloor` (frac=0 = off);
//! `window=auto` sets `instrument.mzRange` to the real run's m/z extent, `window=off` clears it.

use flashlfq_core::peak_indexing::read_ms1_scans;
use flashlfq_core::peak_indexing::Scan;
use sim_core::spec::{SimFloorReference, SimMzRange, SimRelativeFloor, SimSpec};
use sim_core::Simulator;

fn quantile(sorted: &[f64], q: f64) -> f64 {
    if sorted.is_empty() {
        return f64::NAN;
    }
    let i = ((sorted.len() - 1) as f64 * q).round() as usize;
    sorted[i]
}

/// log10(intensity / base peak) of every peak, pooled across scans, sorted.
fn relative_log_intensities(scans: &[Scan]) -> Vec<f64> {
    let mut v = Vec::new();
    for s in scans {
        let base = s.intensity.iter().copied().fold(0.0, f64::max);
        if base > 0.0 {
            v.extend(s.intensity.iter().filter(|&&y| y > 0.0).map(|&y| (y / base).log10()));
        }
    }
    v.sort_by(f64::total_cmp);
    v
}

/// Two-sample Kolmogorov–Smirnov distance between sorted samples.
fn ks(a: &[f64], b: &[f64]) -> f64 {
    let (mut i, mut j, mut d) = (0, 0, 0.0f64);
    while i < a.len() && j < b.len() {
        let x = a[i].min(b[j]);
        while i < a.len() && a[i] <= x {
            i += 1;
        }
        while j < b.len() && b[j] <= x {
            j += 1;
        }
        d = d.max((i as f64 / a.len() as f64 - j as f64 / b.len() as f64).abs());
    }
    d
}

/// Cosine similarity of two spectra binned at 0.02 Th, on sqrt intensity.
fn binned_cosine(a: &Scan, b: &Scan) -> f64 {
    use std::collections::HashMap;
    let bin = |s: &Scan| {
        let mut m: HashMap<i64, f64> = HashMap::new();
        for (&mz, &y) in s.mz.iter().zip(&s.intensity) {
            *m.entry((mz / 0.02).round() as i64).or_default() += y;
        }
        m.into_iter().map(|(k, y)| (k, y.sqrt())).collect::<HashMap<_, _>>()
    };
    let (ma, mb) = (bin(a), bin(b));
    let dot: f64 = ma.iter().filter_map(|(k, x)| mb.get(k).map(|y| x * y)).sum();
    let na: f64 = ma.values().map(|x| x * x).sum::<f64>().sqrt();
    let nb: f64 = mb.values().map(|x| x * x).sum::<f64>().sqrt();
    if na > 0.0 && nb > 0.0 { dot / (na * nb) } else { 0.0 }
}

struct Summary {
    peaks: Vec<f64>,
    base: Vec<f64>,
    range: Vec<f64>,
    /// 5th-percentile peak intensity: a robust floor level.
    floor: Vec<f64>,
}

fn summarize(scans: &[Scan]) -> Summary {
    let mut out = Summary { peaks: vec![], base: vec![], range: vec![], floor: vec![] };
    for s in scans {
        let base = s.intensity.iter().copied().fold(0.0, f64::max);
        let min = s.intensity.iter().copied().filter(|&y| y > 0.0).fold(f64::INFINITY, f64::min);
        let mut sorted = s.intensity.clone();
        sorted.sort_by(f64::total_cmp);
        out.floor.push(quantile(&sorted, 0.05));
        out.peaks.push(s.mz.len() as f64);
        out.base.push(base);
        out.range.push((base / min).log10());
    }
    out
}

fn median(v: &[f64]) -> f64 {
    let mut v = v.to_vec();
    v.sort_by(f64::total_cmp);
    quantile(&v, 0.5)
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let real_path = &args[0];
    let mut spec = SimSpec::read(&args[1]).expect("read spec");
    let real: Vec<Scan> = read_ms1_scans(real_path.as_str()).expect("read mzML");

    // Overrides, as key=value: ref=tic|basePeak frac=<f> exp=<densityExponent> window=auto|off
    let opt = |key: &str| {
        args.iter().skip(2).find_map(|a| a.strip_prefix(&format!("{key}=")).map(str::to_owned))
    };
    if let Some(fraction) = opt("frac") {
        let reference = match opt("ref").as_deref().unwrap_or("tic") {
            "basePeak" => SimFloorReference::BasePeak,
            "tic" => SimFloorReference::Tic,
            other => panic!("ref must be basePeak or tic, not {other}"),
        };
        let fraction: f64 = fraction.parse().expect("frac");
        let density_exponent: f64 = opt("exp").map_or(0.0, |e| e.parse().expect("exp"));
        spec.noise.as_mut().expect("spec has noise").floor.relative_floor =
            (fraction > 0.0).then_some(SimRelativeFloor { reference, fraction, density_exponent });
    }
    match opt("window").as_deref() {
        // The real run's observed m/z extent, rounded outward, as the workbench sets it.
        Some("auto") => {
            let lo = real.iter().filter_map(|s| s.mz.first()).copied().fold(f64::INFINITY, f64::min);
            let hi = real.iter().filter_map(|s| s.mz.last()).copied().fold(0.0, f64::max);
            spec.instrument.mz_range = Some(SimMzRange { min: lo.floor(), max: hi.ceil() });
        }
        Some("off") => spec.instrument.mz_range = None,
        _ => {}
    }
    println!("mzRange = {:?}", spec.instrument.mz_range);
    let sim = Simulator::new(&spec).expect("simulator").simulate_run();
    assert_eq!(real.len(), sim.len(), "spec scan times should be the real run's MS1 scans");

    let (rs, ss) = (summarize(&real), summarize(&sim));
    println!("relativeFloor = {:?}", spec.noise.as_ref().and_then(|n| n.floor.relative_floor));
    println!("                         real        sim");
    println!("median peaks/scan   {:>10.0} {:>10.0}", median(&rs.peaks), median(&ss.peaks));
    println!("median base peak    {:>10.3e} {:>10.3e}", median(&rs.base), median(&ss.base));
    println!("median log10 range  {:>10.2} {:>10.2}", median(&rs.range), median(&ss.range));
    let sd = |v: &[f64]| {
        let m = v.iter().sum::<f64>() / v.len() as f64;
        (v.iter().map(|x| (x - m).powi(2)).sum::<f64>() / (v.len() - 1) as f64).sqrt()
    };
    let log = |v: &[f64]| v.iter().map(|x| x.log10()).collect::<Vec<_>>();
    println!("scan-to-scan SD:");
    println!("  log10 range       {:>10.2} {:>10.2}", sd(&rs.range), sd(&ss.range));
    println!("  log10 p05 I       {:>10.2} {:>10.2}", sd(&log(&rs.floor)), sd(&log(&ss.floor)));
    println!("  log10 base peak   {:>10.2} {:>10.2}", sd(&log(&rs.base)), sd(&log(&ss.base)));
    println!("  log10 peaks/scan  {:>10.2} {:>10.2}", sd(&log(&rs.peaks)), sd(&log(&ss.peaks)));
    // How the floor follows the base peak: slope of log10 p05 on log10 base across scans.
    let slope = |x: &[f64], y: &[f64]| {
        let n = x.len() as f64;
        let (mx, my) = (x.iter().sum::<f64>() / n, y.iter().sum::<f64>() / n);
        let sxy: f64 = x.iter().zip(y).map(|(a, b)| (a - mx) * (b - my)).sum();
        let sxx: f64 = x.iter().map(|a| (a - mx).powi(2)).sum();
        sxy / sxx
    };
    println!(
        "slope log10 p05 vs log10 base {:>6.2} {:>10.2}",
        slope(&log(&rs.base), &log(&rs.floor)),
        slope(&log(&ss.base), &log(&ss.floor))
    );

    let (rr, sr) = (relative_log_intensities(&real), relative_log_intensities(&sim));
    println!("log10(I/base) quantiles:");
    for q in [0.01, 0.05, 0.25, 0.5, 0.75, 0.95] {
        println!("  q{:<4}            {:>10.2} {:>10.2}", q, quantile(&rr, q), quantile(&sr, q));
    }
    println!("KS distance, log10(I/base): {:.3}", ks(&rr, &sr));

    let cos: Vec<f64> = real.iter().zip(&sim).map(|(a, b)| binned_cosine(a, b)).collect();
    println!("median binned cosine (sqrt I, 0.02 Th): {:.3}", median(&cos));

    // Where the peaks are: median per scan in 100-Th bins, and how many simulated peaks are
    // signal (the run simulated with the noise floor's density set to 0).
    let mut signal_only = spec.clone();
    if let Some(n) = signal_only.noise.as_mut() {
        n.floor.density_scale = 0.0;
    }
    let sig = Simulator::new(&signal_only).expect("simulator").simulate_run();
    let per_bin = |scans: &[Scan], lo: f64| -> f64 {
        let v: Vec<f64> = scans
            .iter()
            .map(|s| s.mz.iter().filter(|&&m| m >= lo && m < lo + 100.0).count() as f64)
            .collect();
        median(&v)
    };
    println!("median peaks/scan per 100 Th:   real      sim  sim-signal");
    for b in 3..21 {
        let lo = 100.0 * b as f64;
        let (r, s, g) = (per_bin(&real, lo), per_bin(&sim, lo), per_bin(&sig, lo));
        if r + s > 0.0 {
            println!("  {:>5.0}-{:<5.0}              {:>6.0} {:>8.0} {:>8.0}", lo, lo + 100.0, r, s, g);
        }
    }
    println!(
        "  total                      {:>6.0} {:>8.0} {:>8.0}",
        median(&rs.peaks),
        median(&ss.peaks),
        median(&sig.iter().map(|s| s.mz.len() as f64).collect::<Vec<_>>())
    );

    println!("per scan: rt  real_peaks sim_peaks  real_range sim_range");
    for (i, (a, b)) in real.iter().zip(&sim).enumerate().step_by(4) {
        println!(
            "  {:.2}  {:>7} {:>7}   {:>5.2} {:>5.2}",
            a.retention_time, a.mz.len(), b.mz.len(), rs.range[i], ss.range[i]
        );
    }
}
