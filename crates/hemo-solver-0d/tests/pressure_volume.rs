use hemo_core::Error;
use hemo_solver_0d::circuit::pressure_volume::sampled_pressure_volume_work as work;

#[test]
fn open_path_exposes_pressure_reference_dependence() {
    let times = [0., 1., 2.];
    let pressure = [100., 100., 100.];
    let volume = [1., 2., 3.];
    let a = work(&times, &pressure, &volume, 0.).unwrap();
    let b = work(&times, &pressure, &volume, 20.).unwrap();
    assert_eq!(a.work_j, -200.);
    assert_eq!(a.volume_change_m3, 2.);
    assert_eq!(b.work_j - a.work_j, 20. * a.volume_change_m3);
    assert_eq!((a.start_time_s, a.end_time_s, a.sample_count), (0., 2., 3));
}

#[test]
fn closed_circle_has_signed_area_and_converges() {
    let integrate = |n: usize| {
        let t: Vec<_> = (0..=n)
            .map(|i| i as f64 * 2. * std::f64::consts::PI / n as f64)
            .collect();
        let p: Vec<_> = t.iter().map(|x| 2. + x.sin()).collect();
        let v: Vec<_> = t.iter().map(|x| 2. + x.cos()).collect();
        work(&t, &p, &v, 0.).unwrap()
    };
    let coarse = integrate(32);
    let fine = integrate(256);
    assert!(
        (fine.work_j - std::f64::consts::PI).abs() < (coarse.work_j - std::f64::consts::PI).abs()
    );
    assert!((fine.work_j - std::f64::consts::PI).abs() < 0.001);
    assert!(fine.volume_change_m3.abs() < 1e-14);
}

#[test]
fn rejects_bad_samples_and_arithmetic_overflow() {
    let ok = [1., 2.];
    assert!(work(&[0., 0.], &ok, &ok, 0.).is_err());
    assert!(work(&[0., f64::NAN], &ok, &ok, 0.).is_err());
    assert!(work(&[0., 1.], &[0., f64::INFINITY], &ok, 0.).is_err());
    assert!(work(&[0., 1.], &ok, &[0., 1.], 0.).is_err());
    assert!(work(&[0., 1.], &ok, &ok, f64::NAN).is_err());
    assert!(work(&[0., 1.], &[f64::MAX, f64::MAX], &ok, -f64::MAX).is_err());
    assert!(work(&[0., 1.], &ok[..1], &ok, 0.).is_err());
    let many = vec![1.; 1_000_001];
    assert!(matches!(
        work(&many, &many, &many, 0.),
        Err(Error::ResourceLimit(_))
    ));
}
