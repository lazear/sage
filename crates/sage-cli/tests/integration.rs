use sage_core::database::Builder;
use sage_core::mass::Tolerance;
use sage_core::scoring::{ScoreType, Scorer};
use sage_core::spectrum::SpectrumProcessor;

#[test]
fn integration() -> anyhow::Result<()> {
    let mut builder = Builder::default();
    builder.update_fasta("foo".into());

    let fasta = sage_cloudpath::util::read_fasta(
        &sage_cloudpath::to_url("../../tests/Q99536.fasta").expect("valid url"),
        "rev_",
        true,
    )?;
    let database = builder.make_parameters().unwrap().build(fasta);
    let spectra = sage_cloudpath::util::read_mzml(
        &sage_cloudpath::to_url("../../tests/LQSRPAAPPAPGPGQLTLR.mzML").expect("valid url"),
        0,
        None,
    )?;
    assert_eq!(spectra.len(), 1);

    let sp = SpectrumProcessor::new(100, true, 0.0);
    let processed = sp.process(spectra[0].clone());
    assert!(processed.masses.len() <= 300);

    let scorer = Scorer {
        db: &database,
        precursor_tol: Tolerance::Ppm(-50.0, 50.0),
        fragment_tol: Tolerance::Ppm(-10.0, 10.0),
        min_matched_peaks: 4,
        min_isotope_err: -1,
        max_isotope_err: 3,
        min_precursor_charge: 2,
        max_precursor_charge: 4,
        override_precursor_charge: false,
        max_fragment_charge: Some(1),
        chimera: false,
        report_psms: 1,
        wide_window: false,
        annotate_matches: false,
        score_type: ScoreType::SageHyperScore,
    };

    let psm = scorer.score(&processed);
    assert_eq!(psm.len(), 1);
    assert_eq!(psm[0].matched_peaks, 21);

    Ok(())
}

#[test]
fn asymmetric_fragment_tolerance() -> anyhow::Result<()> {
    let mut builder = Builder::default();
    builder.update_fasta("foo".into());

    let fasta = sage_cloudpath::util::read_fasta(
        &sage_cloudpath::to_url("../../tests/Q99536.fasta").expect("valid url"),
        "rev_",
        true,
    )?;
    let database = builder.make_parameters().unwrap().build(fasta);
    let spectra = sage_cloudpath::util::read_mzml(
        &sage_cloudpath::to_url("../../tests/LQSRPAAPPAPGPGQLTLR.mzML").expect("valid url"),
        0,
        None,
    )?;
    let processed = SpectrumProcessor::new(100, true, 0.0).process(spectra[0].clone());

    // Tolerances are relative to the experimental mass, so masses that are
    // measured too high need a window that is shifted down, and vice versa.
    // The PSMs should be the same as for the original spectrum.
    let mut expected = None;
    for (shift, lo, hi) in [
        (0.0, -10.0, 10.0),
        (7.0, -17.0, 3.0),
        (30.0, -40.0, -20.0),
        (-30.0, 20.0, 40.0),
    ] {
        let mut shifted = processed.clone();
        for mass in shifted.masses.iter_mut() {
            *mass *= 1.0 + shift * 1E-6;
        }

        let scorer = Scorer {
            db: &database,
            precursor_tol: Tolerance::Ppm(-50.0, 50.0),
            fragment_tol: Tolerance::Ppm(lo, hi),
            min_matched_peaks: 4,
            min_isotope_err: -1,
            max_isotope_err: 3,
            min_precursor_charge: 2,
            max_precursor_charge: 4,
            override_precursor_charge: false,
            max_fragment_charge: Some(1),
            chimera: true,
            report_psms: 2,
            wide_window: false,
            annotate_matches: false,
            score_type: ScoreType::SageHyperScore,
        };

        let psms = scorer
            .score(&shifted)
            .iter()
            .map(|psm| (psm.peptide_idx, psm.matched_peaks))
            .collect::<Vec<_>>();
        assert_eq!(psms[0].1, 21, "shift: {shift} ppm");
        assert_eq!(
            &psms,
            expected.get_or_insert(psms.clone()),
            "shift: {shift} ppm"
        );
    }

    Ok(())
}
