//! Properties of `MoyoDataset`.

use ephyra::{Config, TestResult, assume, check, classify};
use moyo::MoyoDataset;
use moyo::base::{AngleTolerance, MoyoError};
use moyo::data::{HallSymbol, Setting};
use moyo_ephyra::{Recipe, Soup, build, check_dataset, recipes, soups};

/// A crystal built from a Hall setting, in any basis, origin, orientation, site order
/// and supercell, gets a dataset that satisfies the documented contract, loses none of
/// the constructed symmetry, and names the constructed space-group type unless the
/// crystal happens to be more symmetric.
#[test]
fn constructed_crystal() {
    let config = Config::default()
        .tests(1000)
        .max_discard_ratio(20.0)
        .name("constructed_crystal");
    let report = check(&config, recipes(), |recipe: Recipe| -> TestResult {
        let case = build(&recipe);
        // Sites closer than this are not resolved from each other at this symprec.
        assume!(case.min_distance > 200.0 * case.symprec);
        classify(case.supercell_index > 1, "supercell");
        classify(case.noisy, "noisy");
        let new = |setting, rotate_basis| {
            MoyoDataset::new(
                &case.cell,
                case.symprec,
                AngleTolerance::Default,
                setting,
                rotate_basis,
            )
        };

        let (setting, dataset) = match new(case.setting, case.rotate_basis) {
            // `Setting::HallNumber` cannot describe a crystal of another space-group type. It
            // also rejects many settings of the right type: a known failure, kept in
            // tests/findings.rs (`hall_number_setting_*`) and excluded here.
            Err(MoyoError::SpaceGroupTypeIdentificationError)
                if matches!(case.setting, Setting::HallNumber(_)) =>
            {
                let standard = new(Setting::Standard, case.rotate_basis);
                assert!(
                    standard.is_ok(),
                    "no dataset in the standard setting: {:?}",
                    standard.err()
                );
                let same_type = standard.as_ref().unwrap().number == case.number;
                classify(
                    same_type,
                    "excluded: Hall setting of the crystal is rejected",
                );
                classify(!same_type, "requested Hall setting does not apply");
                (Setting::Standard, standard)
            }
            dataset => (case.setting, dataset),
        };
        assert!(dataset.is_ok(), "no dataset: {:?}", dataset.err());
        let dataset = dataset.unwrap();
        check_dataset(
            &case.cell,
            case.symprec,
            setting,
            case.rotate_basis,
            &dataset,
        );

        // The constructed group is a subgroup of the symmetry of the crystal.
        assert!(
            dataset.operations.len() >= case.num_operations,
            "found {} of {} constructed operations",
            dataset.operations.len(),
            case.num_operations
        );
        let point_group_order = HallSymbol::from_hall_number(dataset.hall_number)
            .unwrap()
            .traverse()
            .len();
        let group_size =
            point_group_order * case.cell.num_atoms() / dataset.prim_std_cell.num_atoms();
        assert!(
            group_size >= case.group_size,
            "found a group of size {group_size}, constructed {}",
            case.group_size
        );
        classify(
            group_size > case.group_size,
            "more symmetric than constructed",
        );
        if group_size == case.group_size {
            assert_eq!(
                dataset.number, case.number,
                "another space-group type of the same size"
            );
        }

        // "Changing Cartesian orientation must leave the refined metric, fractional
        // positions, site correspondences, and Wyckoff assignments invariant."
        let reoriented = new(setting, !case.rotate_basis);
        assert!(
            reoriented.is_ok(),
            "no dataset with the other rotate_basis: {:?}",
            reoriented.err()
        );
        let reoriented = reoriented.unwrap();
        let metric = dataset.std_cell.lattice.metric_tensor();
        let reoriented_metric = reoriented.std_cell.lattice.metric_tensor();
        assert!(
            (metric - reoriented_metric).norm() < 1e-8 * metric.norm(),
            "rotate_basis changes the metric"
        );
        assert_eq!(
            dataset.std_cell.positions, reoriented.std_cell.positions,
            "rotate_basis changes positions"
        );
        assert_eq!(
            dataset.mapping_std_prim, reoriented.mapping_std_prim,
            "rotate_basis changes the site mapping"
        );
        assert_eq!(
            dataset.wyckoffs, reoriented.wyckoffs,
            "rotate_basis changes Wyckoff letters"
        );

        // The standardized cells are the same crystal (moyo/tests/test_moyo_dataset.rs).
        for cell in [&dataset.std_cell, &dataset.prim_std_cell] {
            let again = MoyoDataset::new(
                cell,
                case.symprec,
                AngleTolerance::Default,
                setting,
                case.rotate_basis,
            );
            assert!(
                again.is_ok(),
                "no dataset of a standardized cell: {:?}",
                again.err()
            );
            let again = again.unwrap();
            assert_eq!(
                again.number, dataset.number,
                "standardized cell has another space-group type"
            );
            assert_eq!(
                again.hall_number, dataset.hall_number,
                "standardized cell has another Hall number"
            );
        }
        TestResult::Pass
    });
    println!("{report}");
    report.assert_passed();
}

/// Any well-separated arrangement of sites gets a dataset, and it satisfies the
/// documented contract.
#[test]
fn arbitrary_crystal() {
    let config = Config::default().tests(2000).name("arbitrary_crystal");
    let report = check(&config, soups(), |soup: Soup| {
        let cell = soup.cell();
        let setting = Default::default();
        let dataset = MoyoDataset::new(
            &cell,
            soup.symprec(),
            AngleTolerance::Default,
            setting,
            true,
        );
        assert!(dataset.is_ok(), "no dataset: {:?}", dataset.err());
        let dataset = dataset.unwrap();
        classify(dataset.number > 2, "above triclinic");
        classify(
            dataset.prim_std_cell.num_atoms() < cell.num_atoms(),
            "not primitive",
        );
        check_dataset(&cell, soup.symprec(), setting, true, &dataset);
    });
    println!("{report}");
    report.assert_passed();
}
