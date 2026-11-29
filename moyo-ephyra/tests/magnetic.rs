//! Properties of `MoyoMagneticDataset`.

use ephyra::{Config, TestResult, assume, check, classify};
use moyo::MoyoMagneticDataset;
use moyo::base::{AngleTolerance, RotationMagneticMomentAction};
use moyo::data::{ConstructType, get_magnetic_space_group_type};
use moyo_ephyra::magnetic::{
    MagneticRecipe, build_magnetic, check_magnetic_dataset, magnetic_recipes,
    standardized_cells_violation,
};

/// A magnetic crystal built from a magnetic Hall symbol, in any basis, origin,
/// orientation and site order, keeps all the constructed magnetic symmetry and gets the
/// constructed UNI number unless it happens to be more symmetric.
#[test]
fn constructed_magnetic_crystal() {
    let symprec = 1e-4;
    let config = Config::default()
        .tests(1000)
        .max_discard_ratio(20.0)
        .name("constructed_magnetic_crystal");
    let report = check(
        &config,
        magnetic_recipes(),
        |recipe: MagneticRecipe| -> TestResult {
            let case = build_magnetic(&recipe);
            assume!(case.min_distance > 200.0 * symprec);
            let construct_type = get_magnetic_space_group_type(recipe.uni_number)
                .unwrap()
                .construct_type;
            classify(matches!(construct_type, ConstructType::Type1), "type I");
            classify(matches!(construct_type, ConstructType::Type2), "type II");
            classify(matches!(construct_type, ConstructType::Type3), "type III");
            classify(matches!(construct_type, ConstructType::Type4), "type IV");

            let dataset = MoyoMagneticDataset::new(
                &case.magnetic_cell,
                symprec,
                AngleTolerance::Default,
                None,
                RotationMagneticMomentAction::Axial,
                true,
            );
            assert!(dataset.is_ok(), "no dataset: {:?}", dataset.err());
            let dataset = dataset.unwrap();
            check_magnetic_dataset(&case.magnetic_cell, symprec, &dataset);
            // Known failure, kept in tests/findings.rs (`standardized_magnetic_cell_*`).
            classify(
                standardized_cells_violation(&dataset).is_some(),
                "excluded: standardized cells not in the UNI setting",
            );
            // The standardized cells are the same magnetic crystal (moyo/tests/test_moyo_magnetic_dataset.rs).
            for magnetic_cell in [&dataset.std_mag_cell, &dataset.prim_std_mag_cell] {
                let again = MoyoMagneticDataset::new(
                    magnetic_cell,
                    symprec,
                    AngleTolerance::Default,
                    None,
                    RotationMagneticMomentAction::Axial,
                    true,
                );
                assert!(
                    again.is_ok(),
                    "no dataset of a standardized cell: {:?}",
                    again.err()
                );
                assert_eq!(
                    again.unwrap().uni_number,
                    dataset.uni_number,
                    "standardized cell has another UNI number"
                );
            }

            let found = dataset.magnetic_operations.len();
            assert!(
                found >= case.num_operations,
                "found {found} of {} constructed operations",
                case.num_operations
            );
            classify(
                found > case.num_operations,
                "more symmetric than constructed",
            );
            if found == case.num_operations {
                assert_eq!(
                    dataset.uni_number, recipe.uni_number,
                    "another magnetic space-group type of the same size"
                );
            }
            TestResult::Pass
        },
    );
    println!("{report}");
    report.assert_passed();
}
