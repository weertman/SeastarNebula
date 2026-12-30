from pathlib import Path
import sys
import unittest

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT_ROOT / "code"))

import settlement_experiments as se
import figure_5_settlement_experiments as fig5


class SettlementExperimentTests(unittest.TestCase):
    def test_tracked_rdata_exports_inventory_and_csvs_exist(self):
        inventory_path = se.RDATA_EXPORT_DIR / "inventory.csv"
        self.assertTrue(inventory_path.exists())
        inventory = pd.read_csv(inventory_path)
        self.assertTrue({"object_name", "export_path", "n_rows", "n_columns", "columns"}.issubset(inventory.columns))
        self.assertFalse(inventory.empty)
        for rel_path in inventory["export_path"]:
            csv_path = se.RDATA_EXPORT_DIR / Path(str(rel_path)).name
            self.assertTrue(csv_path.exists(), f"missing tracked RData export CSV: {csv_path}")

    @unittest.skipUnless(
        se.RDATA_SOURCE.exists(),
        "Excluded raw RData workspace is not present in public repository clones.",
    )
    def test_export_rdata_tables_writes_inventory_and_csv_exports(self):
        written = se.export_rdata_tables()

        inventory_path = se.RDATA_EXPORT_DIR / "inventory.csv"
        self.assertIn(inventory_path, written)
        self.assertTrue(inventory_path.exists())

        inventory = pd.read_csv(inventory_path)
        self.assertTrue({"object_name", "export_path", "n_rows", "n_columns", "columns"}.issubset(inventory.columns))
        self.assertFalse(inventory.empty)
        self.assertTrue(inventory["n_rows"].gt(0).any())

        exported_csvs = [p for p in written if p.suffix == ".csv" and p.name != "inventory.csv"]
        self.assertTrue(exported_csvs, "expected at least one data-frame CSV export from the source RData workspace")
        non_empty_csvs = [p for p in exported_csvs if pd.read_csv(p).shape[0] > 0]
        self.assertTrue(non_empty_csvs, "expected at least one non-empty data-frame CSV export from the source RData workspace")

    def test_fit_binomial_glm_matches_exp4_72hr_intercept_reference(self):
        # The source R transcript reports Exp4 72 hr healthy-vs-necrotic choice as:
        # glm(cbind(sett_brown, sett_green) ~ 1), intercept 1.3437, p = 0.00338.
        df = pd.DataFrame(
            {
                "sett_brown": [7, 3, 6, 7],
                "sett_green": [1, 4, 1, 0],
            }
        )

        result = se.fit_binomial_glm(df, successes="sett_brown", failures="sett_green")

        coef = result.params["Intercept"]
        pvalue = result.pvalues["Intercept"]
        self.assertEqual(round(float(coef), 4), 1.3437)
        self.assertEqual(round(float(pvalue), 5), 0.00338)

    def test_pairwise_contrasts_match_transcript_references(self):
        exp3 = se.load_rdata_export("Exp3_sett")
        exp3_result = se.fit_binomial_glm(exp3, successes="success", failures="fail", formula_terms="C(cue)")
        exp3_pairs = se.pairwise_link_contrasts(exp3_result, exp3, factor="cue", formula_terms="C(cue)")
        calli_green = exp3_pairs.loc[exp3_pairs["contrast"] == "calli - green eg"].iloc[0]
        self.assertEqual(round(float(calli_green["estimate"]), 3), 1.527)
        self.assertEqual(round(float(calli_green["p_tukey"]), 4), 0.0331)

        exp5 = se.load_rdata_export("Exp5_sett_noKGB")
        exp5_result = se.fit_binomial_glm(
            exp5,
            successes="success",
            failures="fail",
            formula_terms="C(treat) + C(team)",
        )
        exp5_pairs = se.pairwise_link_contrasts(
            exp5_result,
            exp5,
            factor="treat",
            formula_terms="C(treat) + C(team)",
            average_over=["team"],
        )
        agreen_brown = exp5_pairs.loc[exp5_pairs["contrast"] == "agreen - brown"].iloc[0]
        calli_seedling = exp5_pairs.loc[exp5_pairs["contrast"] == "calli - seedling"].iloc[0]
        self.assertEqual(round(float(agreen_brown["estimate"]), 3), -1.531)
        self.assertEqual(round(float(agreen_brown["p_tukey"]), 4), 0.0127)
        self.assertEqual(round(float(calli_seedling["estimate"]), 3), 0.131)
        self.assertEqual(round(float(calli_seedling["p_tukey"]), 4), 0.9975)

    def test_write_settlement_stats_outputs_writes_qc_files(self):
        written = se.write_settlement_stats_outputs()

        expected_names = {
            "settlement_rdata_inventory.csv",
            "settlement_recreated_model_coefficients.csv",
            "settlement_recreated_model_fit.json",
            "settlement_recreated_pairwise_contrasts.csv",
            "settlement_stats_recreation.md",
        }
        self.assertTrue(expected_names.issubset({p.name for p in written}))
        for path in written:
            self.assertTrue(path.exists())
    def test_panel_b_uses_only_real_exp2_treatments(self):
        data = fig5.build_plot_data()["exp2"]

        self.assertEqual(
            set(data["treatment"]),
            {"Coralline algae", "leaves", "meristem", "rhizome"},
        )
        self.assertNotIn("Eelgrass seedlings", set(data["treatment"]))
        self.assertEqual(len(data), 4)

    def test_photo_strip_images_exist(self):
        self.assertEqual(len(fig5.PHOTO_STRIP_IMAGES), 6)
        for path in fig5.PHOTO_STRIP_IMAGES:
            self.assertTrue(path.exists(), f"missing photo strip image: {path}")

    def test_render_figure5_writes_publication_outputs(self):
        written = fig5.render_figure()
        expected_names = {
            "Fig5_settlement_experiments.png",
            "Fig5_settlement_experiments.pdf",
            "Fig5.tif",
            "Fig5_settlement_plot_data.csv",
        }
        self.assertTrue(expected_names.issubset({path.name for path in written}))
        for path in written:
            self.assertTrue(path.exists())


if __name__ == "__main__":
    unittest.main()
