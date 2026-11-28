#!/usr/bin/env python3
"""Compare mixture criteria on the identical independent-noise pilot profiles.

This likelihood is deliberately restricted to the controlled, independent
17-channel Gaussian experiments. BIC/2 is the corresponding asymptotic MDL
code length; it is not an independent fourth estimator.
"""
import csv
import sys
from pathlib import Path

import numpy as np
from sklearn.metrics import silhouette_score
from sklearn.mixture import GaussianMixture


CASES = ("homogeneous", "discrete", "gradient", "faint_structure",
         "asymmetric", "multicomponent")


def main(root):
    details = []
    choices = []
    for case in CASES:
        features = np.loadtxt(root / "benchmark-inputs" / f"{case}.csv",
                              delimiter=",", skiprows=1)
        if features.shape != (144, 17):
            raise ValueError(f"Unexpected feature shape for {case}: {features.shape}")
        case_rows = []
        for k in range(1, 9):
            model = GaussianMixture(n_components=k, covariance_type="diag",
                                    n_init=5, reg_covar=1e-5,
                                    random_state=20261128).fit(features)
            responsibility = model.predict_proba(features)
            entropy = -float(np.sum(responsibility * np.log(np.maximum(responsibility, 1e-300))))
            labels = model.predict(features)
            silhouette = (float(silhouette_score(features, labels))
                          if 1 < len(np.unique(labels)) < len(labels) else np.nan)
            case_rows.append(dict(case=case, k=k, bic=float(model.bic(features)),
                                  mdl_asymptotic_nats=float(model.bic(features))/2,
                                  icl_bic_plus_2_entropy=float(model.bic(features))+2*entropy,
                                  classification_entropy=entropy,
                                  silhouette=silhouette))
        details.extend(case_rows)
        choices.append(dict(case=case,
            bic_k=min(case_rows, key=lambda row:row["bic"])["k"],
            mdl_k=min(case_rows, key=lambda row:row["mdl_asymptotic_nats"])["k"],
            icl_k=min(case_rows, key=lambda row:row["icl_bic_plus_2_entropy"])["k"],
            silhouette_k=max(case_rows[1:], key=lambda row:row["silhouette"])["k"]))
    for name, rows in (("model-criterion-curves.csv", details),
                       ("model-criterion-choices.csv", choices)):
        with (root / name).open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)
    for row in choices:
        print(row)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: compare_model_criteria.py controlled_output_directory")
    main(Path(sys.argv[1]))
