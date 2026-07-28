#!/usr/bin/env python3
"""Create a locked, outcome-blind wet-lab validation panel and protocol."""
import json
import os
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(BASE, "results")


def main():
    scores = pd.read_csv(os.path.join(RES, "rescuability_map.csv"))
    # Human PMM2 variants only; animal-model equivalents cannot enter the panel.
    scores = scores[~scores["variant"].isin(["p.F115L"])].copy()
    # Deterministic panel: coverage across score bands and mechanisms.
    high = scores[scores["rescuability"] >= 0.8].drop_duplicates("mechanism").head(3)
    middle = scores[(scores["rescuability"] >= 0.45) & (scores["rescuability"] < 0.8)].drop_duplicates("mechanism").head(2)
    low = scores[scores["rescuability"] < 0.45].drop_duplicates("mechanism").head(2)
    panel = pd.concat([high, middle, low], ignore_index=True).drop_duplicates("variant")
    panel["panel_role"] = [
        "high-priority hypothesis" if x >= 0.8 else "intermediate comparator" if x >= 0.45 else "negative control"
        for x in panel["rescuability"]
    ]
    panel["outcome_blinded"] = True
    panel.to_csv(os.path.join(RES, "preregistered_experimental_panel.csv"), index=False)

    protocol = """# Pre-registered Experimental Validation Plan

## Primary hypothesis

The structural prioritization score is positively associated with pharmacochaperone-induced recovery of PMM2 activity.

## Locked panel

The variants in `preregistered_experimental_panel.csv` were selected deterministically before observing experimental outcomes. The panel includes high-score hypotheses, intermediate comparators, and low-score negative controls.

## Minimum experiment

1. Express WT PMM2 and every selected mutant under identical conditions.
2. Measure baseline soluble protein, thermal stability, and phosphomannomutase activity in at least three independent biological replicates.
3. Repeat after vehicle and pre-specified pharmacochaperone exposure; randomize sample order and blind the analyst to score rank.
4. Include WT, vehicle-only, and a literature-supported responsive variant as controls.

## Primary endpoint

Percent activity recovery relative to each mutant's vehicle condition. The primary test is a pre-specified Spearman correlation between the locked score and activity recovery, reported with a 95% bootstrap confidence interval.

## Secondary endpoints

- Change in melting temperature.
- Change in soluble protein fraction.
- Rank agreement for high-priority versus negative-control groups.

## Success criterion

The project will claim experimental support only if the primary association is positive, its uncertainty is reported, and at least one high-priority variant improves beyond assay variability while negative controls do not show comparable recovery. Null and contradictory outcomes will be reported unchanged.

## Scope

This is a research validation plan, not a clinical protocol. No patient treatment inference is permitted.
"""
    with open(os.path.join(RES, "experimental_preregistration.md"), "w", encoding="utf-8") as handle:
        handle.write(protocol)
    print(panel[["variant", "mechanism", "rescuability", "panel_role"]].to_string(index=False))


if __name__ == "__main__":
    main()
