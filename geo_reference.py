
from pathlib import Path

import pandas as pd
import streamlit as st

# --------------------------------------------------
# GSE76124 file locations
# --------------------------------------------------

PROJECT_DIR = Path(__file__).resolve().parent

EXPRESSION_FILE = PROJECT_DIR / "GSE76124_expression.csv"
METADATA_FILE = PROJECT_DIR / "GSE76124_metadata.csv"
ANNOTATION_FILE = PROJECT_DIR / "GSE76124_probe_annotation.csv"


def check_geo_files():
    """Check that all required GSE76124 files are available."""

    required_files = [
        EXPRESSION_FILE,
        METADATA_FILE,
        ANNOTATION_FILE,
    ]

    missing_files = [
        file.name for file in required_files if not file.exists()
    ]

    if missing_files:
        raise FileNotFoundError(
            f"Missing GSE76124 files: {', '.join(missing_files)}"
        )

    return True




@st.cache_data(show_spinner="Loading GSE76124 reference dataset...")
def load_geo_data():
    """Load GSE76124 expression, metadata, and probe annotation data."""

    if EXPRESSION_FILE.exists():
        expression = pd.read_csv(EXPRESSION_FILE)
    elif (PROJECT_DIR / "GSE76124_expression.csv.gz").exists():
        expression = pd.read_csv(PROJECT_DIR / "GSE76124_expression.csv.gz")
    else:
        expression = pd.read_csv(
            "https://github.com/anish007-anish007/TNBC-New-Project/releases/download/v1.0/GSE76124_expression.csv.gz",
            compression="gzip"
        )

    metadata = pd.read_csv(METADATA_FILE)
    annotation = pd.read_csv(ANNOTATION_FILE)

    return expression, metadata, annotation

def validate_sample_alignment(expression, metadata):
    """Validate sample IDs and their order across expression and metadata."""

    expression_samples = expression.columns[1:].tolist()
    metadata_samples = metadata["sample_id"].tolist()

    if len(expression_samples) != len(set(expression_samples)):
        raise ValueError("Duplicate sample IDs found in expression data.")

    if len(metadata_samples) != len(set(metadata_samples)):
        raise ValueError("Duplicate sample IDs found in metadata.")

    if expression_samples != metadata_samples:
        raise ValueError(
            "Expression and metadata sample IDs do not match "
            "in the same order."
        )

    return {
        "valid": True,
        "sample_count": len(expression_samples),
        "sample_order_matches": True,
    }
    
import numpy as np


def validate_expression_data(expression):
    """Check the quality and numeric validity of expression values."""

    probe_ids = expression.iloc[:, 0]
    expression_values = expression.iloc[:, 1:]

    numeric_values = expression_values.apply(
        pd.to_numeric, errors="coerce"
    )

    missing_values = int(numeric_values.isna().sum().sum())

    infinite_values = int(
        np.isinf(numeric_values.to_numpy(dtype=float)).sum()
    )

    return {
        "probe_count": int(len(probe_ids)),
        "sample_count": int(expression_values.shape[1]),
        "duplicate_probe_ids": int(probe_ids.duplicated().sum()),
        "missing_expression_values": missing_values,
        "non_numeric_values": missing_values,
        "infinite_values": infinite_values,
        "all_values_numeric": bool(
            missing_values == 0 and infinite_values == 0
        ),
    }
    
def validate_probe_annotation(expression, annotation):
    """Check probe annotation coverage and mapping categories."""

    expression_probes = set(expression.iloc[:, 0].astype(str))
    annotation_probes = set(annotation["probe_id"].astype(str))

    missing_annotations = expression_probes - annotation_probes
    extra_annotations = annotation_probes - expression_probes

    mapping_counts = (
        annotation["mapping_status"]
        .value_counts()
        .to_dict()
    )

    return {
        "expression_probe_count": len(expression_probes),
        "annotation_probe_count": len(annotation_probes),
        "missing_annotations": len(missing_annotations),
        "extra_annotations": len(extra_annotations),
        "mapping_status_counts": mapping_counts,
        "all_probes_annotated": (
            len(missing_annotations) == 0
            and len(extra_annotations) == 0
        ),
    }
    
def summarise_tnbc_subtypes(metadata):
    """Summarise the number of samples in each TNBC subtype."""

    if "tnbc_subtype" not in metadata.columns:
        raise ValueError("The tnbc_subtype column is missing.")

    subtype_counts = (
        metadata["tnbc_subtype"]
        .value_counts(dropna=False)
        .to_dict()
    )

    return {
        "total_samples": int(len(metadata)),
        "subtype_counts": subtype_counts,
    }
    
def summarise_study_sets(metadata):
    """Summarise discovery and validation sample counts."""

    if "study_set" not in metadata.columns:
        raise ValueError("The study_set column is missing.")

    set_counts = (
        metadata["study_set"]
        .value_counts(dropna=False)
        .to_dict()
    )

    return {
        "total_samples": int(len(metadata)),
        "study_set_counts": set_counts,
        "is_external_validation": False,
        "note": (
            "The validation set is part of GSE76124, "
            "not an independent external dataset."
        ),
    }
    
def validate_geo_dataset():
    """Run all GSE76124 validation checks and return one report."""

    expression, metadata, annotation = load_geo_data()

    sample_check = validate_sample_alignment(
        expression, metadata
    )

    expression_check = validate_expression_data(
        expression
    )

    annotation_check = validate_probe_annotation(
        expression, annotation
    )

    subtype_summary = summarise_tnbc_subtypes(
        metadata
    )

    study_set_summary = summarise_study_sets(
        metadata
    )

    return {
        "dataset": "GSE76124",
        "sample_alignment": sample_check,
        "expression_quality": expression_check,
        "probe_annotation": annotation_check,
        "tnbc_subtypes": subtype_summary,
        "study_sets": study_set_summary,
    }
