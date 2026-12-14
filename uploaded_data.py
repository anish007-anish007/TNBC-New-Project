
from pathlib import Path

import pandas as pd


SUPPORTED_EXTENSIONS = {".csv", ".tsv", ".txt", ".xlsx"}


def _read_table(uploaded_file, filename):
    """Read a table while preserving duplicate column headers."""

    extension = Path(filename).suffix.lower()

    if extension not in SUPPORTED_EXTENSIONS:
        raise ValueError(
            "Unsupported file type. Please upload CSV, TSV, TXT, or XLSX."
        )

    uploaded_file.seek(0)

    if extension == ".xlsx":
        raw = pd.read_excel(
            uploaded_file,
            dtype=str,
            keep_default_na=False,
            header=None,
        )

    elif extension == ".csv":
        raw = pd.read_csv(
            uploaded_file,
            dtype=str,
            keep_default_na=False,
            header=None,
        )

    elif extension == ".tsv":
        raw = pd.read_csv(
            uploaded_file,
            sep="\t",
            dtype=str,
            keep_default_na=False,
            header=None,
        )

    else:
        raw = pd.read_csv(
            uploaded_file,
            sep=None,
            engine="python",
            dtype=str,
            keep_default_na=False,
            header=None,
        )

    if raw.empty:
        raise ValueError("The uploaded file contains no usable data.")

    # Extract original headers without automatically renaming duplicates.
    headers = raw.iloc[0].astype(str).str.strip().tolist()

    raw = raw.iloc[1:].reset_index(drop=True)
    raw.columns = headers

    return raw


def read_uploaded_matrix(
    uploaded_file,
    filename,
    orientation="Genes in rows, samples in columns",
    first_column_is_id=True,
):
    """
    Standardize uploaded expression matrices to:

        Rows    = genes/features
        Columns = samples

    Does not normalize, impute, filter, or remove duplicate identifiers.
    """

    raw = _read_table(uploaded_file, filename)

    # Remove completely empty rows and columns.
    raw = raw.replace(r"^\s*$", pd.NA, regex=True)
    raw = raw.dropna(axis=0, how="all")
    raw = raw.dropna(axis=1, how="all")

    if raw.empty:
        raise ValueError("The uploaded file contains no usable data.")

    raw.columns = [str(column).strip() for column in raw.columns]

    # Identify the first column.
    if first_column_is_id:
        identifiers = raw.iloc[:, 0].astype("string").str.strip()

        data = raw.iloc[:, 1:].copy()
        data.index = identifiers
        data.index.name = "Feature_ID"

    else:
        data = raw.copy()

        data.index = [
            f"Feature_{i + 1}" for i in range(len(data))
        ]

        data.index.name = "Generated_Feature_ID"

    if data.empty or data.shape[1] == 0:
        raise ValueError(
            "No expression-value columns were found. "
            "Check the identifier-column setting."
        )

    # Preserve sample identifiers, including duplicates.
    data.columns = [str(column).strip() for column in data.columns]

    # Convert expression values to numeric.
    original_values = data.copy()
    numeric = data.apply(pd.to_numeric, errors="coerce")

    blank_mask = original_values.apply(
        lambda column: column.astype("string").str.strip().eq("")
    )

    blank_mask = blank_mask.fillna(True)

    nonblank_mask = ~blank_mask
    invalid_numeric_mask = numeric.isna() & nonblank_mask

    missing_value_count = int(numeric.isna().sum().sum())
    invalid_numeric_count = int(invalid_numeric_mask.sum().sum())

    # Standardize orientation.
    if orientation == "Genes in rows, samples in columns":
        matrix = numeric.copy()

    elif orientation == "Samples in rows, genes in columns":
        matrix = numeric.transpose()

    else:
        raise ValueError(
            "Please select a supported matrix orientation."
        )

    # Count duplicates after standardizing orientation.
    duplicate_feature_count = int(
        matrix.index.duplicated(keep=False).sum()
    )

    duplicate_sample_count = int(
        pd.Index(matrix.columns).duplicated(keep=False).sum()
    )

    # Calculate dimensions and numeric values.
    total_cells = int(matrix.shape[0] * matrix.shape[1])
    numeric_cells = int(matrix.notna().sum().sum())

    qc = {
        "filename": filename,
        "features": int(matrix.shape[0]),
        "samples": int(matrix.shape[1]),
        "total_expression_cells": total_cells,
        "numeric_cells": numeric_cells,
        "missing_values": missing_value_count,
        "invalid_numeric_values": invalid_numeric_count,
        "duplicate_feature_ids": duplicate_feature_count,
        "duplicate_sample_ids": duplicate_sample_count,
        "orientation": orientation,
        "first_column_used_as_id": first_column_is_id,
        "generated_feature_ids": not first_column_is_id,
    }

    warnings = []

    if duplicate_feature_count:
        warnings.append(
            f"Duplicate feature identifiers detected: "
            f"{duplicate_feature_count} rows are involved."
        )

    if duplicate_sample_count:
        warnings.append(
            f"Duplicate sample identifiers detected: "
            f"{duplicate_sample_count} columns are involved."
        )

    if missing_value_count:
        warnings.append(
            f"Missing or non-numeric cells detected: "
            f"{missing_value_count}."
        )

    if invalid_numeric_count:
        warnings.append(
            f"Nonblank values that could not be converted to numbers: "
            f"{invalid_numeric_count}."
        )

    if not first_column_is_id:
        warnings.append(
            "Feature identifiers were generated because the first "
            "column was not used as an ID column."
        )

    if numeric_cells == 0:
        raise ValueError(
            "No numeric expression values were found. "
            "Check the file format and identifier-column setting."
        )

    return matrix, qc, warnings

def read_uploaded_metadata(uploaded_file, filename):
    """
    Read sample metadata while preserving its original columns.

    Does not assign biological groups or modify sample identifiers.
    """

    metadata = _read_table(uploaded_file, filename)

    # Clean whitespace and completely empty rows/columns.
    metadata = metadata.replace(r"^\s*$", pd.NA, regex=True)
    metadata = metadata.dropna(axis=0, how="all")
    metadata = metadata.dropna(axis=1, how="all")

    if metadata.empty:
        raise ValueError(
            "The uploaded metadata file contains no usable data."
        )

    metadata.columns = [
        str(column).strip() for column in metadata.columns
    ]

    # Preserve metadata values as text.
    for column in metadata.columns:
        metadata[column] = (
            metadata[column]
            .astype("string")
            .str.strip()
        )

    return metadata.reset_index(drop=True)
