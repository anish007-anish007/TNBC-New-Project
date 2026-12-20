import hashlib
import streamlit as st
import pandas as pd
import subprocess
import tempfile
from pathlib import Path
from datetime import date
from data_quality import calculate_data_quality
from uploaded_data import read_uploaded_matrix, read_uploaded_metadata
from geo_reference import validate_geo_dataset
def run_deseq2_analysis(
    matrix,
    sample_groups,
    group_column,
    group_a,
    group_b
):
    """Run DESeq2 in WSL using temporary input and output files."""

    script_path = Path(__file__).resolve().parent / "run_deseq2.R"

    if not script_path.exists():
        raise FileNotFoundError(
            f"DESeq2 script not found: {script_path}"
        )

    with tempfile.TemporaryDirectory(
        prefix="tnbc_deseq2_"
    ) as temp_dir:

        temp_path = Path(temp_dir)

        counts_path = temp_path / "counts.csv"
        metadata_path = temp_path / "metadata.csv"
        output_path = temp_path / "results.csv"

        # Save expression matrix with gene identifiers.
        counts_to_save = matrix.copy()
        counts_to_save.index.name = "gene"
        counts_to_save.to_csv(counts_path)

        # Align validated group labels with expression sample order.
        sample_ids = [str(column).strip() for column in matrix.columns]

        aligned_groups = sample_groups.reindex(sample_ids)

        if aligned_groups.isna().any():
            raise ValueError(
                "Some expression samples have no validated group label."
            )

        # Build metadata using the sample-ID column expected by R.
        metadata_to_save = pd.DataFrame({
            "Sample_ID": sample_ids,
            group_column: aligned_groups.astype(str).tolist()
        })

        metadata_to_save.to_csv(metadata_path, index=False)

        # Convert Windows file paths into WSL-compatible paths.
        def to_wsl_path(windows_path):
            result = subprocess.run(
                [
                    "wsl.exe",
                    "wslpath",
                    "-a",
                    str(windows_path).replace("\\", "/")
                ],
                capture_output=True,
                text=True,
                check=True
            )
            return result.stdout.strip()

        script_linux = to_wsl_path(script_path)
        counts_linux = to_wsl_path(counts_path)
        metadata_linux = to_wsl_path(metadata_path)
        output_linux = to_wsl_path(output_path)

        # Execute the R script through WSL.
        process = subprocess.run(
            [
                "wsl.exe",
                "Rscript",
                script_linux,
                counts_linux,
                metadata_linux,
                str(group_column),
                str(group_a),
                str(group_b),
                output_linux
            ],
            capture_output=True,
            text=True,
            timeout=600
        )

        if process.returncode != 0:
            raise RuntimeError(
                process.stderr or process.stdout or
                "DESeq2 execution failed."
            )

        if not output_path.exists():
            raise FileNotFoundError(
                "DESeq2 completed but its results file was not created."
            )

        # Read results before temporary files are deleted.
        results = pd.read_csv(output_path)

        return results, process.stdout

# --------------------------------------------------
# PAGE CONFIGURATION
# --------------------------------------------------

st.set_page_config(
    page_title="TNBC New Project",
    page_icon="\U0001F9EC",
    layout="wide"
)

# --------------------------------------------------
# CUSTOM STYLING
# --------------------------------------------------

st.markdown("""
<style>
.main {
    background-color: #f7f9fc;
}
.block-container {
    padding-top: 2rem;
}
h1, h2, h3 {
    color: #183153;
}
</style>
""", unsafe_allow_html=True)

# --------------------------------------------------
# HEADER
# --------------------------------------------------

st.title("\U0001F9EC TNBC New Project")
st.subheader("Research Evidence Workspace")

st.write(
    "An interactive workspace for documenting, "
    "evaluating and reporting TNBC biomarker research."
)

st.info(
    "DEMO MODE: The information shown is illustrative. "
    "It is not a validated scientific result."
)

# --------------------------------------------------
# SIDEBAR - PROJECT CONFIGURATION
# --------------------------------------------------

st.sidebar.title("Project Configuration")

project_name = st.sidebar.text_input(
    "Project name",
    value="TNBC New Project"
)

geo_accession = st.sidebar.text_input(
    "GEO / Dataset accession",
    value="GSE31519"
)

st.sidebar.divider()

st.sidebar.caption("TNBC Research Demo | Version 1.0")

# --------------------------------------------------
# PROJECT OVERVIEW
# --------------------------------------------------

st.header("PROJECT OVERVIEW")

st.write(
    "**Research description:** "
    "TNBC biomarker discovery and validation research."
)

col1, col2, col3 = st.columns(3)
with col1:
    st.metric("Project", project_name)

with col2:
    st.metric("Dataset accession", geo_accession)

with col3:
    st.metric("Workspace sections", "05")

st.divider()

# --------------------------------------------------
# RESEARCH EVIDENCE WORKSPACE
# --------------------------------------------------

st.header("Research Evidence Workspace")

tab1, tab2, tab3, tab4, tab5 = st.tabs([
    "01 Dataset Provenance",
    "02 Data Quality",
    "03 Candidate Signals",
    "04 Independent Validation",
    "05 Evidence Report"
])


# --------------------------------------------------
# TAB 1 - DATASET PROVENANCE
# --------------------------------------------------

with tab1:

    st.subheader("01 | Dataset Provenance")

    st.write(
        "Upload your expression dataset and document its source "
        "and experimental characteristics. Other workspace sections "
        "will use the uploaded dataset where supported."
    )

    st.markdown("### 1. Dataset information")

    source = st.text_input(
        "Dataset source",
        placeholder="Example: GEO, TCGA, ArrayExpress",
        key="upload_source"
    )

    accession = st.text_input(
        "Dataset accession (optional)",
        placeholder="Example: GSE31519",
        key="upload_accession"
    )

    organism = st.selectbox(
        "Organism",
        ["Homo sapiens", "Mus musculus", "Other"],
        key="upload_organism"
    )

    if organism == "Other":
        organism_other = st.text_input(
            "Specify organism",
            key="upload_organism_other"
        )
    else:
        organism_other = ""

    st.markdown("### 2. Expression data information")

    expression_type = st.selectbox(
        "Expression data type",
        [
            "Not specified",
            "Raw RNA-seq counts",
            "Normalized RNA-seq expression",
            "TPM",
            "FPKM / FPKM-UQ",
            "Microarray intensity",
            "Other"
        ],
        key="upload_expression_type"
    )

    normalization = st.selectbox(
        "Normalization information",
        [
            "Not specified",
            "Raw / not normalized",
            "Library-size normalized",
            "TPM normalized",
            "FPKM normalized",
            "Microarray normalized",
            "Other / custom normalization"
        ],
        key="upload_normalization"
    )

    normalization_notes = st.text_area(
        "Normalization details or method",
        placeholder=(
            "Enter the normalization method if known. "
            "Do not guess if this information is unavailable."
        ),
        key="upload_normalization_notes"
    )

    orientation = st.selectbox(
        "Expression matrix orientation",
        [
            "Genes in rows, samples in columns",
            "Samples in rows, genes in columns"
        ],
        key="upload_orientation"
    )

    first_column_is_id = st.checkbox(
        "The first column contains gene or sample identifiers",
        value=True,
        key="upload_first_column_id"
    )

    st.markdown("### 3. Upload expression dataset")

    uploaded_file = st.file_uploader(
        "Choose expression matrix",
        type=["csv", "tsv", "txt", "xlsx"],
        help="Supported formats: CSV, TSV, TXT and XLSX.",
        key="expression_matrix_upload"
    )

    st.markdown("### 4. Optional sample metadata")

    sample_metadata_file = st.file_uploader(
        "Upload sample metadata (optional)",
        type=["csv", "tsv", "txt", "xlsx"],
        help=(
            "Metadata should contain sample identifiers and, if available, "
            "phenotype or group information."
        ),
        key="sample_metadata_upload"
    )

    collection_details = st.text_area(
        "Sample collection details",
        placeholder="Describe sample collection and cohort characteristics.",
        key="upload_collection_details"
    )

    provenance_notes = st.text_area(
        "Provenance notes",
        placeholder="Add publication, source URL, platform or other notes.",
        key="upload_provenance_notes"
    )

    st.divider()

    st.markdown("### 5. Uploaded dataset status")

    if uploaded_file is not None:

        try:
            matrix, qc, warnings = read_uploaded_matrix(
                uploaded_file,
                uploaded_file.name,
                orientation=orientation,
                first_column_is_id=first_column_is_id
            )
            matrix_fingerprint = hashlib.sha256(
                pd.util.hash_pandas_object(
                    matrix,
                    index=True
                ).values.tobytes()
            ).hexdigest()

            st.session_state["uploaded_matrix_fingerprint"] = (
                matrix_fingerprint
            )
            st.session_state["uploaded_matrix"] = matrix
            st.session_state["uploaded_qc"] = qc
            st.session_state["uploaded_warnings"] = warnings

            st.session_state["uploaded_dataset_info"] = {
                "filename": uploaded_file.name,
                "source": source,
                "accession": accession,
                "organism": (
                    organism_other if organism == "Other" else organism
                ),
                "expression_type": expression_type,
                "normalization": normalization,
                "normalization_notes": normalization_notes,
                "collection_details": collection_details,
                "provenance_notes": provenance_notes,
                "metadata_filename": (
                    sample_metadata_file.name
                    if sample_metadata_file is not None
                    else None
                )
            }

            st.session_state["uploaded_dataset_info"] = {
                "filename": uploaded_file.name,
                "source": source,
                "accession": accession,
                "organism": (
                    organism_other if organism == "Other" else organism
                ),
                "expression_type": expression_type,
                "normalization": normalization,
                "normalization_notes": normalization_notes,
                "collection_details": collection_details,
                "provenance_notes": provenance_notes,
                "metadata_filename": (
                    sample_metadata_file.name
                    if sample_metadata_file is not None
                    else None
                )
            }
            # Read and store optional sample metadata.
            if sample_metadata_file is not None:
                try:
                    metadata = read_uploaded_metadata(
                        sample_metadata_file,
                        sample_metadata_file.name
                    )

                    st.session_state["uploaded_metadata"] = metadata

                    st.success(
                        "Sample metadata uploaded and read successfully."
                    )

                    st.markdown("#### Sample metadata preview")

                    st.dataframe(
                        metadata.head(10),
                        use_container_width=True
                    )

                    # Sample ID matching and metadata validation.
                    st.markdown("#### Sample ID matching and validation")

                    metadata_columns = list(metadata.columns)

                    sample_id_options = [
                        str(column).strip().lower()
                        for column in metadata_columns
                    ]

                    sample_id_default = next(
                        (
                            i for i, column in enumerate(sample_id_options)
                            if column in [
                                "sample_id", "sample id", "sample",
                                "geo_accession"
                            ]
                        ),
                        0
                    )

                    sample_id_column = st.selectbox(
                        "Select the metadata sample ID column",
                        metadata_columns,
                        index=sample_id_default,
                        key="metadata_sample_id_column"
                    )

                    group_options = [
                        column for column in metadata_columns
                        if column != sample_id_column
                    ]

                    if group_options:
                        group_default = next(
                            (
                                i for i, column in enumerate(group_options)
                                if str(column).strip().lower() in [
                                    "group", "condition", "phenotype",
                                    "class", "subtype"
                                ]
                            ),
                            0
                        )

                        group_column = st.selectbox(
                            "Select the biological group / phenotype column",
                            group_options,
                            index=group_default,
                            key="metadata_group_column"
                        )

                        metadata_ids = (
                            metadata[sample_id_column]
                            .astype("string")
                            .str.strip()
                        )

                        metadata_ids = metadata_ids.replace("", pd.NA)
                        valid_metadata_ids = metadata_ids.dropna()

                        matrix_ids = pd.Index(
                            [str(column).strip() for column in matrix.columns]
                        )

                        duplicate_metadata_ids = int(
                            valid_metadata_ids.duplicated(
                                keep=False
                            ).sum()
                        )

                        duplicate_matrix_ids = int(
                            matrix_ids.duplicated(keep=False).sum()
                        )

                        metadata_id_set = set(valid_metadata_ids)
                        matrix_id_set = set(matrix_ids)

                        matched_ids = matrix_id_set.intersection(
                            metadata_id_set
                        )

                        unmatched_matrix_ids = matrix_id_set - metadata_id_set
                        unmatched_metadata_ids = metadata_id_set - matrix_id_set

                        group_values = (
                            metadata.loc[
                                metadata_ids.isin(matched_ids),
                                group_column
                            ]
                            .astype("string")
                            .str.strip()
                        )

                        missing_group_labels = int(
                            (
                                group_values.isna()
                                | group_values.eq("")
                            ).sum()
                        )

                        c1, c2, c3 = st.columns(3)

                        c1.metric(
                            "Matched sample IDs",
                            len(matched_ids)
                        )

                        c2.metric(
                            "Unmatched expression samples",
                            len(unmatched_matrix_ids)
                        )

                        c3.metric(
                            "Unmatched metadata samples",
                            len(unmatched_metadata_ids)
                        )

                        st.write(
                            f"Duplicate metadata sample IDs: "
                            f"{duplicate_metadata_ids}"
                        )

                        st.write(
                            f"Duplicate expression sample IDs: "
                            f"{duplicate_matrix_ids}"
                        )

                        st.write(
                            f"Missing group labels: {missing_group_labels}"
                        )

                        if unmatched_matrix_ids:
                            st.warning(
                                "Expression samples missing from metadata: "
                                + ", ".join(sorted(unmatched_matrix_ids))
                            )

                        if unmatched_metadata_ids:
                            st.warning(
                                "Metadata samples not found in expression "
                                "matrix: "
                                + ", ".join(sorted(unmatched_metadata_ids))
                            )

                        validation_passed = (
                            len(matched_ids) == len(matrix_ids)
                            and not unmatched_matrix_ids
                            and not unmatched_metadata_ids
                            and duplicate_metadata_ids == 0
                            and duplicate_matrix_ids == 0
                            and missing_group_labels == 0
                        )

                        st.session_state[
                            "metadata_validation_passed"
                        ] = validation_passed
                        # Store sample group information only when validation passes.
                        if validation_passed:
                            validated_metadata = metadata.copy()

                            validated_metadata["_sample_id"] = (
                                validated_metadata[sample_id_column]
                                .astype("string")
                                .str.strip()
                            )

                            validated_metadata["_group"] = (
                                validated_metadata[group_column]
                                .astype("string")
                                .str.strip()
                            )

                            validated_metadata = validated_metadata.set_index(
                                "_sample_id"
                            )

                            # Align group labels with the expression matrix sample order.
                            sample_groups = validated_metadata.loc[
                                [str(column).strip() for column in matrix.columns],
                                "_group"
                            ]

                            st.session_state["uploaded_sample_groups"] = sample_groups
                            st.session_state["uploaded_group_counts"] = (
                                sample_groups.value_counts().to_dict()
                            )

                        else:
                            st.session_state.pop("uploaded_sample_groups", None)
                            st.session_state.pop("uploaded_group_counts", None)

                        if validation_passed:
                            st.success(
                                "Sample IDs match and group labels are "
                                "complete. Metadata validation passed."
                            )
                        else:
                         st.warning(
                            "Metadata validation is incomplete. "
                            "Review the matching and quality checks "
                            "before downstream analysis."
                        )

                    else:
                        st.warning(
                            "A separate group or phenotype column is "
                            "required for biological group validation."
                        )


                except Exception as metadata_error:
                    st.session_state.pop(
                        "uploaded_metadata", None
                    )

                    st.warning(
                        f"Could not read sample metadata: {metadata_error}"
                    )
            else:
                st.session_state.pop("uploaded_metadata", None)
            st.success(
                "Expression dataset uploaded and parsed successfully."
            )

            col1, col2, col3 = st.columns(3)

            col1.metric(
                "Features / genes",
                f"{qc['features']:,}"
            )

            col2.metric(
                "Samples",
                f"{qc['samples']:,}"
            )

            col3.metric(
                "Numeric expression values",
                f"{qc['numeric_cells']:,}"
            )

            st.markdown("#### Expression matrix preview")

            # Create a display-only copy with unique column names.
            # The original matrix remains unchanged for QC analysis.
            preview_matrix = matrix.head(10).copy()

            display_columns = []
            column_counts = {}

            for column in preview_matrix.columns:

                column = str(column)

                if column not in column_counts:
                    column_counts[column] = 1
                    display_columns.append(column)

                else:
                    column_counts[column] += 1

                    display_columns.append(
                        f"{column} [duplicate {column_counts[column]}]"
                    )

            preview_matrix.columns = display_columns

            st.dataframe(
                preview_matrix,
                use_container_width=True
            )

            if warnings:

                st.warning("Data-quality observations")

                for warning in warnings:
                    st.write(f"- {warning}")

            st.caption(
                "The uploaded values have not been normalized, imputed, "
                "filtered or analyzed for differential expression."
            )

        except Exception as error:

            st.session_state.pop("uploaded_matrix", None)
            st.session_state.pop("uploaded_qc", None)
            st.session_state.pop("uploaded_warnings", None)
            st.session_state.pop("uploaded_dataset_info", None)

            st.error(
                f"Could not read the uploaded dataset: {error}"
            )

    else:

        st.session_state.pop("uploaded_matrix", None)
        st.session_state.pop("uploaded_qc", None)
        st.session_state.pop("uploaded_warnings", None)
        st.session_state.pop("uploaded_dataset_info", None)

        st.info(
            "No expression dataset uploaded yet. "
            "Upload a file above to begin."
        )


# --------------------------------------------------
# TAB 2 - DATA QUALITY
# --------------------------------------------------

with tab2:

    st.subheader("02 | Data Quality")

    st.write(
        "Automatically generated quality checks for the dataset "
        "uploaded in Dataset Provenance."
    )

    # Check whether an uploaded dataset is available.
    if "uploaded_matrix" in st.session_state:

        matrix = st.session_state["uploaded_matrix"]
        # --------------------------------------------------
        # VALIDATED SAMPLE GROUP INFORMATION
        # --------------------------------------------------

        metadata_groups_validated = (
            st.session_state.get("metadata_validation_passed", False)
            and "uploaded_group_counts" in st.session_state
        )

        group_counts = st.session_state.get(
            "uploaded_group_counts", {}
        )

        if metadata_groups_validated:

            group_summary = ", ".join(
                f"{group}: {count} samples"
                for group, count in group_counts.items()
            )

            group_status = (
                f"Validated sample group labels supplied in metadata: "
                f"{group_summary}"
            )

            group_limitation = (
                "Sample group labels passed metadata matching checks. "
                "Their biological interpretation and suitability for "
                "statistical analysis still require review."
            )

            metadata_next_step = (
                "Review the biological definitions and suitability "
                "of the supplied sample groups."
            )

        else:

            group_status = (
                "Validated biological group labels: Not established"
            )

            group_limitation = (
                "Biological group labels and phenotype associations "
                "have not been established."
            )

            metadata_next_step = (
                "Upload and verify sample phenotype or group metadata."
            )

        qc = st.session_state["uploaded_qc"]
        dataset_info = st.session_state["uploaded_dataset_info"]
        warnings = st.session_state["uploaded_warnings"]

        st.markdown("### Uploaded dataset")

        st.write(f"**File:** {qc['filename']}")
        st.write(
            f"**Source:** {dataset_info.get('source') or 'Not provided'}"
        )
        st.write(
            f"**Accession:** "
            f"{dataset_info.get('accession') or 'Not provided'}"
        )

        st.divider()

        st.markdown("### Basic dataset metrics")

        c1, c2, c3 = st.columns(3)

        with c1:
            st.metric(
                "Features / genes",
                f"{qc['features']:,}"
            )

        with c2:
            st.metric(
                "Samples",
                f"{qc['samples']:,}"
            )

        with c3:
            st.metric(
                "Numeric expression values",
                f"{qc['numeric_cells']:,}"
            )

        st.markdown("### Data integrity checks")

        c1, c2, c3 = st.columns(3)

        with c1:
            st.metric(
                "Missing or non-numeric cells",
                f"{qc['missing_values']:,}"
            )

        with c2:
            st.metric(
                "Invalid numeric values",
                f"{qc['invalid_numeric_values']:,}"
            )

        with c3:
            st.metric(
                "Duplicate feature IDs",
                f"{qc['duplicate_feature_ids']:,}"
            )

        st.metric(
            "Duplicate sample IDs",
            f"{qc['duplicate_sample_ids']:,}"
        )

        st.markdown("### Quality observations")

        if warnings:
            for warning in warnings:
                st.warning(warning)
        else:
            st.success(
                "No missing values, invalid numeric values, "
                "or duplicate identifiers were detected."
            )

        st.markdown("### Data interpretation")

        st.write(
            f"**Expression data type:** "
            f"{dataset_info.get('expression_type', 'Not specified')}"
        )

        st.write(
            f"**Normalization:** "
            f"{dataset_info.get('normalization', 'Not specified')}"
        )

        st.write(
            f"**Matrix orientation:** {qc['orientation']}"
        )

        st.info(
            "These checks describe file structure and numeric data "
            "integrity only. They do not establish biological sample "
            "balance, batch effects, technical replicates, or "
            "differential expression."
        )

    
    else:

        st.info(
            "No uploaded dataset is available. "
            "You can inspect the built-in GSE76124 TNBC reference dataset below."
        )

        st.divider()

        st.markdown("### GSE76124 TNBC reference dataset")

        try:
            geo_report = validate_geo_dataset()

            st.success(
                "GSE76124 reference files loaded and validation checks passed."
            )

            st.markdown("#### Dataset overview")

            c1, c2, c3 = st.columns(3)

            with c1:
                st.metric("TNBC samples", "198")

            with c2:
                st.metric("Expression probes", "54,675")

            with c3:
                st.metric("Platform", "GPL570")

            st.caption(
                "RMA-normalised, log2-transformed Affymetrix microarray data."
            )

            st.markdown("#### Expression quality")

            expression_qc = geo_report["expression_quality"]

            c1, c2, c3 = st.columns(3)

            with c1:
                st.metric(
                    "Missing values",
                    expression_qc["missing_expression_values"]
                )

            with c2:
                st.metric(
                    "Duplicate probe IDs",
                    expression_qc["duplicate_probe_ids"]
                )

            with c3:
                st.metric(
                    "Infinite values",
                    expression_qc["infinite_values"]
                )

            st.markdown("#### Probe annotation coverage")

            annotation_qc = geo_report["probe_annotation"]

            for mapping, count in annotation_qc[
                "mapping_status_counts"
            ].items():
                st.write(
                    f"**{mapping.replace('_', ' ').title()}:** "
                    f"{count:,} probes"
                )

            st.markdown("#### TNBC molecular subtypes")

            subtype_counts = geo_report[
                "tnbc_subtypes"
            ]["subtype_counts"]

            subtype_df = pd.DataFrame(
                list(subtype_counts.items()),
                columns=["TNBC subtype", "Samples"]
            )

            st.bar_chart(
                subtype_df.set_index("TNBC subtype")
            )

            st.markdown("#### Discovery and validation sets")

            study_counts = geo_report[
                "study_sets"
            ]["study_set_counts"]

            c1, c2 = st.columns(2)

            with c1:
                st.metric(
                    "Discovery TN",
                    study_counts.get("Discovery TN", 0)
                )

            with c2:
                st.metric(
                    "Validation TN",
                    study_counts.get("Validation TN", 0)
                )

            st.warning(
                "The 114-sample validation set belongs to GSE76124 "
                "itself. It is not an independent external validation cohort."
            )

            st.info(
                "This dataset contains processed microarray expression "
                "values, not raw RNA-seq counts. It must not be analysed "
                "using the application's DESeq2 count workflow."
            )

        except Exception as e:
            st.error(
                f"Could not load or validate GSE76124: {e}"
            )

# --------------------------------------------------
# TAB 3 - CANDIDATE SIGNALS
# --------------------------------------------------

with tab3:

    st.subheader("03 | Candidate Signals")

    st.write(
        "Identify genes for further investigation using "
        "statistically supported analysis."
    )

    if "uploaded_matrix" in st.session_state:

        matrix = st.session_state["uploaded_matrix"]
        metadata_next_step = (
                "Upload and verify sample phenotype or group metadata."
            )
        qc = st.session_state["uploaded_qc"]
        dataset_info = st.session_state["uploaded_dataset_info"]

        st.markdown("### Uploaded dataset overview")

        st.metric(
            "Available genes / features",
            f"{qc['features']:,}"
        )

        st.write(
            f"**Dataset:** {qc['filename']}"
        )

        st.write(
            f"**Expression data type:** "
            f"{dataset_info.get('expression_type', 'Not specified')}"
        )

        st.write(
            f"**Normalization:** "
            f"{dataset_info.get('normalization', 'Not specified')}"
        )

        st.markdown("### Differential expression readiness")

        expression_type = dataset_info.get(
            "expression_type",
            "Not specified"
        )

        if expression_type == "Not specified":

            st.warning(
                "Expression data type has not been specified. "
                "Differential expression analysis cannot be selected safely."
            )

        else:

            st.info(
                f"Declared expression data type: {expression_type}. "
                "The appropriate analysis method still needs to be "
                "established and validated."
            )

        st.warning(
            "No candidate genes or statistical results are being reported. "
            "A valid differential expression analysis requires biological "
            "group labels, appropriate sample metadata, a suitable "
            "statistical method and the correct preprocessing pipeline."
        )

        # --------------------------------------------------
        # DESeq2 ANALYSIS CONFIGURATION
        # --------------------------------------------------

        st.markdown("### DESeq2 differential expression")

        expression_type = dataset_info.get(
            "expression_type",
            "Not specified"
        )

        metadata_ready = (
            st.session_state.get("metadata_validation_passed", False)
            and "uploaded_sample_groups" in st.session_state
        )

        if expression_type != "Raw RNA-seq counts":

            st.warning(
                "DESeq2 requires raw RNA-seq integer counts. "
                "The uploaded expression type is not eligible."
            )

        elif not metadata_ready:

            st.warning(
                "Upload and validate sample metadata before configuring "
                "differential expression analysis."
            )

        else:

            st.success(
                "Raw RNA-seq counts declared and sample metadata validated."
            )

            available_groups = list(
                st.session_state["uploaded_group_counts"].keys()
            )

            if len(available_groups) < 2:

                st.warning(
                    "At least two distinct biological groups are required."
                )

            else:


                comparison_mode = st.radio(
                    "Comparison type",
                    [
                        "TNBC vs normal breast tissue",
                        "Select any two groups"
                    ],
                    key="deseq2_comparison_mode"
                )

                if comparison_mode == "TNBC vs normal breast tissue":

                    st.write(
                        "Select the metadata labels corresponding to "
                        "normal breast tissue and TNBC."
                    )

                    normal_group = st.selectbox(
                        "Normal breast tissue group",
                        available_groups,
                        key="deseq2_normal_group"
                    )

                    tnbc_options = [
                        group for group in available_groups
                        if group != normal_group
                    ]

                    tnbc_group = st.selectbox(
                        "TNBC group",
                        tnbc_options,
                        key="deseq2_tnbc_group"
                    )

                    group_a = normal_group
                    group_b = tnbc_group

                else:

                    group_a = st.selectbox(
                        "Reference group (Group A)",
                        available_groups,
                        key="deseq2_group_a"
                    )

                    group_b_options = [
                        group for group in available_groups
                        if group != group_a
                    ]

                    group_b = st.selectbox(
                        "Comparison group (Group B)",
                        group_b_options,
                        key="deseq2_group_b"
                    )

                st.info(
                    f"Configured comparison: {group_a} (reference) vs "
                    f"{group_b} (comparison). "
                    "No differential expression analysis has been run yet."
                )

                count_a = st.session_state["uploaded_group_counts"].get(
                    group_a, 0
                )

                count_b = st.session_state["uploaded_group_counts"].get(
                    group_b, 0
                )

                st.write(
                    f"**{group_a}:** {count_a} samples"
                )

                st.write(
                    f"**{group_b}:** {count_b} samples"
                )

                if count_a < 3 or count_b < 3:

                    st.error(
                        "DESeq2 analysis is blocked: this project requires "
                        "at least 3 biological replicates in each group "
                        "as an initial safeguard. Your current dataset "
                        "does not meet this requirement."
                    )

                else:

                    st.success(
                        "Initial sample-count safeguard passed. "
                        "Additional experimental-design checks are "
                        "still required before analysis."
                    )

                    # Confirm that the current dataset uses an
                    # independent, unpaired two-group design.
                    group_column = st.session_state.get(
                        "metadata_group_column"
                    )

                    st.warning(
                        "This initial DESeq2 implementation uses "
                        "an unpaired two-group model. It does not "
                        "adjust for batch effects or other covariates."
                    )
                    synthetic_test_mode = st.checkbox(
                        "These are synthetic data. I am running "
                        "a software integration test only.",
                        key="deseq2_synthetic_test_mode"
                    )

                    design_confirmed = False

                    if not synthetic_test_mode:
                        design_confirmed = st.checkbox(
                            "I confirm that these are independent "
                            "biological replicates, not technical "
                            "replicates, and that an unpaired two-group "
                            "analysis is appropriate.",
                            key="deseq2_design_confirmed"
                        )

                    try:
                        wsl_available = (
                            __import__("platform").system() == "Windows"
                            and subprocess.run(
                                ["wsl.exe", "--status"],
                                capture_output=True,
                                text=True,
                                timeout=10
                            ).returncode == 0
                        )
                    except (FileNotFoundError, subprocess.TimeoutExpired, OSError):
                        wsl_available = False

                    analysis_allowed = (
                        (synthetic_test_mode or design_confirmed)
                        and wsl_available
                    )

                    if not wsl_available:
                        st.info(
                            "DESeq2 execution is unavailable in this deployment "
                            "because the required Windows WSL environment is not present. "
                            "Other application features remain available."
                        )

                    if st.button(
                        "Run DESeq2 analysis",
                        disabled=not analysis_allowed,
                        key="run_deseq2_button"
                    ):
                        try:
                            with st.spinner(
                                "Running DESeq2 in WSL. Please wait..."
                            ):
                                results, r_log = run_deseq2_analysis(
                                    matrix=matrix,
                                    sample_groups=st.session_state[
                                        "uploaded_sample_groups"
                                    ],
                                    group_column=group_column,
                                    group_a=group_a,
                                    group_b=group_b
                                )
                            st.session_state["deseq2_results"] = results
                            st.session_state["deseq2_run_log"] = r_log
                            st.session_state["deseq2_run_dataset"] = (
                                dataset_info.get("filename")
                            )
                            st.session_state["deseq2_run_fingerprint"] = (
                            st.session_state.get("uploaded_matrix_fingerprint")
                            )
                            st.session_state["deseq2_run_groups"] = (
                                group_a,
                                group_b
                            )
                            st.session_state["deseq2_run_is_synthetic"] = (
                                synthetic_test_mode
                            )

                            st.success(
                                "DESeq2 analysis completed successfully."
                            )

                        except Exception as error:
                            st.error(
                                f"DESeq2 analysis failed: {error}"
                            )

                    # Display results only for the current dataset
                    # and selected comparison.
                    results_match = (
                        st.session_state.get("deseq2_run_dataset")
                        == dataset_info.get("filename")
                        and st.session_state.get("deseq2_run_groups")
                        == (group_a, group_b)
                        and st.session_state.get("deseq2_run_fingerprint")
                        == st.session_state.get("uploaded_matrix_fingerprint")
                        and "deseq2_results" in st.session_state
                    )

                    if (
                        results_match
                        and "deseq2_results" in st.session_state
                    ):
                        st.markdown("### Differential expression results")

                        results = st.session_state["deseq2_results"]

                        st.write(
                            f"Genes analysed: {len(results):,}"
                        )

                        significant_count = int(
                            (
                                results["padj"] < 0.05
                            ).sum()
                        )

                        st.write(
                            f"Genes with FDR < 0.05: "
                            f"{significant_count:,}"
                        )

                        st.dataframe(
                            results.head(50),
                            use_container_width=True
                        )

                        st.download_button(
                            "Download full DESeq2 results",
                            data=results.to_csv(
                                index=False
                            ).encode("utf-8"),
                            file_name="DESeq2_results.csv",
                            mime="text/csv"
                        )

                        with st.expander("DESeq2 execution log"):
                            st.text(
                                st.session_state.get(
                                    "deseq2_run_log",
                                    "No execution log available."
                                )
                            )



        st.markdown("### Analysis status")

        st.write("- Uploaded expression matrix: Available")
        st.write("- Feature identifiers: Available")

        if (
            st.session_state.get("metadata_validation_passed", False)
            and "uploaded_group_counts" in st.session_state
        ):
            st.markdown("**Sample group labels supplied in metadata**")

            group_counts = st.session_state["uploaded_group_counts"]

            for group_name, count in group_counts.items():
                st.write(f"{group_name}: {count} samples")

        # Check whether DESeq2 results belong to the current dataset.
        current_results_match = (
        st.session_state.get("deseq2_run_dataset")
        == dataset_info.get("filename")
        and st.session_state.get("deseq2_run_fingerprint")
        == st.session_state.get("uploaded_matrix_fingerprint")
        and "deseq2_results" in st.session_state
     )

        if current_results_match and "deseq2_results" in st.session_state:

            results = st.session_state["deseq2_results"]

            significant_count = int(
                results["padj"].lt(0.05).sum()
            )

            st.success("Differential expression analysis completed.")

            if st.session_state.get("deseq2_run_is_synthetic", False):
                st.warning(
                    "SYNTHETIC SOFTWARE TEST ONLY. "
                    "These results are not biological evidence "
                    "and must not be interpreted as TNBC findings."
                )

            st.write(f"- Genes analysed: {len(results):,}")
            st.write(f"- Genes with FDR < 0.05: {significant_count:,}")
            st.write("- Adjusted p-values (FDR): Available")
            st.write("- Effect sizes: Available")

        else:

            st.info(
                "Group labels are available for downstream analysis. "
                "Differential expression has not yet been performed."
            )

            st.write("- Differential expression results: Not available")
            st.write("- Adjusted p-values (FDR): Not available")
            st.write("- Effect sizes: Not available")

    else:

        st.info(
            "Upload an expression dataset in the "
            "01 Dataset Provenance tab to begin candidate signal assessment."
        )

        st.caption(
            "Candidate signals are research hypotheses, not confirmed "
            "diagnostic or therapeutic biomarkers."
        )


# --------------------------------------------------
# TAB 4 - INDEPENDENT VALIDATION
# --------------------------------------------------

with tab4:

    st.subheader("04 | Independent Validation")

    st.write(
        "Assess whether candidate signals can be reproduced "
        "in a separate, independent patient cohort."
    )

    if "uploaded_matrix" in st.session_state:

        dataset_info = st.session_state["uploaded_dataset_info"]
        qc = st.session_state["uploaded_qc"]

        st.markdown("### Primary dataset")

        st.write(
            f"**Dataset:** {qc['filename']}"
        )

        st.write(
            f"**Accession:** "
            f"{dataset_info.get('accession') or 'Not provided'}"
        )

        st.write(
            f"**Samples:** {qc['samples']:,}"
        )

        st.divider()

        st.markdown("### Independent validation status")

        st.warning(
            "No independent validation dataset has been uploaded. "
            "The current primary dataset cannot independently validate "
            "its own candidate signals."
        )

        st.write("**Independent dataset:** Not available")
        st.write("**Validation analysis:** Not performed")
        st.write("**Replication status:** Not established")
        st.write("**Validation p-values:** Not available")
        st.write("**Validation effect sizes:** Not available")

        st.markdown("### Requirements for independent validation")

        st.write(
            "Independent validation requires a separate cohort with "
            "appropriate sample annotations and comparable measurements."
        )

        st.write(
            "- Independent expression dataset"
        )

        st.write(
            "- Compatible gene identifiers and expression measurements"
        )

        st.write(
            "- Relevant biological group or phenotype information"
        )

        st.write(
            "- Predefined statistical validation method"
        )

        st.info(
            "Validation will remain unavailable until an independent "
            "dataset has been uploaded and appropriately analyzed."
        )

    else:

        st.info(
            "Upload a primary expression dataset in "
            "01 Dataset Provenance before starting the validation workflow."
        )

    st.caption(
        "Replication must be supported by independent cohort evidence. "
        "A second measurement or reanalysis of the same cohort is not "
        "independent validation."
    )


# --------------------------------------------------
# TAB 5 - EVIDENCE REPORT
# --------------------------------------------------

with tab5:

    st.subheader("05 | Evidence Report")

    st.write(
        "Research report presenting the GSE31519 historical reference findings or results from an uploaded dataset, depending on the selected analysis."
    )

    if "uploaded_matrix" in st.session_state:

        qc = st.session_state["uploaded_qc"]
        dataset_info = st.session_state["uploaded_dataset_info"]
        warnings = st.session_state["uploaded_warnings"]

        matrix = st.session_state["uploaded_matrix"]

        # --------------------------------------------------
        # 1. DATASET OVERVIEW
        # --------------------------------------------------

        st.markdown("### 1. Dataset overview")

        st.write(f"**Project:** {project_name}")
        st.write(f"**File:** {qc['filename']}")
        st.write(
            f"**Source:** {dataset_info.get('source') or 'Not provided'}"
        )
        st.write(
            f"**Accession:** "
            f"{dataset_info.get('accession') or 'Not provided'}"
        )
        st.write(
            f"**Organism:** {dataset_info.get('organism', 'Not specified')}"
        )
        st.write(
            f"**Expression type:** "
            f"{dataset_info.get('expression_type', 'Not specified')}"
        )
        st.write(
            f"**Normalization:** "
            f"{dataset_info.get('normalization', 'Not specified')}"
        )

        col1, col2, col3 = st.columns(3)

        col1.metric("Features / genes", f"{qc['features']:,}")
        col2.metric("Samples", f"{qc['samples']:,}")
        col3.metric(
            "Numeric expression values",
            f"{qc['numeric_cells']:,}"
        )

        # --------------------------------------------------
        # 2. DATA QUALITY
        # --------------------------------------------------

        st.markdown("### 2. Data quality results")

        total_cells = qc["total_expression_cells"]

        if total_cells > 0:
            missing_percentage = (
                qc["missing_values"] / total_cells
            ) * 100
        else:
            missing_percentage = 0.0

        st.write(
            f"- Missing or non-numeric cells: "
            f"{qc['missing_values']:,}"
        )

        st.write(
            f"- Invalid numeric values: "
            f"{qc['invalid_numeric_values']:,}"
        )

        st.write(
            f"- Duplicate feature identifiers: "
            f"{qc['duplicate_feature_ids']:,}"
        )

        st.write(
            f"- Duplicate sample identifiers: "
            f"{qc['duplicate_sample_ids']:,}"
        )

        st.write(
            f"- Missing or non-numeric percentage: "
            f"{missing_percentage:.4f}%"
        )

        if warnings:
            st.markdown("**Quality observations:**")

            for warning in warnings:
                st.warning(warning)

        else:
            st.success(
                "No missing values, invalid numeric values, "
                "or duplicate identifiers were detected."
            )

        # --------------------------------------------------
        # 3. CANDIDATE SIGNALS
        # --------------------------------------------------

        st.markdown("### 3. Candidate signal analysis")

        st.write(
            "- Expression matrix: Available"
        )

        st.write(
            "- Feature identifiers: Available"
        )

        st.write(f"- {group_status}")

              # Check whether DESeq2 results belong to this dataset
        # and the selected comparison.
        results_match = (
        st.session_state.get("deseq2_run_dataset")
        == dataset_info.get("filename")
        and st.session_state.get("deseq2_run_fingerprint")
        == st.session_state.get("uploaded_matrix_fingerprint")
        and "deseq2_results" in st.session_state
       )

        if results_match:
            results = st.session_state["deseq2_results"]

            if st.session_state.get("deseq2_run_is_synthetic", False):
                st.write(
                    "- Differential expression analysis: "
                    "Completed (SYNTHETIC SOFTWARE TEST ONLY)"
                )
            else:
                st.write(
                    "- Differential expression analysis: Completed"
                )

            st.write("- Adjusted p-values (FDR): Available")
            st.write("- Effect sizes: Available")

        else:
            st.write(
                "- Differential expression analysis: Not performed"
            )
            st.write("- Adjusted p-values (FDR): Not available")
            st.write("- Effect sizes: Not available")
        # --------------------------------------------------
        # 4. INDEPENDENT VALIDATION
        # --------------------------------------------------

        st.markdown("### 4. Independent validation")

        st.write(
            f"- Independent validation dataset: {'Uploaded' if 'validation_dataset' in st.session_state else 'Not uploaded'}"
        )

        st.write(
            "- Validation analysis: Not performed"
        )

        st.write(
            "- Replication status: Not established"
        )

        # --------------------------------------------------
        # 5. LIMITATIONS
        # --------------------------------------------------

        st.markdown("### 5. Research limitations")

        limitations = [
            "The uploaded dataset has not undergone a complete "
            "biological quality-control assessment.",

            "Expression data type and normalization information "
            "may be incomplete or unspecified.",

            group_limitation,

        (
            "Differential expression results are from a synthetic "
            "software integration test and are not biological evidence."
        if results_match
            and st.session_state.get("deseq2_run_is_synthetic", False)
        else
           "Differential expression analysis has not been performed."
        if not results_match
        else
           "Differential expression analysis has been performed; "
           "biological interpretation and independent validation "
           "remain necessary."
       ),

            "Batch effects, biological sample balance and technical "
            "replicates have not been assessed.",

            "Independent cohort validation has not been performed.",

            "No diagnostic, prognostic or therapeutic biomarker "
            "validity has been established."
        ]

        for item in limitations:
            st.write(f"- {item}")

        # --------------------------------------------------
        # 6. NEXT RESEARCH STEPS
        # --------------------------------------------------

        st.markdown("### 6. Recommended next research steps")

        next_steps = [
            "Confirm the dataset source, accession and experimental design.",
            "Specify the expression measurement type and normalization method.",
            metadata_next_step,
            "Assess sample quality, biological groups and potential batch effects.",
            "Select an appropriate statistical analysis pipeline.",
           (
    "Repeat the analysis with an appropriately sourced "
    "biological dataset; synthetic test results are not "
    "biological evidence."
    if results_match
    and st.session_state.get("deseq2_run_is_synthetic", False)
    else
    "Review differential expression results and validate "
    "candidate findings in an independent cohort."
    if results_match
    else
    "Perform differential expression analysis when the "
    "required metadata and input conditions are satisfied."
),
            "Obtain an independent cohort for external validation."
        ]

        for index, step in enumerate(next_steps, start=1):
            st.write(f"{index}. {step}")

        # --------------------------------------------------
        # 7. REPORT DOWNLOAD
        # --------------------------------------------------

        st.divider()

        st.markdown("### 7. Download research report")

        report = f"""
# {project_name}

## Dataset overview

- Filename: {qc['filename']}
- Source: {dataset_info.get('source') or 'Not provided'}
- Accession: {dataset_info.get('accession') or 'Not provided'}
- Organism: {dataset_info.get('organism', 'Not specified')}
- Expression type: {dataset_info.get('expression_type', 'Not specified')}
- Normalization: {dataset_info.get('normalization', 'Not specified')}
- Matrix orientation: {qc['orientation']}
- Features / genes: {qc['features']}
- Samples: {qc['samples']}
- Numeric expression values: {qc['numeric_cells']}

## Data quality results

- Missing or non-numeric cells: {qc['missing_values']}
- Invalid numeric values: {qc['invalid_numeric_values']}
- Missing or non-numeric percentage: {missing_percentage:.4f}%
- Duplicate feature identifiers: {qc['duplicate_feature_ids']}
- Duplicate sample identifiers: {qc['duplicate_sample_ids']}

## Quality observations

{chr(10).join('- ' + item for item in warnings) if warnings else '- No missing values, invalid numeric values or duplicate identifiers detected.'}

## Candidate signal analysis

- Differential expression analysis: {
    'Completed (SYNTHETIC SOFTWARE TEST ONLY)'
    if results_match and st.session_state.get("deseq2_run_is_synthetic", False)
    else 'Completed'
    if results_match
    else 'Not performed'
}
- {group_status}
- Adjusted p-values (FDR): {'Available' if results_match else 'Not available'}
- Effect sizes: {'Available' if results_match else 'Not available'}

## Independent validation

- Independent validation dataset: Not uploaded
- Validation analysis: Not performed
- Replication status: Not established

## Research limitations

{chr(10).join('- ' + item for item in limitations)}

## Recommended next research steps

{chr(10).join(f'{i}. {item}' for i, item in enumerate(next_steps, start=1))}

## Scientific interpretation

This report describes file-level data integrity checks.
It does not establish biological significance, differential
expression, biomarker validity or clinical utility.

GSE31519 reference findings are not included as results
for this uploaded dataset.

---
Generated on: {date.today()}

Research prototype only. Not for clinical decision-making.
"""

        st.download_button(
            label="Download Evidence Report",
            data=report,
            file_name="TNBC_uploaded_dataset_evidence_report.md",
            mime="text/markdown"
        )


    else:

        st.info(
            "No uploaded dataset is currently selected. "
            "Displaying the original GSE31519 reference report."
        )

        # --------------------------------------------------
        # GSE31519 REFERENCE REPORT
        # --------------------------------------------------

        st.markdown("### 1. Reference dataset overview")

        quality = calculate_data_quality()

        st.write(f"**Project:** {project_name}")
        st.write(f"**Reference accession:** GSE31519")
        st.write("**Organism:** Homo sapiens")
        st.write("**Platform:** Affymetrix microarray")

        col1, col2, col3 = st.columns(3)

        col1.metric(
            "Metadata samples",
            f"{quality['samples']:,}"
        )

        col2.metric(
            "Expression probes",
            f"{quality['probes']:,}"
        )

        col3.metric(
            "Missing expression",
            f"{quality['missing_percentage']:.5f}%"
        )

        # --------------------------------------------------
        # VERIFIED REFERENCE FINDINGS
        # --------------------------------------------------

        st.markdown("### 2. Verified reference findings")

        verified_findings = [
            "All 579 metadata sample names match the expression matrix.",
            "No duplicate expression sample identities were detected.",
            "The expression matrix contains 22,283 probes.",
            "Overall missingness is approximately 0.00816%.",
            "No non-numeric expression values were detected.",
            "Expression distributions and platform differences were investigated.",
            "PCA and sample correlation analyses were performed.",
            "Potential expression outliers were identified for further review.",
            "Cohort-specific expression differences require further investigation."
        ]

        for finding in verified_findings:
            st.write(f"- {finding}")

        # --------------------------------------------------
        # TNBC_119 EXPLORATORY INVESTIGATION
        # --------------------------------------------------

        st.markdown("### 3. TNBC_119 investigation")

        tnbc119_finding = (
            "TNBC_119 showed an unusual expression profile within cohort 9. "
            "Its mean expression was lower than that of the other cohort 9 "
            "samples, and its expression profile differed across multiple probes."
        )

        st.write(tnbc119_finding)

        tnbc119_annotation = (
            "Exploratory probe annotation identified differences involving "
            "GRIA2, REG1A, DLK1, COL2A1, HMMR, MMP7 and CD24."
        )

        st.write(tnbc119_annotation)

        st.warning(
            "TNBC_119 findings are exploratory and do not establish "
            "biomarker validity or clinical significance."
        )

        # --------------------------------------------------
        # LIMITATIONS
        # --------------------------------------------------

        st.markdown("### 4. Research limitations")

        limitations = (
            "The dataset combines multiple cohorts and array platforms. "
            "Cohort and technical effects may be confounded. "
            "Potential outliers require further review. "
            "Independent validation has not yet been completed. "
            "No clinical biomarker performance has been established."
        )

        st.write(limitations)

        # --------------------------------------------------
        # NEXT RESEARCH STEPS
        # --------------------------------------------------

        st.markdown("### 5. Recommended next research steps")

        next_steps = [
            "Investigate cohort-specific expression differences.",
            "Evaluate potential batch effects.",
            "Complete exploratory candidate-gene analysis.",
            "Obtain independent validation datasets.",
            "Evaluate candidate biomarkers using appropriate statistical methods."
        ]

        for index, step in enumerate(next_steps, start=1):
            st.write(f"{index}. {step}")

        # --------------------------------------------------
        # DOWNLOAD REFERENCE REPORT
        # --------------------------------------------------

        st.divider()

        st.markdown("### 6. Download GSE31519 reference report")

        reference_report = f"""
# {project_name}

## GSE31519 Reference Dataset

- Accession: GSE31519
- Organism: Homo sapiens
- Platform: Affymetrix microarray
- Metadata samples: {quality['samples']}
- Expression probes: {quality['probes']}
- Missing expression values: {quality['missing_values']}
- Missing expression percentage: {quality['missing_percentage']:.5f}%

## Verified reference findings

{chr(10).join('- ' + item for item in verified_findings)}

## TNBC_119 exploratory investigation

{tnbc119_finding}

{tnbc119_annotation}

These findings are exploratory and require further investigation.

## Research limitations

{limitations}

## Recommended next research steps

{chr(10).join(f'{i}. {step}' for i, step in enumerate(next_steps, start=1))}

---
Generated on: {date.today()}

GSE31519 reference research report.
Research prototype only. Not for clinical decision-making.
"""

        st.download_button(
            label="Download GSE31519 Reference Report",
            data=reference_report,
            file_name="GSE31519_reference_evidence_report.md",
            mime="text/markdown"
        )
