# ClinVar VCF Annotation & Enrichment

## Overview

ClinVar VCF files contain detailed variant annotations in the INFO column.
This project provides a Python script to simplify those annotations, map
selected values to broader categories, and write an uncompressed VCF containing
only a consistent subset of INFO fields.

## Key Features

- **VCF Information Extraction:** Retains `VARIANTID`, `ALLELEID`, `CLNREVSTAT`, `CLNSIG`, `CLNVC`, and `MC` while removing unrelated INFO fields.
- **Clinical Significance Normalisation:** Maps diverse ClinVar clinical significance descriptions into broader categories such as Pathogenic, VUS, and Benign.
- **Chromosome Prefixing:** Adds a `chr` prefix to CHROM values while preserving chromosomes that are already prefixed.
- **Review Status Standardisation:** Converts ClinVar review status descriptions into a numerical 0–4 scale based on the ClinVar review status framework.
- **Molecular Consequence Classification:** Maps molecular consequence names into broader categories such as Loss of Function, Splice Disrupting, Protein Altering, UTR, and Non-Coding. SO accession prefixes are omitted from `MC`.
- **Variant Summary Loading:** Loads `VariationID` and `NumberSubmitters` from the filtered, headerless `variant_summary.txt` into an in-memory dictionary.
- **Data Simplification:** Converts complex and heterogeneous ClinVar annotations into consistent fields suitable for downstream processing.
- **Pipeline Integration:** Produces an uncompressed `clinvar.vcf` suitable for clinical variant analysis, filtering, and prioritisation workflows.

## Data Sources

This project uses the following NCBI ClinVar resources:

1. **ClinVar VCF:** Provides genomic coordinates, alleles, clinical significance, review status, and molecular consequence annotations.
2. **ClinVar Variant Summary:** Provides supplementary variant-level information available in the `variant_summary.txt` dataset.

Official resources:
- [NCBI ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/)
- [ClinVar FTP Download](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/)
- [ClinVar Variant Summary](https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz)

## Usage

Run the processor from the repository root:

```bash
python3 process_clinvar.py
```

The default inputs and output are:

- `variant_summary.txt` for the in-memory `VariationID` / `NumberSubmitters` dictionary
- `assets/*.json` for JSON lookup tables
- `clinvar.vcf.gz` for the compressed ClinVar VCF
- `clinvar.vcf` for the uncompressed output VCF

Custom paths are supported:

```bash
python3 process_clinvar.py \
  --summary variant_summary.txt \
  --assets assets \
  --input clinvar.vcf.gz \
  --output clinvar.vcf
```

The script retains only `VARIANTID`, `ALLELEID`, `CLNREVSTAT`, `CLNSIG`,
`CLNVC`, and `MC` in the INFO column. `VARIANTID` is copied from the VCF `ID`
column. JSON mappings are applied to `CLNREVSTAT`, `CLNSIG`, `CLNVC`, and
`MC`; values absent from a mapping are preserved. `ALLELEID` is copied
unchanged. In `MC`, SO accession prefixes such as `SO:0001627` are removed,
leaving values such as `Non_Coding`.

The JSON lookup files are named after their VCF INFO field:

- `assets/CLNREVSTAT.json`
- `assets/CLNSIG.json`
- `assets/CLNVC.json`
- `assets/MC.json`

## Intended Use

The enriched ClinVar dataset is intended to support:

- Clinical whole-genome sequencing (WGS) analysis.
- Clinical whole-exome sequencing (WES) analysis.
- Candidate variant prioritisation.
- Clinical significance-based filtering.
- Review status and evidence-level filtering.
- Integration with automated variant interpretation workflows.
- Development of clinical variant databases and annotation systems.

## Disclaimer

This project simplifies and reorganises information available in ClinVar. It does not replace the original ClinVar annotations, clinical interpretation guidelines, or expert review.

Normalised classifications and molecular consequence groupings are intended to facilitate computational analysis and should not be interpreted as independent evidence of pathogenicity.

Always retain the original ClinVar annotations for traceability and clinical interpretation.