#!/usr/bin/env python3

import argparse
import gzip
import json
from pathlib import Path
from typing import Dict, Mapping

RETAINED_INFO_FIELDS = (
    "VARIANTID",
    "ALLELEID",
    "CLNREVSTAT",
    "CLNSIG",
    "CLNVC",
    "MC",
)
MAPPED_INFO_FIELDS = ("CLNREVSTAT", "CLNSIG", "CLNVC", "MC")

def load_number_submitters(path: Path) -> Dict[str, str]:
    submitters: Dict[str, str] = {}
    with path.open("r", encoding="utf-8") as source:
        for line in source:
            if not line.strip():
                continue

            columns = line.rstrip("\n").split("\t")
            if len(columns) < 12:
                continue

            variation_id = columns[-1].strip()
            number_submitters = columns[9].strip()
            if variation_id and variation_id != "VariationID":
                submitters[variation_id] = number_submitters
    return submitters


def load_asset_tables(asset_dir: Path) -> Dict[str, Mapping[str, object]]:
    tables: Dict[str, Mapping[str, object]] = {}
    for field in RETAINED_INFO_FIELDS:
        asset_path = asset_dir / f"{field}.json"
        if not asset_path.is_file():
            continue

        with asset_path.open("r", encoding="utf-8") as source:
            tables[field] = json.load(source)
    return tables


def remap_component(field: str, component: str, mapping: Mapping[str, object]) -> str:
    candidates = [component]
    if field == "CLNREVSTAT":
        candidates.append(component.replace("_", " "))

    for candidate in candidates:
        if candidate in mapping:
            return str(mapping[candidate])
    return component


def remap_value(field: str, value: str, mapping: Mapping[str, object]) -> str:
    if value in mapping:
        return str(mapping[value])

    if field == "CLNREVSTAT":
        normalized = value.replace("_", " ")
        if normalized in mapping:
            return str(mapping[normalized])

    separators = ("|", ",")
    for separator in separators:
        if separator in value:
            parts = value.split(separator)
            return separator.join(
                remap_component(field, part, mapping) for part in parts
            )

    if field == "MC":
        parts = value.split("|")
        remapped = []
        for part in parts:
            if "|" in part:
                remapped.append(part)
                continue

            prefix, separator, consequence = part.partition(":")
            if separator and ":" not in consequence:
                remapped_part = remap_component(field, consequence, mapping)
                remapped.append(f"{prefix}:{remapped_part}")
            else:
                remapped.append(remap_component(field, part, mapping))
        return "|".join(remapped)

    return remap_component(field, value, mapping)


def remap_mc_value(value: str, mapping: Mapping[str, object]) -> str:
    remapped = []
    for part in value.split("|"):
        if ":" not in part:
            remapped.append(remap_component("MC", part, mapping))
    return "|".join(remapped)


def parse_info(info: str) -> Dict[str, str]:
    result: Dict[str, str] = {}
    if not info or info == ".":
        return result

    for entry in info.split(";"):
        key, separator, value = entry.partition("=")
        if separator:
            result[key] = value
        else:
            result[key] = ""
    return result


def serialize_info(fields: Dict[str, str]) -> str:
    return ";".join(
        f"{field}={fields[field]}" for field in RETAINED_INFO_FIELDS if field in fields
    ) or "."


def prefix_chr(chromosome: str) -> str:
    if chromosome.lower().startswith("chr"):
        return chromosome
    return f"chr{chromosome}"


def update_info_header(header_line: str, field: str) -> str:
    newline = "\n" if header_line.endswith("\n") else ""
    header_line = header_line.rstrip("\n")
    prefix = f"##INFO=<ID={field},"
    if not header_line.startswith(prefix):
        return header_line

    description_marker = "Description="
    if description_marker not in header_line:
        return header_line

    start = header_line.index(description_marker)
    return (
        header_line[:start]
        + f'Description="Remapped {field} value using assets/{field}.json">'
        + newline
    )


def process_vcf(
    input_path: Path,
    output_path: Path,
    tables: Mapping[str, Mapping[str, object]],
) -> None:
    opener = gzip.open if input_path.suffix == ".gz" else open
    with opener(input_path, "rt", encoding="utf-8") as source, output_path.open(
        "w", encoding="utf-8"
    ) as destination:
        for line in source:
            if line.startswith("##INFO=<"):
                field = next(
                    (
                        retained
                        for retained in RETAINED_INFO_FIELDS
                        if line.startswith(f"##INFO=<ID={retained},")
                    ),
                    None,
                )
                if field is not None:
                    if field in MAPPED_INFO_FIELDS:
                        destination.write(update_info_header(line, field))
                    else:
                        destination.write(line)
                continue

            if line.startswith("#"):
                if line.startswith("#CHROM"):
                    destination.write(
                        '##INFO=<ID=VARIANTID,Number=1,Type=String,'
                        'Description="ClinVar variant ID copied from the VCF ID column">\n'
                    )
                destination.write(line)
                continue

            if not line.strip():
                destination.write(line)
                continue

            columns = line.rstrip("\n").split("\t")
            if len(columns) < 8:
                raise ValueError(
                    f"Malformed VCF record: expected at least 8 columns, got {len(columns)}"
                )

            columns[0] = prefix_chr(columns[0])
            info = parse_info(columns[7])
            retained_info: Dict[str, str] = {}
            if columns[2] != ".":
                retained_info["VARIANTID"] = columns[2]

            for field in RETAINED_INFO_FIELDS:
                if field not in info:
                    continue

                if field == "MC":
                    retained_info[field] = remap_mc_value(
                        info[field], tables.get(field, {})
                    )
                else:
                    retained_info[field] = remap_value(
                        field, info[field], tables.get(field, {})
                    )

            columns[7] = serialize_info(retained_info)
            destination.write("\t".join(columns) + "\n")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Remap selected ClinVar INFO fields and write an uncompressed VCF."
    )
    parser.add_argument(
        "--summary",
        type=Path,
        default=Path("variant_summary.txt"),
        help="Headerless variant_summary.txt file",
    )
    parser.add_argument(
        "--assets",
        type=Path,
        default=Path("assets"),
        help="Directory containing JSON lookup tables",
    )
    parser.add_argument(
        "--input",
        type=Path,
        default=Path("clinvar.vcf.gz"),
        help="Input gzip VCF",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("clinvar.vcf"),
        help="Output uncompressed VCF",
    )
    args = parser.parse_args()

    number_submitters = load_number_submitters(args.summary)
    tables = load_asset_tables(args.assets)
    process_vcf(args.input, args.output, tables)

    print(
        f"Loaded {len(number_submitters)} VariationID entries and "
        f"{len(tables)} JSON lookup tables."
    )
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()
