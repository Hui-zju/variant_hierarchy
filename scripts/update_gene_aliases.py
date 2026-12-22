from __future__ import annotations

import argparse
import csv
import json
import re
import tempfile
from collections import Counter, defaultdict
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_INPUT = PROJECT_ROOT / "data" / "hgnc_complete_set.txt"
DEFAULT_OUTPUT = PROJECT_ROOT / "src" / "variant_hierarchy" / "data" / "gene_aliases.tsv"


def read_hgnc_genes(input_path: Path) -> tuple[list[dict], dict]:
    genes = {}
    counts = Counter()
    with input_path.open("r", encoding="utf-8-sig", newline="") as source:
        reader = csv.DictReader(source, delimiter="\t")
        alias_fields = ("name", "alias_symbol", "alias_name", "prev_symbol", "prev_name")
        required_fields = {"hgnc_id", "symbol", "status", *alias_fields}
        if not required_fields.issubset(reader.fieldnames or []):
            raise ValueError("Input must be an HGNC complete-set TSV with symbol and alias columns")
        for record in reader:
            line_number = reader.line_num
            counts["total_records"] += 1
            if (record.get("status") or "").strip() != "Approved":
                counts["non_approved_records"] += 1
                continue
            counts["hgnc_records"] += 1
            hgnc_id = (record.get("hgnc_id") or "").strip().upper()
            if not re.fullmatch(r"HGNC:\d+", hgnc_id):
                raise ValueError(f"Line {line_number}: invalid HGNC ID {hgnc_id!r}")
            symbol = (record.get("symbol") or "").strip()
            if not symbol or any(character in symbol for character in "|\t\r\n"):
                raise ValueError(f"Line {line_number}: invalid symbol {symbol!r}")
            aliases = set()
            for field in alias_fields:
                for alias in (record.get(field) or "").split("|"):
                    alias = alias.strip()
                    if any(character in alias for character in "\t\r\n"):
                        raise ValueError(f"Line {line_number}: invalid alias {alias!r}")
                    if alias and alias.upper() != symbol.upper():
                        aliases.add(alias)
            gene = genes.setdefault(hgnc_id, {"symbol": symbol, "hgnc_id": hgnc_id, "aliases": set()})
            if gene["symbol"] != symbol:
                raise ValueError(f"Conflicting symbols for {hgnc_id}: {gene['symbol']!r}, {symbol!r}")
            gene["aliases"].update(aliases)

    if not genes:
        raise ValueError("No HGNC genes with symbols found; refusing to replace the alias table")
    symbol_to_id = {}
    alias_to_ids = defaultdict(set)
    for gene in genes.values():
        symbol_key = gene["symbol"].upper()
        previous_id = symbol_to_id.setdefault(symbol_key, gene["hgnc_id"])
        if previous_id != gene["hgnc_id"]:
            raise ValueError(f"Symbol {gene['symbol']!r} has multiple HGNC IDs")
        for alias in gene["aliases"]:
            alias_to_ids[alias.upper()].add(gene["hgnc_id"])
    records = sorted(genes.values(), key=lambda gene: (gene["symbol"].upper(), gene["symbol"]))
    stats = {
        "total_records": counts["total_records"],
        "hgnc_records": counts["hgnc_records"],
        "non_approved_records": counts["non_approved_records"],
        "genes": len(records),
        "genes_with_aliases": sum(bool(gene["aliases"]) for gene in records),
        "total_aliases": sum(len(gene["aliases"]) for gene in records),
        "unique_aliases_case_insensitive": len(alias_to_ids),
        "ambiguous_aliases_case_insensitive": sum(len(ids) > 1 for ids in alias_to_ids.values()),
    }
    return records, stats


def update_gene_aliases(input_path: Path, output_path: Path) -> dict:
    if output_path.resolve() == input_path.resolve():
        raise ValueError("The TSV output must differ from the HGNC input path")
    records, stats = read_hgnc_genes(input_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    temporary_path = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w", encoding="utf-8", newline="", dir=output_path.parent, delete=False
        ) as output:
            temporary_path = Path(output.name)
            writer = csv.writer(output, delimiter="\t", lineterminator="\n")
            writer.writerow(["symbol", "hgnc_id", "aliases"])
            for gene in records:
                aliases = sorted(gene["aliases"], key=lambda alias: (alias.upper(), alias))
                writer.writerow([gene["symbol"], gene["hgnc_id"], "|".join(aliases)])
        temporary_path.replace(output_path)
    finally:
        if temporary_path is not None:
            temporary_path.unlink(missing_ok=True)
    return stats


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Rebuild the gene alias table from Approved records in an HGNC complete-set TSV."
    )
    parser.add_argument("input", nargs="?", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    arguments = parser.parse_args()
    stats = update_gene_aliases(arguments.input, arguments.output)
    print(json.dumps({**stats, "input": str(arguments.input), "output": str(arguments.output)},
                     ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
