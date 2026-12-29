"""Map CytoHubba CSV `Name` column (9606.ENSP...) to HGNC symbol in place.

Uses the exact STRING Cytoscape node mapping from ../MCODE_Result/*.csv
(`name` -> `display name`, falling back to `query term`).
Preserves the CytoHubba title line (line 1) and saves back to the same CSV.
Idempotent: rows already mapped to HGNC symbols are left unchanged.
"""

import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
MCODE_DIR = HERE.parent / "MCODE_Result"


def build_ensp_to_hgnc(mcode_dir: Path) -> dict[str, str]:
    mapping: dict[str, str] = {}
    if not mcode_dir.exists():
        raise FileNotFoundError(f"MCODE_Result folder not found: {mcode_dir}")

    for csv_path in sorted(mcode_dir.glob("*.csv")):
        with csv_path.open("r", encoding="utf-8-sig", newline="") as f:
            reader = csv.DictReader(f)
            for row in reader:
                ensp = (row.get("name") or "").strip()
                if not ensp:
                    continue
                hgnc = (row.get("display name") or "").strip() or (row.get("query term") or "").strip()
                if hgnc:
                    mapping[ensp] = hgnc
                    # Also index bare ENSP ID without species prefix (e.g. ENSP00000...)
                    if "." in ensp:
                        mapping[ensp.split(".", 1)[1]] = hgnc
    return mapping


def map_cytohubba_csv(csv_path: Path, mapping: dict[str, str]) -> tuple[int, int, int, list[str]]:
    with csv_path.open("r", encoding="utf-8-sig", newline="") as f:
        lines = f.read().splitlines()

    if not lines:
        return 0, 0, 0, []

    # CytoHubba exports put a banner line before the "Rank,Name,Score" header
    header_idx = None
    for i in range(min(5, len(lines))):
        if lines[i].strip().startswith("Rank,Name"):
            header_idx = i
            break
    if header_idx is None:
        return 0, 0, 0, []

    preamble = lines[:header_idx]
    reader = csv.DictReader(lines[header_idx:])
    fieldnames = reader.fieldnames or []
    if "Name" not in fieldnames:
        return 0, 0, 0, []

    rows = []
    mapped = 0
    already_hgnc = 0
    unmapped_ids: list[str] = []

    for row in reader:
        raw_name = (row.get("Name") or "").strip()
        if "ENSP" in raw_name:
            hgnc = mapping.get(raw_name)
            if not hgnc and "." in raw_name:
                hgnc = mapping.get(raw_name.split(".", 1)[1])
            if hgnc:
                row["Name"] = hgnc
                mapped += 1
            else:
                unmapped_ids.append(raw_name)
        else:
            already_hgnc += 1
        rows.append(row)

    with csv_path.open("w", encoding="utf-8", newline="") as f:
        for line in preamble:
            f.write(line + "\n")
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    return mapped, already_hgnc, len(unmapped_ids), unmapped_ids


def main() -> None:
    mapping = build_ensp_to_hgnc(MCODE_DIR)
    print(f"Folder: {HERE}")
    print(f"Loaded {len(mapping)} ENSP mapping keys from {MCODE_DIR}")

    total_files = 0
    total_mapped = 0
    total_already = 0
    total_unmapped = 0

    for csv_path in sorted(HERE.glob("*.csv")):
        mapped, already, unmapped, unmapped_ids = map_cytohubba_csv(csv_path, mapping)
        if mapped == 0 and already == 0 and unmapped == 0:
            print(f"  [SKIP] {csv_path.name} (no Rank,Name header)")
            continue
        total_files += 1
        total_mapped += mapped
        total_already += already
        total_unmapped += unmapped
        extra = f" | UNMAPPED SAMPLE: {unmapped_ids[:5]}" if unmapped_ids else ""
        print(f"  [OK] {csv_path.name}: mapped={mapped}, already_hgnc={already}, unmapped={unmapped}{extra}")

    print(
        f"\nSummary: files={total_files}, mapped={total_mapped}, "
        f"already_hgnc={total_already}, unmapped={total_unmapped}"
    )


if __name__ == "__main__":
    main()
