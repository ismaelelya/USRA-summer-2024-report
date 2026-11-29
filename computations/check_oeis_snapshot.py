"""Recheck the report's three sequence formulas against the archived OEIS terms."""
import json
from math import comb
from pathlib import Path

from audit import bounded_count, partitions


def main():
    directory = Path(__file__).resolve().parent
    entries = json.loads((directory / "inputs/oeis_verification.json").read_text())
    rows = {}
    for name, entry in entries.items():
        count = 0
        for record in entry["verified_terms"]:
            n = record["n"]
            if name == "A336106":
                index = n
                expected = sum(1 for _ in partitions(n, cap=(n + 1) // 2))
            elif name == "A069981":
                index = n + 3
                expected = bounded_count(n, 3)
            elif name == "A069982":
                index = n + 4
                expected = bounded_count(n, 4)
                if n % 2 == 0:
                    expected += 4 * comb(n // 2 + 1, 2)
            else:
                raise ValueError(f"Unexpected entry {name}")
            assert (index, expected) == (record["oeis_index"], record["oeis_term"])
            count += 1
        rows[name] = {
            "source": entry["url"],
            "snapshot_date": entry["checked_date"],
            "term_comparisons": count,
        }
    target = directory / "results/oeis_snapshot_check.json"
    with target.open("x") as file:
        json.dump(rows, file, indent=2)
        file.write("\n")
    print(f"PASS: {sum(row['term_comparisons'] for row in rows.values())} archived OEIS terms.")


if __name__ == "__main__":
    main()
