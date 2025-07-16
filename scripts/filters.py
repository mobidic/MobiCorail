#!/usr/bin/env python3

import os
import sys
import argparse
from openpyxl import load_workbook

def filter_openpyxl_recursive(achab_dir, min_af, max_af):
    print("\n=== Filtering to catch mosaics ===")
    found = False
    for root, dirs, files in os.walk(achab_dir):
        for file in files:
            if file.endswith("newHope.xlsx"):
                found = True
                input_file = os.path.join(root, file)
                output_file = os.path.join(root, file.replace(".xlsx", "_filtered.xlsx"))

                try:
                    wb = load_workbook(input_file)
                    ws = wb.active
                    headers = [cell.value for cell in ws[1]]

                    if "Case AB" not in headers or "FILTER" not in headers or "Case Depth" not in headers:
                        print(f"[WARN] Required column not found in {file}, skipping.")
                        continue

                    caseab_col = headers.index("Case AB") + 1
                    filter_col = headers.index("FILTER") + 1
                    casedepth_col = headers.index("Case Depth") + 1
                    rows_to_delete = []

                    for row_idx in range(2, ws.max_row + 1):
                        caseab_val = ws.cell(row=row_idx, column=caseab_col).value
                        filter_val = ws.cell(row=row_idx, column=filter_col).value
                        casedepth_val = ws.cell(row=row_idx, column=casedepth_col).value
                        try:
                            if (
                                caseab_val is None
                                or not (min_af <= float(caseab_val) <= max_af)
                                or (filter_val is not None and "weak_evidence" in str(filter_val))
                                or (casedepth_val is not None and int(casedepth_val) < 100)
                            ):
                                rows_to_delete.append(row_idx)
                        except Exception:
                            rows_to_delete.append(row_idx)

                    for row_idx in reversed(rows_to_delete):
                        ws.delete_rows(row_idx)

                    wb.save(output_file)
                    print(f"✔ Filtered Excel written (formats preserved): {output_file}")

                except Exception as e:
                    print(f"[ERROR] Failed to process {file}: {e}")
    if not found:
        print(f"[ERROR] No '*newHope.xlsx' file found anywhere under: {achab_dir}")
    print("=== Filtering completed ===")

def parse_allelic_balance(value):
    try:
        min_ab, max_ab = map(float, value.split(','))
        return min_ab, max_ab
    except Exception:
        raise ValueError("Allelic balance must be two floats separated by a comma (e.g., 0.01,0.39)")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Filter newHope.xlsx files based on allelic balance and other criteria.")
    parser.add_argument("achab_dir", help="Directory containing newHope.xlsx files.")
    parser.add_argument("min_af", type=float, help="Minimum allelic balance.")
    parser.add_argument("max_af", type=float, help="Maximum allelic balance.")
    args = parser.parse_args()

    filter_openpyxl_recursive(args.achab_dir, args.min_af, args.max_af)