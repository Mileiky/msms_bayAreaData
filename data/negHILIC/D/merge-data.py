"""
merge-data.py
    Takes a folder containing denovo assignments, db-search assignments, and parent ion csv from SIRIUS and outputs a new file merging that
    data to the same directory.

Usage: python3 merge-data.py <directory>

Example: python3 merge-data.py /mlab/data/ericsu/Projects/ms-ms/pea/organized-raw-data/negHILIC/A
"""

import sys, traceback
import csv,json
import pathlib


def main(directory:str):
    base_dir = pathlib.Path(directory)
    denovo = base_dir / "denovo.csv"
    dbsearch = base_dir / "db-search.csv"
    parent = base_dir / "parent.csv"
    output_file = base_dir / "aggregate.json"

    final_dict = {}

    #creates dict of all parent ions in file
    with open(parent, "r") as parent_f:
        reader = csv.DictReader(parent_f)

        for row in reader:
            # Safely extract and cast the primary row attributes
            row_id = int(row["row ID"])
            mz_value = float(row["row m/z"])
            rt_value = float(row["row retention time"])

            # Gather all other sample/blank/QC columns under the 'peaks' key
            peaks_data = {}
            for col_name, col_value in row.items():
                if col_name not in ["row ID", "row m/z", "row retention time"]:
                    # Convert peak height to float (handling possible empty strings safely)
                    peaks_data[col_name] = (
                        float(col_value) if col_value != "" else 0.0
                    )

            # Construct the row dictionary entry
            final_dict[row_id] = {
                "m/z": mz_value,
                "retention time": rt_value,
                "peaks": peaks_data,
            }
    print(len(final_dict))

    #adds denovo assignments to final_dict
    with open(denovo, "r") as denovo_f:
        reader = csv.DictReader(denovo_f)
        counter = 0
        for row in reader:
            mapping_feature_id = int(row.get("mappingFeatureId"))

            if mapping_feature_id in final_dict:
                if "denovo" not in final_dict[mapping_feature_id]:
                    final_dict[mapping_feature_id]["denovo"] = []
                    counter += 1
                final_dict[mapping_feature_id]["denovo"].append(
                    row.get("InChI")
                )
        print(counter)

    # adds db-search assignments to final_dict
    with open(dbsearch, "r") as dbsearch_f:
        reader = csv.DictReader(dbsearch_f)
        counter = 0
        for row in reader:
            mapping_feature_id = int(row.get("mappingFeatureId"))

            if mapping_feature_id in final_dict:
                if "db-search" not in final_dict[mapping_feature_id]:
                    final_dict[mapping_feature_id]["db-search"] = []
                    counter += 1
                final_dict[mapping_feature_id]["db-search"].append(
                    row.get("InChI")
                )
        print(counter)

    final_list = []

    for row_id, ion_data in final_dict.items():
        denovo_list = ion_data.get("denovo", [])
        structure_list = ion_data.get("db-search", [])

        # Filter out parent ions that have NO annotations (neither denovo nor db-search)
        if not denovo_list and not structure_list:
            continue

        # Reformat into target structure
        formatted_entry = {
            "m/z": ion_data["m/z"],
            "rt": ion_data["retention time"],
            "denovo": denovo_list,  # Defaults to [] if absent
            "db-search": structure_list,  # Defaults to [] if absent
            "sample_intensities": ion_data["peaks"],
        }
        final_list.append(formatted_entry)
    print(f"Num parent ions in file: {len(final_list)}")

    with open(output_file, "w", encoding="utf-8") as output_f:
        json.dump(final_list, output_f, indent=4)


if __name__ == "__main__":
    try:
        script, directory = sys.argv
        main(directory)
    except Exception as exc:
        tb = traceback.extract_tb(exc.__traceback__)
        last_frame = tb[-1]
        file_name = last_frame.filename
        line_number = last_frame.lineno
        func_name = last_frame.name
        error_type = type(exc).__name__

        # Output detailed error statement
        print("\n" + "=" * 40, file=sys.stderr)
        print(" [ERROR ENCOUNTERED]", file=sys.stderr)
        print("=" * 40, file=sys.stderr)
        print(f" Exception Type : {error_type}", file=sys.stderr)
        print(f" Message        : {exc}", file=sys.stderr)
        print(f" Line Number    : {line_number}", file=sys.stderr)
        print(f" Function       : {func_name}()", file=sys.stderr)
        print(f" File           : {file_name}", file=sys.stderr)
        print("=" * 40 + "\n", file=sys.stderr)