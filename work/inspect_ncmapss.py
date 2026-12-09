import argparse
from pathlib import Path

import h5py


def inspect_file(path: Path) -> None:
    with h5py.File(path, "r") as data:
        for split in ("dev", "test"):
            print(f"\n{split}: {data[f'Y_{split}'].shape[0]:,} Zeilen")

            for field in ("A", "W", "X_s"):
                columns = [
                    name.decode("utf-8").strip()
                    for name in data[f"{field}_var"][:]
                ]
                print(f"\n{field}_{split}: {columns}")
                print(data[f"{field}_{split}"][:3])

            print(f"\nY_{split} (Remaining Useful Life):")
            print(data[f"Y_{split}"][:3, 0])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("file", type=Path, help="Pfad zur HDF5-Datei")
    args = parser.parse_args()
    inspect_file(args.file)