"""Optional authentication of publisher workbook against the previously used author CSV."""

import hashlib
import urllib.request
import pandas as pd
import reference as R

URL = "https://raw.githubusercontent.com/Tessier-Lab-UMich/Emi_Pareto_Opt_ML/0ed9ea241ad154de86acce0bdc63586ce66d99fa/igg_binding.csv"


def main():
    path = R.ROOT / "data/makowski/source.xlsx"
    _, _, c = R.acquire(path)
    expected = __import__("json").load(open(R.ROOT / "results/second_eval_screen_checksums.json"))[
        "tessier_igg_binding.csv"
    ]
    dest = R.ROOT / "data/makowski/author_igg.csv"
    if not dest.exists():
        with urllib.request.urlopen(URL, timeout=60) as response:
            data = response.read()
        if hashlib.sha256(data).hexdigest() != expected:
            raise ValueError("Author CSV checksum mismatch")
        dest.write_bytes(data)
    if hashlib.sha256(dest.read_bytes()).hexdigest() != expected:
        raise ValueError("Author CSV checksum mismatch")
    a = pd.read_csv(dest)
    a["Sample"] = a.Sample.astype(str)
    cols = c.columns.tolist()
    pd.testing.assert_frame_equal(
        c.sort_values("VH Sequence")[cols].reset_index(drop=True),
        a.sort_values("VH Sequence")[cols].reset_index(drop=True),
        check_dtype=False,
        check_exact=True,
    )
    print(f"{len(c)} rows, {len(cols)} columns match; SHA-256 {expected}")


if __name__ == "__main__":
    main()
