"""Rebuild the workbooks and figures, then verify the publication inventory."""

import os
from pathlib import Path
import subprocess
import sys
import xml.etree.ElementTree as ET
import openpyxl
from PIL import Image

ROOT = Path(__file__).resolve().parent
SCRIPTS = ROOT / "scripts"
OUT = ROOT / "outputs"


def verify():
    def book(filename):
        return openpyxl.load_workbook(OUT / filename, read_only=True, data_only=True)

    main = book("supplementary_tables.xlsx")
    expected = ["README"] + [f"Table S{i}" for i in range(1, 16) if i != 5] + ["Data file S1"]
    assert main.sheetnames == expected
    assert main["Data file S1"].max_row == 30928
    assert len(book("Table_S5_lipid_chemistry.xlsx").sheetnames) == 12
    assert book("Table_S16_notation.xlsx").sheetnames == ["Table S16"]
    inv = book("inventory.xlsx")
    assert list(inv["Table 1"].values)[-1][1:] == (16, 164, 161, 93, 6, 15464, 21.6)
    assert list(inv["Feature sets"].values)[1:] == [
        ("POS", 48722, 35050, 44640, 15464),
        ("NEG", 29026, 22811, 27214, 15462),
    ]
    for name in [f"Fig{i}" for i in range(1, 9)] + [f"FigS{i}" for i in range(1, 11)]:
        path = OUT / "figures" / name
        xml = ET.parse(path.with_suffix(".svg"))
        for e in xml.iter():
            assert not e.tag.endswith("script")
            for k, v in e.attrib.items():
                if k.endswith("href"):
                    assert v.startswith(("#", "data:"))
        with Image.open(path.with_suffix(".png")) as im:
            im.verify()
    print("Inventory, supplementary workbooks and 18 figure pairs verified.")


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Run without Python optimisation so that assertions are enabled.")
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    for args in (
        [str(SCRIPTS / "analysis.py"), "--check"],
        [str(SCRIPTS / "inventory.py")],
        [str(SCRIPTS / "notation.py")],
        [str(SCRIPTS / "plots.py")],
    ):
        subprocess.run([sys.executable, *args], cwd=ROOT, env=env, check=True)
    verify()
