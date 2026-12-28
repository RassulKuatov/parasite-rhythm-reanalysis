"""12_tbrucei_overlap.py

Overlap between the lists of rhythmic genes published for bloodstream-form
Trypanosoma brucei under alternating temperature (32 and 37 degrees C, sheet "BSF CW",
cold-warm) and under constant temperature (37 degrees C, sheet "BSF WW", warm-warm).
This is the only part of the paper that uses the published lists instead of an
expression table, because the repository entry for this study (E-MTAB-4952) holds
metadata and the raw reads are deposited separately (ENA, ERP016547).

Input : data/41564_2017_BFnmicrobiol201732_MOESM9_ESM.xlsx, the supplementary table of
        rhythmic genes of Rijo-Ferreira et al. 2017, Nature Microbiology 2:17032
        (downloaded from the journal; sheets "BSF CW" and "BSF WW")
Output: printed report
"""
import pandas as pd

DATA_DIR = "../data"
FILE = f"{DATA_DIR}/41564_2017_BFnmicrobiol201732_MOESM9_ESM.xlsx"

xl = pd.ExcelFile(FILE)
print("sheets:", xl.sheet_names)
lists = {}
for sheet in ("BSF CW", "BSF WW"):
    t = pd.read_excel(FILE, sheet_name=sheet)
    lists[sheet] = set(t[t.columns[0]].astype(str))
    print(f"{sheet}: {len(lists[sheet])} genes")

a, b = lists["BSF CW"], lists["BSF WW"]
print(f"shared by both lists: {len(a & b)}")
print(f"union of both lists : {len(a | b)}")
