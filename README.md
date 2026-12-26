# Collapse of a clamped rhombus

[13-page note](proof.pdf) · [Text](proof.md) · [Research record](log.md) · [Technical excerpts](trace.jsonl)

Do single concave caps, allowing any polygonal footprint and arbitrarily many hinges, approach the full plastic collapse load? The plate has diagonal ratio two, uniform load, all four edges clamped and equal unit principal moment limits. Our partial results for review are 61.06514 < K ≤ C < 61.34859 and a strict separation from the single-apex class. Equality of K and C remains open.

![Single apex and distributed hinges](hinges.png)

## Checking the bounds

From this directory with Python 3.12.3 (no packages needed for the first two commands):

```sh
python check.py moment.json.gz roof.json
python audit.py
python -m pip install python-flint==0.9.0
python cone.py
```

The checker uses integer arithmetic and fractions. The two lines it prints enclose the **individual certificates** in units of 10 to the power −10. Use the left value of the first line and the right value of the second for a bracket. The audit uses independent interval-on-line geometry and barycentric differentiation, with assertions enabled. The extra geometry tests are for generic positions. The signs in the last command should be +1 and −1; see §§9–11 for the single-apex proof.

- Static input: gzip-compressed JSON [degree, denominator, load numerator, rows]. Each row is [xx, xy, yy]. Ordering, scaling, parity and the relation of load numerator to pressure are in §3.
- Kinematic input: a nonempty list of distinct integer triples [c, a, b] as in §4. Plane heights can have a common positive scaling. This format tests symmetric caps only. A failed check does not imply that a pressure is impossible. The checker does not implement the quantified search of §§7–8.

## Optional floating-point experiments

```sh
python -m pip install numpy==2.5.5 scipy==1.18.1 clarabel==0.11.1 matplotlib==3.11.2
python figure.py
```

The figure script independently shoots for the optimal cone (about 61.589594). To repeat the much heavier exploratory search, use a **scratch copy** of the scripts and run `OPENBLAS_NUM_THREADS=1 python build.py search` and then `python check.py`. This writes new files with the certificate names. With cached local-field320.npy and local-double24.npy from that search, `python build.py` only converts the candidates. Different solver versions and tolerances can produce different or invalid candidates. Search scores are on **half** the scale used in the note. The proof uses the fixed rational files, not a solver status or an optimality tolerance.

To build the note with Pandoc and TeX Live:

```sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily=newtxtext
```

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions including supervision and computing resources. Original text and data [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); code [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
