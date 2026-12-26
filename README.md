# PC-90951 · Collision timing in convex cavities

[Paper](submission/proof.pdf) · [Source](submission/proof.md) · [Work log](log.md) · [Reference output](check_output.txt)

At one-quarter specular reflection the least excess at Hausdorff distance $s$ from a unit ball, after volume and centroid normalization, is asymptotic to $(27/64)s^2/\log(1/s)$. The result applies uniformly over admissible shapes. The paper also identifies the exact local threshold as the reflection fraction varies and proves a positive gap for diameter at least 45 mean chord lengths. The general global inequality in the remaining shape range is open here.

## Checks

Run with Python assertions enabled. The reference environment used Python 3.12.3 and mpmath 1.3.0.

~~~sh
python3 -I submission/check.py
python3 -I submission/audit.py
~~~

The first script uses only the standard library. It gives the rational Taylor coefficients for the spheroid and the polynomial certificate for the directional bound. Two deliberately invalid bounds are rejected. It also checks finitely many Legendre integrals by an exact polynomial formula. The proof of the infinite degree estimate is in the paper. The second script is a numerical check using Cartesian ray intersections and a separate integral for the concentrating cap. It does not certify a global minimum.

To typeset the paper, use Pandoc and pdfLaTeX.

~~~sh
cd submission
pandoc proof.md -s --number-sections -V geometry:margin=0.8in -V fontsize=11pt -V fontfamily=amsfonts -V colorlinks=true -o proof.tex
pdflatex -halt-on-error proof.tex
pdflatex -halt-on-error proof.tex
~~~

[Selected timestamped operations](trace/actions.jsonl) document the development and verification steps. This is a partial action log.
