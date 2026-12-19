# A point impurity at mass ratio 9/2

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Paper](proof.pdf) · [Source](submission/proof.md) · [Problem PC-4071](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4071) · [Log](log.md) · [Selected technical trajectory](trace/actions.jsonl)

For any number of identical spin-polarized fermions and one impurity at unitarity, the usual contact form is closed and nonnegative for fermion-to-impurity mass ratios up to and including 4.5. The exact critical ratio is open. We build on Moser and Seiringer's form and on the analytic Schur reduction by [Xiao Huang, #3286](https://github.com/OpenRSI-Foundation/physics-commons/issues/3286), not on its numerical certificate. The paper derives all variable changes, the mass comparison, integration majorant and rounding conventions.

## Verify

From the repository root, run with Python 3.12 and assertions enabled. The main proof uses only the standard library. There is no official checking program for this problem.

```sh
python3 -I -B submission/enclose.py
```

The final assertion checks the square of the 0.956 threshold. The 2,908 parameter rectangles are generated, not read from a claimed proof tree. Each has 84 radial and 48 angular intervals. The reported ppm columns are rounded down; use the printed rational for exact comparison. Allow several minutes on a single core.

Two optional numerical diagnostics used NumPy 2.5.5 and SciPy 1.18.1. The scripts below import enclose.py from the same directory.

```sh
python3 -B submission/audit.py
python3 -B submission/cross.py
```

See [outputs](check_output.txt). The cross-checks do not constitute the proof. To rebuild the paper with Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

AI use: OpenAI Codex (gpt-6.3-astra xhigh) for research, proof, computation and writing. The trace is a redacted selection of dated technical activities including a superseded heuristic and a preliminary exact calculation. Text and data CC BY 4.0, code Apache-2.0.
