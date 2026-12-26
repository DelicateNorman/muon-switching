# Two lines through an intermittent magnetic field

[16-page note](proof.pdf) · [Text](proof.md) · [Box data](centers.json) · [Research checks](log.md)

Can two ideal injection energies distinguish every pair of reversible three-state synchrotron cooling environments? One energy provably cannot. We give exact continua of ambiguous models for a single line and prove that another line resolves those examples. We also restrict where exceptions could occur, without resolving the general two-line question.

![First survival curves coincide; differences on the second line are amplified](survival.png)

The plot uses numerical solutions at the central h values of the certified branches. It is not used to prove exact equality.

## Check the supporting examples

Use Python 3.12 with python-flint 0.9.0 and mpmath. From the directory containing the scripts:

```
python3 -B box.py centers.json
python3 -B reject.py
python3 -B direct.py
python3 -B controls.py
```

- **box.py** checks the two parameter families in Sections 5–7 and the cuts in Section 13. The five coordinates are scaled by one trillion in the JSON. The independent variable h ranges over an interval about 0.5 or 1. Contraction and derivative bounds use balls, not displayed floats.
- **reject.py** checks 28 changes to the parameter records. **direct.py** uses independent high-precision coefficient matching in the original probability coordinates through order five and then checks through order 24. The latter is diagnostic, not proof of equality.
- **controls.py** compares two exact recurrence implementations on 84 rational coefficients and rejects 11 invalid or unequal pairs. **plot.py** additionally uses NumPy, SciPy and Matplotlib to regenerate the picture.

## Test a proposed rational counterexample

Run `python3 -B compare.py candidate.json` with standard Python. Supply a JSON array of two models, each a four-row array: the increasing d vector then the three rows of the **physical** generator Q. Each scalar is a rational string such as "1/3" or "2". For instance a valid *single* model is:

```json
[["1","2","4"],["-3","2","1"],["2","-3","1"],["1","1","-2"]]
```

The two models must differ. Each is checked for positivity, row sums and detailed balance. The exact survival coefficients at each injection are compared through order 20 using fractions. Section 8 proves sufficiency. This is a test for a negative answer with rational entries, not a search algorithm. The two real families in the note agree only for one line and are not such a counterexample.

To build the note with Pandoc and TeX Live including the packages in layout.tex:

```
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily=newtxtext
```

Equal proposer contributions by Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) include guidance and computing resources. OpenAI Codex (gpt-6.3-astra xhigh) and other tools are disclosed in the log.
