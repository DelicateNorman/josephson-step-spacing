# The spacing of Shapiro step closures

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposers, 50% each including equal supervision and computing resources.

[24-page analysis](proof.pdf) · [Text](proof.md) · [Evidence and limitations](log.md) · [69 selected development records](development.jsonl)

Does the spacing of two consecutive closures of one step, measured in amplitude divided by frequency, have strictly positive frequency derivative at every positive frequency? This is our question for the overdamped, sinusoidally driven junction. We do not know the universal answer.

* §§2–5: from [Buchstaber and Glutsyuk, (3.5)](https://arxiv.org/abs/1509.01725v4) to analytic graphs and their slopes.
* §§6–12: the first correction determining the low-frequency sign for each fixed pair of labels.
* §§13–18: failure of hard truncation, rationally verified ranges and controls.
* §§19–23: the return between successive closures changes frequency, with a sign convention for the returned coefficient.

## Reproduction

Use Python 3.12 with NumPy 2.5.5, SciPy 1.18.1, mpmath 1.3 and SymPy 1.14. Run with assertions enabled from this directory.

~~~sh
python3 -B bounds.py
python3 -B bounds.py 0 1 1/400 1/400
python3 -B controls.py
python3 -B algebra.py
python3 -B probe.py
~~~

[The checker](bounds.py) takes the nonnegative step index, positive spacing index and two ordered, nonnegative rational endpoints in **b = 1/(4ω²)**. Equal endpoints test a point. Its sign is the sign of the lower branch's slope in b minus the upper branch's slope, hence also the sign of the frequency derivative of the spacing for b positive. The default checks the twelve label pairs in §18 over [0,1]. A POSITIVE result confirms the requested sign on the specified positive domain. A NEGATIVE result on a positive cell refutes it, subject to the analytic justification in the note. The arithmetic deciding signs is exact. Printed decimals are not outward bounds. Failure or Unresolved is inconclusive. The routine does not detect exact equality in general.

[controls.py](controls.py) uses high-precision backward recursion and checks bad inputs, [algebra.py](algebra.py) checks the identities, and [probe.py](probe.py) compares computations with the original phase flow, the transport equations and the low-frequency law. Only bounds.py is needed for §18. Analytic proofs and external theorems still need expert review.

Build the PDF using Pandoc and pdflatex with [layout.tex](layout.tex) as header, 12 pt newtxtext, A4 paper and 1.15 inch margins. OpenAI Codex (gpt-6.3-astra xhigh) assisted with literature, mathematical analysis, implementation, checks and writing.

Original text and data [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); code [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
