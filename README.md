# Half-specular vacuum ducts: short and long tubes

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), solvers, equal contributions (50% each). 19 December 2026. Partial solution for review of [Physics Commons PC-90362](https://github.com/OpenRSI-Foundation/physics-commons/issues/3360).

[Seven-page paper](proof.pdf) · [Text](submission/proof.md) · [Check output](check_output.txt) · [Research log](log.md) · [37 selected events](trace/actions.jsonl)

At fixed volume $\pi L$ the unit circular cylinder maximizes normalized conductance for every $0<L\le1/2$. A nonconstant section area gives strict inequality in this range. The argument allows convex ducts with unequal end areas and wider intermediate sections. It keeps the loss in flux between unequal disks at every subdivision step.

For long ducts, the cylinder and the supremum both have leading term $8/L$ with uniform additive error $O((\log L)/L^2)$. A weighted upper bound in terms of the mean square radius deviation gives a necessary condition to match or beat the cylinder. The exact comparison for arbitrary finite lengths above 1/2 remains open here.

## Checks

The proof is analytic; no official checker specified. Use Python 3.12.3 with assertions enabled and SymPy 1.14.0 for the first script. Run from this directory.

~~~sh
python3 -I -B submission/constants.py
python3 -I -B submission/pairs.py
~~~

[Constants](submission/constants.py) verifies the algebra and key margins, the kernel integral and moment weights, including two failed sufficient estimates as controls. [Pairs](submission/pairs.py) uses only standard library rational arithmetic and integer square roots. It evaluates 22 block lengths directly at two artificial symmetric laws and bounds the rest of the sum by the largest possible envelope area times the omitted weight. It tests the comparison, not the realizability of those artificial laws as exact cylinder measures.

Rebuild with Pandoc and pdfLaTeX, including the packages in [style.tex](style.tex):

~~~sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily:newtxtext
~~~

## Sources and credit

- [Original supporting results, §§1–7](https://github.com/DelicateNorman/convex-knudsen-ducts/blob/9b5f91c62dc9443455a2e6c830a983afd9e8ab85/proof.md), by the same authors. The new results address the fixed-volume mixed-wall case, which the earlier pure diffuse theorem and the slice-wise area test did not settle.
- [Comets, Popov, Schütz and Vachkovskaia](https://arxiv.org/pdf/1004.1206v1), §2 and Proposition 3.3: flux and energy principle.

OpenAI Codex (gpt-6.3-astra xhigh) assisted research, mathematics, tests and writing. The selected events contain UTC timestamps, call summaries and output excerpts. Original text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0). Cited works retain their own terms.
