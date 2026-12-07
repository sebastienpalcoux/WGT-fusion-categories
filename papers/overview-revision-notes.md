# Overview revision — 7 December 2026

## Deliverable

**Investigating the weakly group-theoretical problem for fusion categories** is an eight-page overview, without proofs, by Sebastian Burciu, Jingcheng Dong and Sébastien Palcoux.

[PDF](Overview.pdf) · [Single-file TeX](Overview.tex) · [Hexagon metadata](overview-metadata.md)

The overview was submitted to [Hexagon 2611.00233](https://hexagonmath.org/2611.00233) on 7 December 2026 and is awaiting moderation. The existing 252-page proof manuscript remains available as [Hexagon 2611.00233v3](https://hexagonmath.org/2611.00233v3), with its original numbered references.

## Editorial changes

- Adopted the title “Investigating the weakly group-theoretical problem for fusion categories”.
- Removed the descriptive subtitle below the date, leaving the AI assistance note as the only note before the abstract.
- Wrote a new abstract and introduction around the size of a possible counterexample and the categories already classified.
- Organized the material into six sections: questions; dimensions and families; rank and classification; characters, twists and fusion rings; decomposition; endpoints and sources.
- Used compact tables for exact dimension hypotheses, infinite families, the five perfect-category families, and the endpoint rank bounds.
- Added a guide to the five principal proof sources and the shorter rank papers.
- Made project citations direct GitHub hyperlinks throughout the paper and added links to the dimension guide, comparison code, arithmetic checks, rank companion, classification checks, proof map, census instructions and manuscript catalogue.
- Preserved the three-author byline and simplified the note to: “Prepared with GPT-6 Astra; human verification pending.”

## Mathematical updates and scope

- Replaced the earlier simple modular rank bounds by **45 / 217 / 219**.
- Included the classification through rank **44**, totaling **108 braided equivalence classes** in five families.
- Included the **36 rank-37 categories of dimension 7200**. This later result corrects the older small-dimension classification used in the 252-page manuscript; it is not omitted or reconciled by retaining the obsolete assertion.
- Preserved the stronger square-full-part dimension hypotheses, all strict inequalities, the unbraided bounds, and the odd-dimensional solvability statements.
- Distinguished the universal odd-dimensional threshold from the larger threshold restricted to the three-prime family.
- Included character conductors, twist and exponent divisibilities, the new codegree restrictions, fixed-cofactor finiteness, and fusion-ring reconstruction.
- Included the arithmetic component graph, the signed-graph existence criterion, and the character-table criterion for coprime splitting.
- Included the unconditional endpoint bounds **106 / 130 / 112 / 142**, and length **11** under the stated simple-center/source hypotheses.
- Kept the stronger enumeration-dependent source conclusions explicitly conditional. Bounded checks are not described as complete global verification.
- Retained the general non-WGT rank bounds separately from the simple modular bounds. Their hypotheses are different.

## Sources and checks

Source snapshot: [5b200e1ad74be2613e8036e7c9a50cec495d51f7](https://github.com/sebastienpalcoux/WGT-fusion-categories/tree/5b200e1ad74be2613e8036e7c9a50cec495d51f7).

Statements, hypotheses, constants and theorem numbers were checked against the source TeX and matching PDFs. The overview was compiled and its pages visually inspected. This editorial verification does not constitute a new audit of all underlying proofs or a rerun of the full computational censuses.

The source is self-contained apart from standard LaTeX packages. Compile by running pdfLaTeX twice or Tectonic once.
