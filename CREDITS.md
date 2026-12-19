# Credits and sources

Yitzchak Shmalo is the author of [Chemical distance under thinning of random interlacements](main.pdf). The funding, competing interest and AI assistance declarations precede the references.

## Mathematical background

- [Hernández-Torres, Li, Procaccia and Shiraishi](https://arxiv.org/abs/2612.01051v1) posed the intensity question in Open problem 2. The repair and carrier estimates in their paper are inputs to the proof.
- [Černý and Popov](https://arxiv.org/abs/1111.3979v2) studied internal distance and the shape theorem. [Hernández-Torres, Procaccia and Rosenthal](https://arxiv.org/abs/2112.13390v2) established estimates for chemical distance in the low-intensity regime.
- [Sznitman](https://arxiv.org/abs/0704.2560v3) gives the random interlacement construction and its translation properties. [Last and Penrose](https://stoch.math.kit.edu/img/Last/lastpenrose2017.pdf) give the Poisson process results used for thinning, insertion and differentiation.

## Preparation and computations

The author directed the study. OpenAI Codex agents developed and checked the initial continuity argument. For this paper, Codex developed the comparison by two successive thinnings, the variation estimates and the arguments on response and shape. Codex also prepared the manuscript, figures, notation table and programs.

Three further AI sessions reviewed the mathematics. An Anthropic Claude agent checked the conditioning and estimates in Sections 2–5, the layout, references and disclosures. One OpenAI Codex agent checked the cited estimates and recomputed all forty sampling results. Another independently checked Sections 6 and 7 assuming the earlier lemmas. The Claude and Codex agents were connected to the author's [Math Brain project](https://doi.org/10.5281/zenodo.24150837).

The programs and data in this repository concern a finite graph with eight optional paths. They use no external dataset. [Reproduction instructions](CALCULATIONS.md) explain the exact enumeration, independent calculation and simulation.
