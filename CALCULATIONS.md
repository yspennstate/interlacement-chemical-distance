# Calculations for the finite graph

[Return to the paper](main.pdf) · [Overview](README.md)

## Reproduce the calculations

Use Python 3.10 or later with assertions enabled. All programs use the standard library and run offline. Run these commands from this directory in a POSIX shell. A fresh directory keeps the supplied results available for comparison.

```sh
mkdir reproduction
cp finite.py check.py simulate.py order.py reproduction/
cd reproduction
python3 finite.py > finite.csv 2> finite-report.txt
python3 check.py > check.txt
python3 order.py > order.csv
python3 simulate.py > sensitivity.csv 2> simulation.txt
diff -u ../finite.csv finite.csv
diff -u ../check.txt check.txt
diff -u ../order.csv order.csv
```

The model has a fixed path and eight optional paths, each with its own unit-rate arrival process. Adding a path can change which vertex is nearest. Even the sign of the distance change depends on the configuration. These computations illustrate finite identities and sampling error. The infinite-lattice results are proved in the paper.

| Program | Outputs and checks |
| --- | --- |
| [finite.py](finite.py) | [Coefficients](finite.csv) and [enumeration report](finite-report.txt). The program evaluates 256 possible subsets and 65,536 assignments of four labels to the eight paths. It checks 318,573 carrier incidences. |
| [check.py](check.py) | [Independent check](check.txt). An integer vertex encoding, a distance matrix and polynomial interpolation reproduce the coefficients, the five intensity derivatives and the thinning sums. |
| [order.py](order.py) | [Arrival order calculation](order.csv). All 40,320 permutations give the contributions by rank. The two sums recover both integrals in Section 7. |
| [simulate.py](simulate.py) | [Estimates and exact benchmarks](sensitivity.csv) and [moments at the starting level](simulation.txt). There are 65,536 trials at each of ten increments. The four methods share randomness within a trial. |

### Reading the data

In `finite.csv`, row `power_q` gives the coefficients of that power of the absence probability $q=\exp(-s)$ at intensity $s$. The column `distance` is for the mean projected distance. The columns `up` and `down` describe rates of positive and negative changes. Their difference is `d1`, the derivative of the mean with respect to intensity. At $q=1/2$ the mean is $1043/128$ and its intensity derivative is $65/64$.

In `order.csv`, `probability` gives the chance that the first arrival of that rank occurs during the interval. The next two entries are average increases and decreases conditional on that arrival. Both use positive magnitudes. The last three give the contributions to the two totals and their signed difference.

In `sensitivity.csv`, $j$ runs from 2 through 11. Each absent path arrives independently during the increment $h=-\log(1-2^{-j})$ with probability $2^{-j}$. The initial intensity is $\log 2$. The program uses seed $27665717+j$.

The independent, coupled and conditional estimators target the finite difference of the mean divided by $h$. The generator targets the derivative at the starting intensity. The exact variance is for a single trial. The standard error divides its square root by $\sqrt{n}$, where $n$ is the trial count. The last column is the signed difference between the estimate and its own target in these units. The largest absolute difference across the 40 comparisons is about 2.62. Small floating-point differences can arise across platforms.

## Typesetting

The figures are drawn in the LaTeX source. The PDF was built with Tectonic. With the bundle cached, run the following in the directory containing `main.tex`.

```sh
tectonic --only-cached --untrusted --keep-intermediates --keep-logs main.tex
```

The simulations run separately. If the source or PDF changes, the stored notation record needs a fresh check.
