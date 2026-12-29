# brar 0.2

- added `sim_brar_binomial` and `sim_brar_normal` to simulate trials with null
  hypothesis Bayesian response-adaptive randomization for binomial and normal
  outcomes, optionally with power transformation and capping of the
  randomization probabilities, and with probabilities that are only updated
  after each block of participants
- added a vignette on how to use the package
- added `oc_brar_binomial` and `oc_brar_normal` to evaluate operating
  characteristics of such trial designs
- fixed a bug in `brar_binomial` where numerical integration could silently
  give wrong posterior and randomization probabilities for large sample sizes

# brar 0.1.1

- renamed "Trials" to "N" in `brar_binomial` print output to avoid confusion
- further documentation improvements

# brar 0.1

- CRAN release: <https://CRAN.R-project.org/package=brar>, <https://doi.org/10.32614/CRAN.package.brar>
- implemented null hypothesis Bayesian response-adaptive randomization for
  binomial and normal outcomes with `brar_binomial` and `brar_normal` as
  described in <https://doi.org/10.48550/arXiv.2510.01734>
- package development started
