# peerPAF

Individual contributions and their reliability from round-robin peer
ratings in group assessment.

```r
remotes::install_github("rmeasure/peerPAF")
library(peerPAF)
sim <- sim_peer(n_teams = 10, team_size = 5, seed = 1)
fit <- peer_paf(sim$data, sim$group_mark, items = paste0("c", 1:4))
fit                      # factors, reliability, flagged students
vc <- peer_vc(sim$data, items = paste0("c", 1:4))
vc                       # variance components, reliability, halo index
paf_dstudy(vc, team_size = 4:7, n_crit = 1:5)
```

- `peer_paf()`: WebPA factor, round-robin factor corrected for rater
  leniency, its standard error and confidence interval, empirical Bayes
  reliability, shrunk factor and individual scores.
- `peer_vc()`: variance components of the peer ratings, reliability of the
  contribution scores and a halo index.
- `paf_dstudy()`: projected reliability for other team sizes and numbers
  of criteria.
- `sim_peer()`: simulates peer ratings with known contributions, free
  riders and missing raters.
