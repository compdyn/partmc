Test of aerosol modes of type `population`, which draw particles from a stored PartMC state.

1. `run_source.spec` makes a population of two modes with Dirichlet compositions and stores it at
   t = 600 s.
2. `run_init.spec` starts from that population with `num_conc_scale 0.5` and power weighting. The
   number and species mass concentrations must be half of the stored ones, and the particle ages
   (600 s) must be kept.
3. `run_back.spec` starts from a mono-disperse mode of species D and dilutes with the stored
   population as background at 1e-4 s-1 for 7200 s, with number-mass weighting. The number and
   mass concentrations must follow 1 - exp(-rate t) mixing, and the creation times of the
   background particles must lie between -600 s and 6600 s.
