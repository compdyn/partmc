Test of the Dirichlet distribution of particle compositions (`dirichlet_concentration` in a mass
fractions file). One mono-disperse mode is sampled with 200,000 particles and no processes. The
processing program checks that the per-particle volume fractions are non-negative and sum to
one, that the species with zero proportion is absent, and that the mean and variance of each
volume fraction match the Dirichlet values (mean v_i, variance v_i (1 - v_i) / (alpha_0 + 1)).
