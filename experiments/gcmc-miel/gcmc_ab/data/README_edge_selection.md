# Where these six edges and their z values come from

`edge_selection.csv` is the SELECTION RECORD, written before the A/B ran, so
the edges cannot be re-chosen once the free energies are known.

The `hydration_z` column is from `al_mace/LOCH_AUDIT.md` section 4.3, computed at
0 GPU-hours by joining two files from the shipped Loch validation set against the
52-edge list:

    ev71_gcmc_validation_data/replicate_average_report/ligand_mean_profiles.csv
        32 ligands x 17 pocket neighbourhoods, mean occupancy
    ev71_gcmc_validation_data/replicate_average_report/ligand_profile_replica_sd.csv
        the same shape, replicate standard deviation over 6 replicas
    rowan_xtal_edges_full.tsv
        the 52 edges

For each edge and neighbourhood, with six replicas per ligand:

    z = |mean_A - mean_B| / ( sqrt(sd_A^2 + sd_B^2) / sqrt(6) )

`hydration_z` is the largest z over the 17 neighbourhoods for that edge. Across
all 52 edges: 47 have at least one neighbourhood at z >= 2, median max-z is 3.14,
median absolute net occupancy change is 0.414 waters and the maximum is 1.446.

`net_occupancy_change_waters` is filled only where the audit quotes it. The blank
cells are not zero and must not be read as zero.

**The z is an ENDPOINT difference and therefore a lower bound.** It compares two
fully coupled states. The transformation passes through intermediate lambda where
the perturbed group is soft-cored, a transient void that neither ligand atom nor
water reliably occupies, and that excursion is unmeasured. An edge with a null
endpoint z is not guaranteed a null intermediate-lambda excursion. That is part
of what the high-versus-null contrast measures rather than an assumption it makes.
