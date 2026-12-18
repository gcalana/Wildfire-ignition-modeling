# Description

This folder contains two R scripts that perform the Poisson point process analysis in space and across the linear network. 
### Poisson point process on a linear network
- The `ignition_model_on_linear_network.R` script performs a Poisson point process analysis on the linear network system using the selected spatial covariates. This can be used to simulate utility ignitions along the linear network as a function of spatial covariates.

### Poisson point process across space
- The `ignition_model_in_space.R` script performs a Poisson point process analysis across space using the selected spatial covariates. This can be used to simulate non-utility ignitions across space as a function of spatial covariates.

### Negative binomial regression of ignition days
- The `ignition_model_daily.ipynb` notebook performs a Negative binomial regression analysis of ignition days for utility and non-utility wildfire ignitions using the selected weather covariates. This notebook shows how to simulate years' worth of ignition days.

### Coupling the spatial and temporal ignition simulations
- The `ign_sim_couple_space_time.ipynb` shows how the spatially simulated utility and non-utility ignitions can be coupled with the simulated ignition days.




