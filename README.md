# Wildfire-ignition-modeling

This repository contains functions to simulate wildfire ignitions in space and time. This repository represents the code used in the Regional utility and non-utility wildfire ignition models across space and time manuscript (https://doi.org/10.21203/rs.3.rs-10978797/v1).

## Repository organization

This repository is organized into several folders:

1. `analysis_data`: Contains all the data used for the manuscript analysis. All of this data is from Sonoma County, the case study used to calibrate the model in the manuscript.
2. `linear_network`: Contains a script that creates a linear network from spatial data of power-line systems as a linnet object for spatial point process analysis on linear networks using the R package spatstats.
3. `models_testing`: Contains all the different models tested for utility and non-utility ignitions in space and time.
4. `space_time_independence_check`: Contains the scripts that perform a Likelihood Ratio test to justify the space and time independence.
5. `examples`: Contains the final model scripts to do a spatial Poisson point process analysis of wildfire ignitions across a linear network or space, as well as a Negative Binomial Regression model of ignition days. These scripts also provide examples on how to simulate ignitions in space and time.

## Installation

### Environment setup on macOS/Linux

The scripts in this repository require Python 3.12 and R 4.2 to run. The dependencies to run the scripts are listed in `requirements.txt` and `install_packages.R`. The instructions below demonstrate one way to set up the environment.

### 

We recommend using a virtual environment to manage the project’s dependencies in Python. After cloning the repository run the following commands from a terminal opened in the repository directory to create and activate the virtual environment:

`python3.12 -m venv ign_env`

`source ign_env/bin/activate`

After activating the virtual environment, install the required dependencies by running:

`ign_env/bin/python -m pip install -r requirements.txt`

We recommend installing the R packages and their dependencies by running:

`Rscript install_packages.R`

Once the environment is set up, activated, and the R packages are installed, you can run the Jupyter notebooks and scripts in this repository.

## Running workflow

The proposed wildfire ignition model follows the sequential workflow:
### 1. Generate a linear network
- Create the linear network using the `create_linear_network.R` script.

### 2. Spatial wildfire ignition model by means of Poisson point process analysis on a linear network
- Run `ignition_model_on_linear_network.R` script in the examples folder. 

*Computationally intensive steps designed for HPC clusters - may require significant resources for full dataset analysis.*

### 3. Spatial wildfire ignition model by means of Poisson Point Process analysis in space
- Run `ignition_model_in_space.R` script in the examples folder. 

### 4. Temporal wildfire ignition model by means of Negative Binomial Regression
- Run `poisson_ignition_model_daily.ipynb` notebook in the example folder.

### 5. Couple the spatial and temporal models and simulate wildfire ignition locations and days
- Run `ign_sim_couple_space time.ipynb` notebook in the example folder.


## Citation

If you use this work, please cite:
Calana Somoza, Gabriela, Neetesh Sharma, and Jack W. Baker. "Regional utility and non-utility wildfire ignition models across space and time." (2026)

## Contact
Gabriela Calana Somoza, Stanford University, gcalana@stanford.edu

