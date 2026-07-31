# Wildfire-ignition-modeling

This repository contains functions to predict wildfire ignitions in space and time. This repository represents the code used in the Spatial and temporal wildfire ignition prediction models by means of Parametric Poisson Point Process paper.

## Repository organization

This repository is organized into several folders:

1. `linear_network`: Contains a script that generates a linear network from spatial data of power-line systems as a linnet object for spatial Point Process Analysis using the R package spatstats. 
2. `examples`: Contains example scripts to do a spatial Poisson Point Process analysis of wildfire ignitions across a linear network or space, as well as a Poisson Regression example of ignition days. These scripts also provide examples on how to simulate potential ignitions in space and time.
3. `analysis_data`: Contains all the data used in the `examples` folder. All of this data is from Sonoma County, the case study used to calibrate the model in the paper.
4. `analysis_plots`: Contains the code for some of the figures show in the paper.
5. `road_distance_raster`: Contains the code used to create the road distance raster file.
6. `space_time_independence_check` : Contains the code used to check the space and time independence assumption.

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

The complete analysis follows the sequential workflow:
### 1. Generate a linear network
- Create the linear networking using the `create_linear_network.R` script.

### 2. Spatial wildfire ignition model by means of Poisson Point Process analysis on a linear network
- Run `ignition_model_on_linear_network.R` script. 

*Computationally intensive steps designed for HPC clusters - may require significant resources for full dataset analysis.*

### 3. Spatial wildfire ignition model by means of Poisson Point Process analysis in space
- Run `ignition_model_in_space.R` script. 

### 4. Temporal wildfire ignition model by means of Negative Binomial Regression
- Run `poisson_ignition_model_daily.ipynb` notebook.

### 5. Couple the spatial and temporal models
- Run `ign_sim_couple_space time.ipynb` notebook.


## License
?

## Citation

If you use this work, please cite:

## Contact
Gabriela Calana Somoza, Stanford University, gcalana@stanford.edu

