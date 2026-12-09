This is an instruction of generating the tables and figures in the paper "Comparing Bayesian Models with Spatially Varying Coefficients When Count Data Are Over-dispersed and Spatially Discontinuous" submitted to IJGIS. 

1. For real data application:     
The code is "real_data_code_upload_r1.R", data used are "chicago_boundary_count_model_2023.csv" and "same_side_matrix.csv". In this new version, a new covariate is used and a barrier model is used for comparison.    
To generate plots of Chicago, additional files used are "chicago_community_areas_current.geojson" and "chicago_police_districts_current.geojson".    

Step 1. install and library R packages     
Setp 2. run SECTION 1: load data     
Setp 3. run SECTION 2-SECTION 6: model preparation     
Step 4. run SECTION 7: MODEL1-Bayesian MGWNBR    
Step 5. run SECTION 8: MODEL 2-SVC-NBR     
Step 6. run SECTION 9: outputs     
---- generate Table 3 for model comparison     
---- generate Figure 6 (a)(d): estimates for \beta_0(s)     
---- generate Figure 6 (b)(e): estimates for \beta_1(s)     
---- generate Figure 6 (c)(f): estimates for \beta_2(s)     
---- generate Figure 7: Absolute difference between MGWNBR and SVC-NBR posterior mean beta_2 estimates     
---- generate Figure 5: Spatial distribution of crime counts     
---- generate Figure 9: Boundary-distance profiles of absolute coefficient discrepancies     
---- generate Figure 8: Relationship between absolute intercept discrepancy |∆β2(s)| and distance     
     
     
2. For simulation study:     
The code is "simulation_upload_r1.R". In this new version:
(1) each Monte Carlo replicate uses an independent realisation of the Matern background coefficient surfaces;
(2) sensitivity analysis of different values of transition-width and overdispersion is added;
(3) barrier model is added for comparison;
(4) prior sensitivity analysis is added.
     
Step 1. run Section 1: Simulation Setpup     
---- generate simulated datasets for different scenarios     
Step 2. run Section 2: run the simulations via HPC     
---- generate the simulated results with R=200 replications     
Step 3. run Section 3: collect simulation results and generate plots     
---- collect the 200 simulation results files, summarise and then obtain plots     
---- generate Figure 1: True coefficient surfaces under different simulation settings     
---- generate Figure 2: Global coefficient recovery measured by the RMSE ratio     
---- generate Figure 3: Information-criterion comparison between MGWNBR, SVC-NBR and BAR-NBR     
---- generate Figure 4: Boundary-distance RMSE ratio under hard-discontinuity scenarios         
---- generate Figure A1-A2: Realised background SD and SNR across 200 independent draws    
---- generate Figure B1: Transition-width sensitivity    
---- generate Figure B2: Overdispersion sensitivity        
---- generate Table C1: LCPO for different cases    
---- generate Table D1: Computation time for each model    
---- generate Table E1: 95% CI for parameter estimates    
---- generate Table E2: Bandwidth estimates for each model    
---- generate Table E1: 95% CI for parameter estimates    
Step 4. run Section 4: prior sensitivity analysis and collect results    
---- generate Table B1: Prior sensitivity results    

