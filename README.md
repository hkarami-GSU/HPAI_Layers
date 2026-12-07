# State-Level Avian Influenza Parameter Estimation and Control

MATLAB code for California and Iowa.

Open a state folder in MATLAB and run the three scripts in order. Each one uses what the previous one saved.

1. `Step1_Wildbird` – wild-bird model, writes `I_w`
2. `Step2_Poultry` – poultry model with `I_w`, saves the fitted parameters
3. `Step3_Control` – vaccination control, figures and tables

Scripts end in `_CA` or `_IO`. Results go into `Results_Wildbird`, `Results_Poultry` and `Results_Control` folders inside the state folder.

You need the Optimization, Statistics and Machine Learning, and Parallel Computing toolboxes.
