* run_all.do
* Runs the four do-files in sequence
* Set code to the folder that contains the do-files
global code "/path/to/project/Desert/do"
do "$code/1_sample.do"
do "$code/2_analysis.do"
do "$code/3_robustness.do"
do "$code/4_tables.do"
