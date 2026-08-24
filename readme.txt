To modify mach number, grid size, CFL, alpha, or max iterations, open main1.f90 and edit the wanted input where prompted. 

To run, copy the commands in compile.txt and compile. Once done, to run use ./euler command. Code will output labled .dat files for each Mach and Grid. Forces are simpily outputted in the terminal. Not all combinations of mach and grid will converge within the same number of iterations, as shown in the residual graphs visible in the report.

To graph output, run plot_all.py after the sovler has finished.
