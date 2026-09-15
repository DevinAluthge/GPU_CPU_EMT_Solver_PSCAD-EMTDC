The kernel.cu is the CUDA code which comprises of GPU resident EMT solver.
The Main.cpp is the main function comprising of transmission line interfaces. 
The compilation can be done using visual studio. 
CUDA 13.1, cuDSS v0.7.1, PSCAD/EMTDC 5.1 versions are needed. 
Once compiled, the compiled file should be with the data files in one folder. 
The linking of the co-simulation block is same as linking any co-simulation block to PSCAD
https://www.pscad.com/webhelp-v5-ol/PSCAD/Parallel_and_High_Performance_Computing/Co-Simulation_API.htm
