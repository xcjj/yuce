%Empty workspace and close figures
close all;
clearvars;
clc;
 
warning('off','all')
flag_debug = 0;

%Number of Monte-Carlo setups
nbrOfSetups = 720;

delete(gcp('nocreate'))
CoreNum = 24;
parpool('local',CoreNum)



%%
parfor n = 1:nbrOfSetups
	Main_X(n);
end

 