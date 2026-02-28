%Empty workspace and close figures
close all;
clearvars;
clc;

%Do not display warnings in the compuation of spatial correlation matrix
%using numerical integration in Cellular Massive MIMO
warning('off','all') 

%Number of Monte-Carlo setups
nbrOfSetups = 720;

delete(gcp('nocreate'))
CoreNum = 24;
parpool('local',CoreNum)



%%
parfor n = 1:nbrOfSetups
	Main_X(n);
end


 