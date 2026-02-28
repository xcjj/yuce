function [] = Main_X(n)
   
 
debug_flag = 0;

L = 5; 
L_Distribution_style = 2;
   
nbrOfChannelRealizations = 100; 
R_flag = 2; 
Mrange = 20:20:100;
% Mrange = [24, 48, 72];
% Mrange = 10:20:100;
% Define the range of pilot reuse factors
 
% Maximum antenna number to convenient define matrix space
M_max = max(Mrange);


%%
% Communication bandwidth
B = 20e6;  
noiseFigure = 7; 
noiseVariancedBm = -174 + 10*log10(B) + noiseFigure;

f = 1;

p =100;
rho = 100; 

%% Compute coordinates of the RSU and all VEs 
%The road width per line
road_Width_perLine = 4;

road_NumberLine = 6; 
UE_lambdaPerLine_vehicle_Per_m = 0.002;
  
inter_BS_Dis = 1000;

min_VE_Distance = 10; 
BS_Road_Distance = 35; 
K_same = 200;
nbrOf_fDTS_Iteration = 40;

fDTs = linspace(0,2,nbrOf_fDTS_Iteration);

alpha_ALL = abs(besselj(0,2*pi*fDTs));

sumSE_MR_UL = zeros(length(Mrange),nbrOf_fDTS_Iteration);
sumSE_MMSE_UL = zeros(length(Mrange),nbrOf_fDTS_Iteration);    

sumSE_MR_vAging_UL = zeros(length(Mrange),nbrOf_fDTS_Iteration);
sumSE_MMSE_vAging_UL = zeros(length(Mrange),nbrOf_fDTS_Iteration);    


sumSE_MR_DL = zeros(length(Mrange),nbrOf_fDTS_Iteration);
sumSE_MMSE_DL = zeros(length(Mrange),nbrOf_fDTS_Iteration);    

sumSE_MR_vAging_DL = zeros(length(Mrange),nbrOf_fDTS_Iteration);
sumSE_MMSE_vAging_DL = zeros(length(Mrange),nbrOf_fDTS_Iteration);   
 
ASDdeg = 15; 
%Define the antenna spacing in number of wavelengths (measured by wavelength)
antennaSpacing = 1/2;

  
%Calculate RSU positions
[RSUpositions] = sys_function_RSU_Pos(L,inter_BS_Dis,BS_Road_Distance,road_Width_perLine,road_NumberLine);

%Calculate UE positions ans be saved according to rule
[UEpositions] = sys_function_UE_Pos(RSUpositions,L,inter_BS_Dis,road_Width_perLine,road_NumberLine,UE_lambdaPerLine_vehicle_Per_m,min_VE_Distance);

 
if debug_flag == true
    for i = 1:size(UEpositions,2)
        maxi(i) = find(UEpositions(:,i), 1, 'last' );
    end
    min_UE = min(maxi);
    UEpositions = UEpositions(1:min_UE,:);

    if min_UE > K_same
        UEpositions = UEpositions(1:K_same,:);
    end

end
 
for m = 1:length(Mrange)
 
    M = Mrange(m);

    %Compute R matrix
    [R_all,channelGaindB,K_Range] = sys_function_R(M,UEpositions,RSUpositions,R_flag,ASDdeg,antennaSpacing);

 
    channelGainOverNoise = zeros(size(channelGaindB));
 
    for c_index = 1:L
        K_c = K_Range(c_index);
        for rsu_index = 1:L
            channelGainOverNoise(1:K_c,c_index,rsu_index) = channelGaindB(1:K_c,c_index,rsu_index) - noiseVariancedBm;
        end
    end

    K_max = max(K_Range);
    
    %Calculate R and H according to each krange
    [R,H] = sys_function_H(R_all(:,:,1:K_max,:,:),channelGainOverNoise(1:K_max,:,:),nbrOfChannelRealizations,K_Range);

 
    [Hhat_MMSE,C,~,PHI_EstimatesError] = sys_functionChannelEstimates(R,H,nbrOfChannelRealizations,K_Range,p,f);
 
    H_varying = zeros(M,nbrOfChannelRealizations,K_max,L,L);
    E_Aging_von = zeros(M,M,K_max,L,L);

    for fDTsi = 1:nbrOf_fDTS_Iteration
        
        tic
        disp([ '    [m = ' num2str(m) ', All = ' num2str(length(Mrange)) ']'... 
        '  [fDTsi = ' num2str(fDTsi) ', All = ' num2str(nbrOf_fDTS_Iteration) ']']);


        alpha = alpha_ALL(fDTsi);

        for j = 1:L
            K = K_Range(j); 
            W_mnk = (randn(M,nbrOfChannelRealizations,K,L,L)+1i*randn(M,nbrOfChannelRealizations,K,L,L));
            for k = 1:K
                for l = 1:L 
                    B_Aging_von = (abs(alpha))^2 .* PHI_EstimatesError(:,:,k,l,j); 
                    E_Aging_von(:,:,k,l,j)  = R(:,:,k,l,j) - B_Aging_von;  
                    H_varying(:,:,k,l,j) = abs(alpha)*Hhat_MMSE(:,:,k,l,j) + sqrt(0.5)*sqrtm(E_Aging_von(:,:,k,l,j))*W_mnk(:,:,k,l,j); 
                end
            end
        end


        [SE_MR_UL] = functionComputeSE_UL_MR_MC(Hhat_MMSE,alpha*Hhat_MMSE,C,E_Aging_von,nbrOfChannelRealizations,M,K_Range,K_max,L,p);
                                                                                            
        [SE_MR_DL] = functionComputeSE_DL_MR_MC(Hhat_MMSE,alpha*Hhat_MMSE,H_varying,C,E_Aging_von,nbrOfChannelRealizations,M,K_Range,K_max,L,p,rho);
        
         

        sumSE_MR_UL(m,fDTsi) = mean(sum(SE_MR_UL,1));

        sumSE_MR_vAging_UL(m,fDTsi) = mean(sum(SE_MR_vAging_UL,1));


        sumSE_MR_DL(m,fDTsi) = mean(sum(SE_MR_DL,1));

        sumSE_MR_vAging_DL(m,fDTsi) = mean(sum(SE_MR_vAging_DL,1));

        toc
    end
end
 

