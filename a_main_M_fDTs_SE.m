close all; clearvars; clc;
tic

 
L = 5; 
L_Distribution_style = 2; 
nbrOfSetups = 500;
% Number of channel realizations per setup
nbrOfChannelRealizations = 100; 
R_flag = 2; 
Mrange = 20:20:100;
% Mrange = [24, 48, 72];
% Mrange = 10:20:100;
% Define the range of pilot reuse factors
fRange = [1];
% Maximum antenna number to convenient define matrix space
M_max = max(Mrange);


%%
% Communication bandwidth
B = 20e6; 
% Noise figure at the BS (in dB)
noiseFigure = 7;
% Compute noise power
noiseVariancedBm = -174 + 10*log10(B) + noiseFigure;

f = 1;

p =100;

tau_c = 300;
    
%% Compute coordinates of the RSU and all VEs
road_Length = 1 ; 
road_WidthPerLine = 3.5;  
road_NumberLine = 6;
road_Width = road_WidthPerLine * road_NumberLine;

 
UE_LambdaPerLine = 2;  
v_Vehicle = 100; 
min_VE_Distance = 2.5*v_Vehicle/3.6; 
RSU_Dis_Road = 35; 
L_struct = struct; 

fDTs_Range = [0.005 0.05; 0.1 0.2; 0.2 0.25; 0.25 0.3; 0.3 0.4];
 
sumSE_MR = zeros(length(Mrange),nbrOfSetups,size(fDTs_Range,1)+2);
                
for n = 1:nbrOfSetups

    for RSU_index = 1:L 
        [UE_posX, UE_posY] = sys_Position(RSU_index, road_Length,road_WidthPerLine,road_NumberLine,UE_LambdaPerLine,min_VE_Distance);
    
        K_UE = length(UE_posX);
      
        posUE_X_allRSU = UE_posX + (RSU_index-1)*road_Length*1000;  
        UEpositions = posUE_X_allRSU + 1i*UE_posY;

        if L_Distribution_style == 1
        RSUpositions = (road_Length*1000/2 + (RSU_index-1)*road_Length*1000) + 1i*(road_Width + RSU_Dis_Road);
        else
            if mod(RSU_index,2) == 0  
                RSUpositions = (road_Length*1000/2 + (RSU_index-1)*road_Length*1000) - 1i*(RSU_Dis_Road);            
            else
                RSUpositions = (road_Length*1000/2 + (RSU_index-1)*road_Length*1000) + 1i*(road_Width + RSU_Dis_Road);
            end
        end 
        L_struct.UEpositions(1:K_UE,RSU_index) = UEpositions;
        L_struct.RSUpositions(RSU_index,1) = RSUpositions;
        K(RSU_index, 1) = K_UE;
    end

    for i = 1:L
        plot(L_struct.UEpositions(1:K(i),i),'.') 
        hold on
        plot(L_struct.RSUpositions(i,1),'*')
        for k_index = 1:K(i)
            plot([real(L_struct.UEpositions(k_index,i)),real(L_struct.RSUpositions(i,1))],[imag(L_struct.UEpositions(k_index,i)),imag(L_struct.RSUpositions(i,1))],'-');
        end
    end

    K_Range = K;
    K_max = max(K);

    %--------------------------------------------------------------------------

    [R_all, channelGaindB] = sys_functionComputeR_channelGain(L_struct, K_Range, K_max, M_max, L, R_flag);
 
    channelGainOverNoise = zeros(K_max,L,L);
    for c_index = 1:L
        K_c = K_Range(c_index);
        for rsu_index = 1:L
            channelGainOverNoise(1:K_c,c_index,rsu_index) = channelGaindB(1:K_c,c_index,rsu_index) - noiseVariancedBm;
        end
    end
    

	for fDTsi = 1:size(fDTs_Range,1) + 2
        if fDTsi <= size(fDTs_Range,1)
            alpha_ALL = zeros(K_max,L,L);

            for Cell_index = 1:L
                fDTs = fDTs_Range(fDTsi,1) + (fDTs_Range(fDTsi,2)-fDTs_Range(fDTsi,1))*rand(K_Range(Cell_index),1);% alpha with range 0.005 to 0.05 uniformly
                for RSU_index =1:L
                    alpha_ALL(1:K_Range(Cell_index),Cell_index,RSU_index) = besselj(0,2*3.14*fDTs);
                end
            end    
        end
        for m = 1:length(Mrange)
            
           disp(['  [n = ' num2str(n) ', All = ' num2str(nbrOfSetups) ']'... 
               '    [m = ' num2str(m) ', All = ' num2str(length(Mrange)) ']'... 
                '  [fDTsi = ' num2str(fDTsi) ', All = ' num2str(length(fDTs_Range)) ']']);
            tic
            
            [R,H] = sys_functionComputeH(R_all(1:Mrange(m),1:Mrange(m),:,:,:),channelGainOverNoise,Mrange(m),nbrOfChannelRealizations,K_Range,L);
            [Hhat_MMSE,C,E_aging,tau_p_matrix,PHI_EstimatesError] = sys_functionChannelEstimates_Aging_b(R,H,nbrOfChannelRealizations,Mrange(m),K_Range,K_max,L,p,f,alpha_ALL);
    
            if fDTsi <= size(fDTs_Range,1)

                H_aging = zeros(Mrange(m),nbrOfChannelRealizations,K_max,L,L);
                for Cell_index = 1:L
                    for RSU_index = 1:L
                        for k_index = 1:K_Range(Cell_index)%H = [M x nbrOfRealizations x K x C x L]
                           H_aging(:,:,k_index,Cell_index,RSU_index) = alpha_ALL(k_index,Cell_index,RSU_index) .* Hhat_MMSE(:,:,k_index,Cell_index,RSU_index);
                        end
                    end
                end
                           
                
                [SE_MR] = functionComputeSE_UL_MR_MC_b(H_aging,E_aging,tau_c,tau_p_matrix,nbrOfChannelRealizations,Mrange(m),K_Range,K_max,L,p);
                sumSE_MR(m,n,fDTsi) = mean(sum(SE_MR,1));

            elseif fDTsi <= size(fDTs_Range,1) + 1
 
                [SE_MR] = functionComputeSE_UL_MR_MC_b(Hhat_MMSE,C,tau_c,tau_p_matrix,nbrOfChannelRealizations,Mrange(m),K_Range,K_max,L,p);
                sumSE_MR(m,n,fDTsi) = mean(sum(SE_MR,1));  

            else
                
                 [SE_MR] = functionComputeSE_UL_MR_MC_b(H,0.*C,tau_c,tau_p_matrix,nbrOfChannelRealizations,Mrange(m),K_Range,K_max,L,p);
                sumSE_MR(m,n,fDTsi) = mean(sum(SE_MR,1));  
            end
            toc
        end
	end

end




%% Plot the simulation results
figure
hold on;box on;
for fdtsi = 1:size(fDTs_Range,1)+2
    MR = squeeze(mean(sumSE_MR(:,:,fdtsi),2));
    hold on
    plot(Mrange,MR','.-','LineWidth',1,'MarkerSize',10);
    xlabel('Number of the antenna');
    ylabel('Average sum SE [bit/s/Hz/cell]');
    legend('fDTs=0.005~0.05','fDTs=0.1~0.2','fDTs=0.2~0.25','fDTs=0.25~0.3','fDTs=0.3~0.4','Current CSI','Perfect CSI');
    title('MR');
end

 