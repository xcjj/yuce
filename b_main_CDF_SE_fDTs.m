close all; clearvars; clc;
tic

 
% RSU number
L = 5; 
L_Distribution_style = 2;
 
% Number of setups with randomly generated statistics
nbrOfSetups = 500;
% Number of channel realizations per setup
nbrOfChannelRealizations = 100;
% R systle, see sys_functionComputeR_channelGain.m
R_flag = 2;
% Antenna number range, this value should large more K_max to guarantee the
% performance of mMIMO
% Mrange = 20:20:100;
Mrange = [100];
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
 
N_number = 1;  
N_number_total = 1;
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
    

    NN = 0;
    N_number = N_number_total ;       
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

        NN = 0;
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
                        for k_index = 1:K_Range(Cell_index) 
                           H_aging(:,:,k_index,Cell_index,RSU_index) = alpha_ALL(k_index,Cell_index,RSU_index) .* Hhat_MMSE(:,:,k_index,Cell_index,RSU_index);
                        end
                    end
                end
                
                [SE_MR] = functionComputeSE_UL_MR_MC_b(H_aging,E_aging,tau_c,tau_p_matrix,nbrOfChannelRealizations,Mrange(m),K_Range,K_max,L,p);
                
                for RSU_index = 1:L
                    for k_index = 1:K_max
                        if SE_MR(k_index,RSU_index) > 0
                            userSE_MR(N_number,fDTsi) = SE_MR(k_index,RSU_index);
                            N_number = N_number + 1;
                            NN = NN + 1;
                        end
                    end
                end
 
            elseif fDTsi <= size(fDTs_Range,1) + 1
                [SE_MR] = functionComputeSE_UL_MR_MC_b(Hhat_MMSE,C,tau_c,tau_p_matrix,nbrOfChannelRealizations,Mrange(m),K_Range,K_max,L,p);
                
                for RSU_index = 1:L
                    for k_index = 1:K_max
                        if SE_MR(k_index,RSU_index) > 0
                            userSE_MR(N_number,fDTsi) = SE_MR(k_index,RSU_index);
                            N_number = N_number + 1;
                            NN = NN + 1;
                        end
                    end
                end
            else
                [SE_MR] = functionComputeSE_UL_MR_MC_b(H,0.*C,tau_c,tau_p_matrix,nbrOfChannelRealizations,Mrange(m),K_Range,K_max,L,p);
                
                for RSU_index = 1:L
                    for k_index = 1:K_max
                        if SE_MR(k_index,RSU_index) > 0
                            userSE_MR(N_number,fDTsi) = SE_MR(k_index,RSU_index);
                            N_number = N_number + 1;
                            NN = NN + 1;
                        end
                    end
                end

            end
            
            toc
        end
        N_number = 1 + size(userSE_MR,1) - NN; 
	end
      N_number_total = N_number_total + NN; 
end

%%
CDFnumbers = linspace(0,1,size(userSE_MR,1));
figure
hold on;box on;


for fdtsi = 1:size(fDTs_Range,1)+2 
    plot(sort(userSE_MR(:,fdtsi)),CDFnumbers,'-','LineWidth',1);hold on
end

xlabel('User SE [bit/s/Hz/cell]');
ylabel('CDF');
legend('fDTs=0.005~0.05','fDTs=0.1~0.2','fDTs=0.2~0.25','fDTs=0.25~0.3','fDTs=0.3~0.4','Current CSI','Perfect CSI');
title('MR');




%%
figure;hold on; box on;grid on  
CDFnumbers = linspace(0,1,size(userSE_MR,1));
 
[x,y] = ecdf(sort(userSE_MR(:,7)));
p1 = plot(y,x,'k'); hold on
A_temp = interp1(x,y,[0:0.2:1]);
p1 = plot(A_temp,[0:0.2:1],'k+','LineWidth',1);

[x,y] = ecdf(sort(userSE_MR(:,6)));
plot(y,x,'k'); hold on
A_temp = interp1(x,y,[0:0.2:1]);
p2 = plot(A_temp,[0:0.2:1],'kx','LineWidth',1);

[x,y] = ecdf(sort(userSE_MR(:,1)));
plot(y,x,'k'); hold on
A_temp = interp1(x,y,[0:0.2:1]);
p3 = plot(A_temp,[0:0.2:1],'ko','LineWidth',1);

[x,y] = ecdf(sort(userSE_MR(:,2)));
plot(y,x,'k'); hold on
A_temp = interp1(x,y,[0:0.2:1]);
p4 = plot(A_temp,[0:0.2:1],'kv','LineWidth',1);

[x,y] = ecdf(sort(userSE_MR(:,3)));
plot(y,x,'k'); hold on
A_temp = interp1(x,y,[0:0.2:1]);
p5 = plot(A_temp,[0:0.2:1],'ks','LineWidth',1);

[x,y] = ecdf(sort(userSE_MR(:,4)));
plot(y,x,'k'); hold on
A_temp = interp1(x,y,[0:0.2:1]);
p6 = plot(A_temp,[0:0.2:1],'k^','LineWidth',1);

[x,y] = ecdf(sort(userSE_MR(:,5)));
plot(y,x,'k'); hold on
A_temp = interp1(x,y,[0:0.2:1]);
p7 = plot(A_temp,[0:0.2:1],'k*','LineWidth',1);
 
  
 
p1 = plot(NaN,NaN,'k+',NaN,NaN,'kx',NaN,NaN,'ok',NaN,NaN,'vk',NaN,NaN,'sk',NaN,NaN,'^k',NaN,NaN,'*k');
leg1 = legend(p1,'$\mathbf{C}=\mathbf{E}=\mathbf{0}$','$\rho=1$',...
    '$f_DT_s \sim U[0.005,0.05]$',...
    '$f_DT_s \sim U[0.1,0.2]$',...
    '$f_DT_s \sim U[0.2,0.25]$',...
    '$f_DT_s \sim U[0.25,0.3]$',...
    '$f_DT_s \sim U[0.3,0.4]$','Location','NorthEast','Interpreter','Latex','FontName','Times new roman'); 

 
ax = gca;
ax.FontSize = 16;  
ax.FontName = 'Times new roman';  
ax.XAxis.Color = 'k';
ax.YAxis.Color = 'k';
xlabel('VUE SE (bit/s/Hz)','FontName','Times new roman');
ylabel('CDF','FontName','Times new roman');
xlim([0 15])



