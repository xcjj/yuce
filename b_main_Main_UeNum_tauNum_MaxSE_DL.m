clc
clear all
close all

%This value is true, the UE number is equal each cell
debug_flag = 0;

%%
%Select number of setups with random user locations
nbrOfSetups = 1000;

%Select the number of setups with random UE locations
nbrOfRealizations = 100;

%Number of RSUs and Cells
numberOfBS = 5;

%The cover range of an RSU in m.
inter_BS_Dis = 1732;

%The distance between RSU with road in m
BS_Road_Distance = 35;

%The road width per line
road_Width_perLine = 4;

%Road line number
road_NumberLine = 6;

%The density of VEs in VE/m/line
UE_lambdaPerLine_vehicle_Per_m = 0.02;

%Vehicle speed in km/h and m/s
v_kmh = 120; v_ms = v_kmh/3.6;

%Average inter-vehicle distance according to TR 36.885 --> cite liangle
% min_VE_Distance = 2*v_ms;
min_VE_Distance = 10;

%When debug_flag=1, making the UE number is equally
K_same = 200;

%Number of antennas per RSU
M_Range = [60 100];

%1.Exact/2.approximate/3.exponential/4.uncorrelated
R_flag = 2;

%Angular standard deviation in the local scattering model in degrees
ASDdeg = 15;

%Define the antenna spacing in number of wavelengths (measured by wavelength)
antennaSpacing = 1/2;

%% Propagation parameters
%Communication bandwidth
B = 20e6;

%Total uplink transmit power per UE (mW)
p = 100;

%Total downlink transmit power per UE (mW)
rho = 100;

%Noise figure at the BS (in dB)
noiseFigure = 7;

%Compute noise power
noiseVariancedBm = -174 + 10*log10(B) + noiseFigure;

%Select length of coherence block for first plot
tau_c = 300;

%Define the range of pilot reuse factors
% fRange = [1 2 3];
fRange = [1 2];
%%



%% 
%Since the vehicle positions are randomly generation, the scale_K_Range can
%expression the density of VE, i.e., D value  
scale_K_Range = [0.05:0.05:0.4 0.5:0.1:1]; 
krange = zeros(numberOfBS,length(scale_K_Range));

sumSE_MR = zeros(length(scale_K_Range),length(fRange),nbrOfSetups,length(M_Range));
sumSE_RZF = zeros(length(scale_K_Range),length(fRange),nbrOfSetups,length(M_Range));
sumSE_MMMSE = zeros(length(scale_K_Range),length(fRange),nbrOfSetups,length(M_Range));
sumSE_ZF = zeros(length(scale_K_Range),length(fRange),nbrOfSetups,length(M_Range));
sumSE_SMMSE = zeros(length(scale_K_Range),length(fRange),nbrOfSetups,length(M_Range));  

for n = 1:nbrOfSetups
    
    %Calculate RSU positions
    [RSUpositions] = sys_function_RSU_Pos(numberOfBS,inter_BS_Dis,BS_Road_Distance,road_Width_perLine,road_NumberLine);

    %Calculate UE positions ans be saved according to rule
    [UEpositions] = sys_function_UE_Pos(RSUpositions,numberOfBS,inter_BS_Dis,road_Width_perLine,road_NumberLine,UE_lambdaPerLine_vehicle_Per_m,min_VE_Distance,K_same);

    
    %When debug is true, the UEs number each cell are setted as equal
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


	%Output simulation progress
    disp([num2str(n) ' setups out of ' num2str(nbrOfSetups)]);
    
    for M_i = 1:length(M_Range)
        disp([num2str(M_i) ' setups out of ' num2str(length(M_Range))]);

        M = M_Range(M_i);
        
        %Compute R matrix
        [R_all,channelGaindB,K_Range] = sys_function_R(M,UEpositions,RSUpositions,R_flag,ASDdeg,antennaSpacing);

        %Compute the normalized average channel gain, where the normalization
        %is based on the noise power
        channelGainOverNoise = zeros(size(channelGaindB));

        %Without UE's position can not be calculated
        for c_index = 1:numberOfBS
            K_c = K_Range(c_index);
            for rsu_index = 1:numberOfBS
                channelGainOverNoise(1:K_c,c_index,rsu_index) = channelGaindB(1:K_c,c_index,rsu_index) - noiseVariancedBm;
            end
        end

        %Shows the position of UEs and RSUs
%         if debug_flag == 1
%             for i = 1:numberOfBS
%                 plot(UEpositions(1:K_Range(i),i),'.');
%                 hold on
%                 plot(RSUpositions(i),'*');
%                 for k = 1:K_Range(i)
%                     plot([real(UEpositions(k,i)),real(RSUpositions(i))],[imag(UEpositions(k,i)),imag(RSUpositions(i))],'-');
%                 end
%             end
%         end

        %Go through all UEs number in x-axis
        for m = 1:length(scale_K_Range)

            %Output simulation progress
            disp([num2str(m) ' UE numbers out of ' num2str(length(scale_K_Range))]);

            %Go through all pilot reuse factor
            for s = 1:length(fRange)

                %Extract pilot reuse factor
                f = fRange(s);

                %Find the UE number in each scale_K_Range
                krange(:,m) = round(scale_K_Range(m)*K_Range);

                %The max number of each cell in whole network
                kmax = max(krange(:,m));

                %Calculate R and H according to each krange
                [R,H] = sys_function_H(R_all(:,:,1:kmax,:,:),channelGainOverNoise(1:kmax,:,:),nbrOfRealizations,krange(:,m));

                %Channel estimate 
                [Hhat_MMSE,C_MMSE,tau_p_matrix] = sys_functionChannelEstimates(R,H,nbrOfRealizations,krange(:,m),p,f);

                %Calculate the SE with sys_functionComputeSE_DL_hardening
                [SE_MR,SE_RZF,SE_MMMSE,SE_ZF,SE_SMMSE] = sys_functionComputeSE_DL_hardening(H,Hhat_MMSE,C_MMSE,R,tau_c,tau_p_matrix,nbrOfRealizations,krange(:,m),p,rho);            
 

                %[SE_MR,SE_RZF,SE_MMMSE,SE_ZF,SE_SMMSE] = functionComputeSE_UL(Hhat_MMSE,C_MMSE,R,tau_c,tau_p_matrix,nbrOfRealizations,krange(:,m),p);
 
                SE_MR(isnan(SE_MR))=0;
                SE_RZF(isnan(SE_RZF))=0;
                SE_MMMSE(isnan(SE_MMMSE))=0;
                SE_ZF(isnan(SE_ZF))=0;
                SE_SMMSE(isnan(SE_SMMSE))=0;

                %Calculate the SE with sys_functionComputeSE_DL_estimation
                %[SE_MR,SE_RZF,SE_MMMSE,SE_ZF,SE_SMMSE] = sys_functionComputeSE_DL_estimation(H,Hhat_MMSE,C_MMSE,R,tau_c,tau_p_matrix,nbrOfRealizations,krange(:,m),p,rho);

                %Save calculate results
                sumSE_MR(m,s,n,M_i) = mean(sum(SE_MR,1));
                sumSE_RZF(m,s,n,M_i) = mean(sum(SE_RZF,1));
                sumSE_MMMSE(m,s,n,M_i) = mean(sum(SE_MMMSE,1));
                sumSE_ZF(m,s,n,M_i) = mean(sum(SE_ZF,1));
                sumSE_SMMSE(m,s,n,M_i) = mean(sum(SE_SMMSE,1));     

                %Save calculate results
                %sumSE_hardening_MR(m,s,n,M_i) = mean(sum(SE_hardening_MR,1));
                %sumSE_hardening_RZF(m,s,n,M_i) = mean(sum(SE_hardening_RZF,1));
                %sumSE_hardening_MMMSE(m,s,n,M_i) = mean(sum(SE_hardening_MMMSE,1));
                %sumSE_hardening_ZF(m,s,n,M_i) = mean(sum(SE_hardening_ZF,1));
                %sumSE_hardening_SMMSE(m,s,n,M_i) = mean(sum(SE_hardening_SMMSE,1));     
            end
        end
    end
end

%%
D = UE_lambdaPerLine_vehicle_Per_m;
% Plot the simulation results
    
for s = 1:length(fRange)

    f = fRange(s);
    figure;

    for M_i = 1:length(M_Range)
        hold on; box on;

        plot(scale_K_Range*D,mean(sumSE_MMMSE(:,f,:,M_i),3),'rd-','LineWidth',2);
        plot(scale_K_Range*D,mean(sumSE_SMMSE(:,f,:,M_i),3),'c^-','LineWidth',2);
        plot(scale_K_Range*D,mean(sumSE_RZF(:,f,:,M_i),3),'b>-','LineWidth',2);
        plot(scale_K_Range*D,mean(sumSE_ZF(:,f,:,M_i),3),'kv-','LineWidth',2);
        plot(scale_K_Range*D,mean(sumSE_MR(:,f,:,M_i),3),'g<-','LineWidth',2);

        xlabel('Vehicle Density','Interpreter','Latex');
        ylabel('Average SE [bit/s/Hz]','Interpreter','Latex');
        legend('MMMSE','SMMSE','RZF','ZF','MR','Location','NorthWest','Interpreter','Latex');

        if tau_c == 200
            if(f==1)
                title('M=80/120,f=1,tau_c = 200,estimate');
            elseif(f==2)
                title('M=80/120,f=2,tau_c = 200,estimate'); 
            elseif(f==3)
                title('M=80/120,f=3,tau_c = 200,estimate');
            end
        elseif tau_c == 400
            if(f==1)
                title('M=80/120,f=1,tau_c = 400,estimate');
            elseif(f==2)
                title('M=80/120,f=2,tau_c = 400,estimate'); 
            elseif(f==3)
                title('M=80/120,f=3,tau_c = 400,estimate');
            end
        end
    end
end

 
