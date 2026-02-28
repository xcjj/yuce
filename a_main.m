% Sholud be careful cheak the logical of variable
close all; clearvars; clc;
tic

 
%% 
% RSU number
L = 1; 
L_Distribution_style = 1;
if L_Distribution_style == 2 
    if mod(L,2) == 0
    else
        error('If RSU distribution in two side, L need is even number......');
    end
end 
nbrOfSetups = 100;
% Number of channel realizations per setup
nbrOfChannelRealizations = 20;
% R systle, see sys_functionComputeR_channelGain.m
R_flag = 1; 
Mrange = [70 120 170]; 
fRange = [1];
% Maximum antenna number to convenient define matrix space
M_max = max(Mrange);
P_sample = 20;

past_m = 10;% time slot number on past to prediction, it 
%%
% Communication bandwidth
B = 20e6; 
% Noise figure at the BS (in dB)
noiseFigure = 7;
% Compute noise power
noiseVariancedBm = -174 + 10*log10(B) + noiseFigure;

f = 1;

p =100;

tau_c = 200;
    
%% Compute coordinates of the RSU and all VEs
road_Length = 1; %in km
road_WidthPerLine = 3.5; %in m
road_NumberLine = 4;
road_Width = road_WidthPerLine * road_NumberLine;

 
UE_LambdaPerLine = 3;  
v_Vehicle = 100; 
min_VE_Distance = 2.5*v_Vehicle/3.6; 
RSU_Dis_Road = 150; 
L_struct = struct; 
fDTs_Range = [0.05 0.05;0.1 0.1;0.2 0.2; 0.3 0.3; 0.4 0.4];
 
final_sum_rate = zeros(length(Mrange),nbrOfSetups,size(fDTs_Range,1));

for n = 1:nbrOfSetups

    for RSU_index = 1:L 
        [UE_posX, UE_posY] = sys_Position(RSU_index, road_Length,road_WidthPerLine,road_NumberLine,UE_LambdaPerLine,min_VE_Distance);
        % VE number according to sys_Position random generate 
        K_UE = length(UE_posX); 
        posUE_X_allRSU = UE_posX + (RSU_index-1)*road_Length*1000; 
        % The coordinates are displayed by complex form 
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
        % Set UE/RSU coordinates to L_struct form different UE number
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

    channelGainOverNoise = channelGaindB - noiseVariancedBm;
    
    
    for fDTs_i = 1:size(fDTs_Range,1)
        
        alpha_ALL = zeros(K_max,L,L);
        
        for Cell_index = 1:L
            fDTs = fDTs_Range(fDTs_i,1) + (fDTs_Range(fDTs_i,2)-fDTs_Range(fDTs_i,1))*rand(K_Range(Cell_index),1);% alpha with range 0.005 to 0.05 uniformly
            for RSU_index =1:L
                alpha_ALL(1:K_Range(Cell_index),Cell_index,RSU_index) = besselj(0,2*3.14*fDTs);
            end
        end

        for m = 1:length(Mrange)
            
            [R,H] = sys_functionComputeH(R_all(1:Mrange(m),1:Mrange(m),:,:,:),channelGainOverNoise,Mrange(m),nbrOfChannelRealizations,K_Range,L);
            [Hhat_MMSE,C_MMSE,E_Aging,tau_p_matrix,PHI_EstimatesError,yp] = sys_functionChannelEstimates_Aging(R,H,nbrOfChannelRealizations,Mrange(m),K_Range,K_max,L,p,f,alpha_ALL);

    
            N_p = zeros(Mrange(m),nbrOfChannelRealizations,K_max,L,L);
            for Cell_index = 1:L
                for RSU_index = 1:L
                    N_p(:,:,1:K_Range(Cell_index),Cell_index,RSU_index) = sqrt(0.5)*(randn(Mrange(m),nbrOfChannelRealizations,K_Range(Cell_index),1,1) + 1i*randn(Mrange(m),nbrOfChannelRealizations,K_Range(Cell_index),1,1));
                end
            end
            
            H_p = zeros(Mrange(m),nbrOfChannelRealizations,K_max,L,L,P_sample);
            for Cell_index = 1:L
                for RSU_index = 1:L
                    for k_index = 1:K_Range(Cell_index)
                        H_p(:,:,k_index,Cell_index,RSU_index,1) = Hhat_MMSE(:,:,k_index,Cell_index,RSU_index);
                        for p_index = 2:P_sample
                            alpha = alpha_ALL(k_index,Cell_index,RSU_index);
                            H_p(:,:,k_index,Cell_index,RSU_index,p_index) = alpha*H_p(:,:,k_index,Cell_index,RSU_index,p_index-1) + (sqrtm(R(:,:,k_index,Cell_index,RSU_index) - alpha^2*PHI_EstimatesError(:,:,k_index,Cell_index,RSU_index)))*N_p(:,:,k_index,Cell_index,RSU_index);
                        end
                    end
                end
            end
            
 
            N_yp = zeros(Mrange(m),nbrOfChannelRealizations,K_max,L,P_sample);
            for RSU_index = 1:L
                for p_index = 1:P_sample
                    N_yp(:,:,1:K_Range(Cell_index),RSU_index,p_index) = sqrt(0.5)*(randn(Mrange(m),nbrOfChannelRealizations,K_Range(Cell_index),1,1) + 1i*randn(Mrange(m),nbrOfChannelRealizations,K_Range(Cell_index),1,1));
                end
            end
            yp_p = zeros(Mrange(m),nbrOfChannelRealizations,K_max,L,P_sample);            
            for RSU_index = 1:L
                for p_index = 1:P_sample
                    yp_p(:,:,1:K_Range(RSU_index),RSU_index,p_index) = sum(H_p(:,:,1:K_Range(RSU_index),:,RSU_index,p_index),4) + N_yp(:,:,1:K_Range(RSU_index),RSU_index,p_index);
                end
            end

   
            A_u = zeros(past_m,past_m,K_max,L,L);        
            for Cell_index = 1:L
                for RSU_index = 1:L
                    for k_index = 1:K_Range(Cell_index)
                        for i = 1:past_m-1
                            A_u(1,1,k_index,Cell_index,RSU_index) = alpha_ALL(k_index,Cell_index,RSU_index);
                            A_u(i+1,i,k_index,Cell_index,RSU_index) = 1;
                        end
                    end
                end
            end

            hsbu_n_n = zeros(Mrange(m)*past_m,nbrOfChannelRealizations,K_max,L,L);
            for Cell_index = 1:L
                for RSU_index = 1:L
                    for k_index = 1:K_Range(Cell_index)
                        M_i = 1;
                        hsbu_n_n(1:Mrange(m)*M_i,:,k_index,Cell_index,RSU_index) = H_p(:,:,k_index,Cell_index,RSU_index,past_m);
                        for m_i = (past_m-1):-1:1 %(past_m-1):-1:1
                            M_i = M_i + 1;
                            hsbu_n_n(1:Mrange(m)*M_i,:,k_index,Cell_index,RSU_index) = [hsbu_n_n(1:Mrange(m)*(M_i-1),:,k_index,Cell_index,RSU_index); H_p(:,:,k_index,Cell_index,RSU_index,m_i)];  
                        end
                    end
                end
            end
 
            psbu_n_n = zeros(Mrange(m)*past_m,Mrange(m)*past_m,K_max,L,L);
            for Cell_index = 1:L
                for RSU_index = 1:L
                    for k_index = 1:K_Range(Cell_index)
                    	psbu_n_n(:,:,k_index,Cell_index,RSU_index) = hsbu_n_n(:,:,k_index,Cell_index,RSU_index) * hsbu_n_n(:,:,k_index,Cell_index,RSU_index)';  
                    end
                end
            end            
            
            I_past_m = eye(past_m);
            I_first_line = I_past_m(1,:);
        
            c_kron = kron(I_first_line,eye(Mrange(m)));
       
            Q_w = zeros(Mrange(m)*past_m,Mrange(m)*past_m); 
   
            Qv = eye(Mrange(m)*past_m);
            
 
            h_hat = zeros(Mrange(m)*past_m,nbrOfChannelRealizations,K_max,L,L);
            p_hat = zeros(Mrange(m)*past_m,Mrange(m)*past_m,K_max,L,L);
            for Cell_index = 1:L
                for RSU_index = 1:L
                    for k_index = 1:K_Range(Cell_index) 
                        for ii = P_sample-past_m :-1:1  

                            % = mM x n
                            hsu_n_n_1 =  kron(A_u(:,:,k_index,Cell_index,RSU_index),eye(Mrange(m))) * hsbu_n_n(:,:,k_index,Cell_index,RSU_index);
                            % = mM x mM
                            psu_n_n_1 = kron(A_u(:,:,k_index,Cell_index,RSU_index),eye(Mrange(m))) * psbu_n_n(:,:,k_index,Cell_index,RSU_index) * kron(A_u(:,:,k_index,Cell_index,RSU_index),eye(Mrange(m)))' + Q_w;
                            % = mM x M
                            k_gain_p = psu_n_n_1 * c_kron' / (c_kron * psu_n_n_1 * c_kron' + c_kron * Qv * c_kron');
                            % = mM x n
                            hsu_n_n = hsu_n_n_1 + k_gain_p * (yp_p(:,:,k_index,RSU_index,ii) - (c_kron*hsu_n_n_1)); 
                            % = mM x mM
                            psu_n_n = (eye(Mrange(m)*past_m) - (k_gain_p*c_kron)) * psu_n_n_1;
                            
                            hsbu_n_n(:,:,k_index,Cell_index,RSU_index) = hsu_n_n;
                                                        
                        end
              
                        h_hat(:,:,k_index,Cell_index,RSU_index) = hsu_n_n;
                        p_hat(:,:,k_index,Cell_index,RSU_index) = psu_n_n;
                    end
                end
            end
            
 
            H_prediction = zeros(Mrange(m),nbrOfChannelRealizations,K_max,L,L);
            C_p = zeros(Mrange(m),Mrange(m),K_max,L,L);
            for Cell_index = 1:L
                for RSU_index = 1:L
                    for k_index = 1:K_Range(Cell_index)
                        H_prediction(:,:,k_index,Cell_index,RSU_index) = c_kron*h_hat(:,:,k_index,Cell_index,RSU_index);
                        C_p(:,:,k_index,Cell_index,RSU_index) = c_kron * p_hat(:,:,k_index,Cell_index,RSU_index) * c_kron';
                    end
                end
            end

            % SE_MR = [k_index,RSU_index]
            [SE_MR] = functionComputeSE_UL_MR_MC(H_prediction,C_p,tau_c,tau_p_matrix,nbrOfChannelRealizations,Mrange(m),K_Range,K_max,L,p);            
            
            final_sum_rate(m,n,fDTs_i) = mean(sum(SE_MR,1));
            
            H_aging = zeros(Mrange(m),nbrOfChannelRealizations,K_max,L,L);
            for Cell_index = 1:L
                for RSU_index = 1:L
                    for k_index = 1:K_Range(Cell_index)%H = [M x nbrOfRealizations x K x C x L]
                       H_aging(:,:,k_index,Cell_index,RSU_index) = alpha_ALL(k_index,Cell_index,RSU_index) .* Hhat_MMSE(:,:,k_index,Cell_index,RSU_index);
                    end
                end
            end

           [SE_MR_aging] = functionComputeSE_UL_MR_MC(H_aging,E_Aging,tau_c,tau_p_matrix,nbrOfChannelRealizations,Mrange(m),K_Range,K_max,L,p);            
           final_sum_rate_aging(m,n,fDTs_i) = mean(sum(SE_MR_aging,1)); 
        end    
        
    end
    
	
end

%% Plot the simulation results
figure
hold on;box on;
for fdtsi = 1:size(fDTs_Range,1)
    MR = squeeze(mean(final_sum_rate(:,:,fdtsi),2));
    MR_aging = squeeze(mean(final_sum_rate_aging(:,:,fdtsi),2));
    hold on
    plot(Mrange,MR','*-','LineWidth',1,'MarkerSize',10);hold on
    plot(Mrange,MR_aging','.-','LineWidth',1,'MarkerSize',10);
    xlabel('Number of the antenna');
    ylabel('Average sum SE [bit/s/Hz/cell]');
    legend('fDTs=0.05','Aging','fDTs=0.1','Aging','fDTs=0.2','Aging','fDTs=0.3','Aging','fDTs=0.4','Aging');
    title('MR');
end
