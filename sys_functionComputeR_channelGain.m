function [R_all,channelGaindB] = sys_functionComputeR_channelGain(L_struct, K_Range, K_max, M_max, L, R_flag)
tic
disp('Beginning sys_functionComputeR_channelGain ......');
    

    

RSU_H = 35;



constantTerm = -34.53;


alpha_PL = 3.8;


sigma_sf = 10;


antennaSpacing = 1/2; 


ASDdeg = 15;


channelGaindB = zeros(K_max,L,L);

R_all = zeros(M_max,M_max,K_max,L,L);
    

for Cell_index = 1:L

    
    pox_UE_Cell_index = L_struct.UEpositions(1:K_Range(Cell_index),Cell_index);

    
    for RSU_index = 1:L

        
        RSU_pos_RSUindex = L_struct.RSUpositions(RSU_index,1);

        
        dis_Cell_UE_RSUindex = abs(RSU_pos_RSUindex - pox_UE_Cell_index);

        
        dis_Prop_Cell_UE_RSUindex = sqrt(RSU_H^2+dis_Cell_UE_RSUindex.^2);

        
        

        
        channelGaindB(1:K_Range(Cell_index),Cell_index,RSU_index) = constantTerm - alpha_PL*10*log10(dis_Prop_Cell_UE_RSUindex);
        shadowing = sigma_sf*randn(K_Range(Cell_index),1,1);
        channelGaindB(1:K_Range(Cell_index),Cell_index,RSU_index) = channelGaindB(1:K_Range(Cell_index),Cell_index,RSU_index) + shadowing;

        
        for k_index = 1:K_Range(Cell_index)

            angle_UE_RSU = angle(pox_UE_Cell_index(k_index,1) - RSU_pos_RSUindex);

            
            
            
            
            
            

            if R_flag == 1
                
                
                R_all(:,:,k_index,Cell_index,RSU_index) = functionRlocalscattering(M_max,angle_UE_RSU,ASDdeg,antennaSpacing);
            elseif R_flag == 2
                
                R_all(:,:,k_index,Cell_index,RSU_index) = functionRlocalscatteringApprox(M_max,angle_UE_RSU,ASDdeg,antennaSpacing);
            elseif R_flag == 3
                
                r = 0.5;
                
                R_all(:,:,k_index,Cell_index,RSU_index) = toeplitz((r*exp(1i*angle_UE_RSU)).^(0:M_max-1));
            elseif R_flag == 4
                
                R_all(:,:,k_index,Cell_index,RSU_index) = eye(M_max);
            else
                disp('R_flag input error ......');
                return;
            end

        end

    end

end
    
    
toc
disp('Ending sys_functionComputeR_channelGain ......');
end


