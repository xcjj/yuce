function [R_betas,H] = sys_functionComputeH(R,channelGainOverNoise,M,nbrOfChannelRealizations,K_Range,L)

K_max = max(K_Range);


H = zeros(M,nbrOfChannelRealizations,K_max,L,L);


R_betas = zeros(M,M,K_max,L,L);


betas = zeros(K_max,L,L);
    

    
for Cell_index = 1:L
    
    
    H_uncorrelatedRealizations = (randn(M,nbrOfChannelRealizations,K_Range(Cell_index),L,L)+1i*randn(M,nbrOfChannelRealizations,K_Range(Cell_index),L,L));  

    
    
    for RSU_index = 1:L

        for k_index = 1:K_Range(Cell_index)

            
            if channelGainOverNoise(k_index,Cell_index,RSU_index)>-Inf
                
                betas(k_index,Cell_index,RSU_index) = 10^(channelGainOverNoise(k_index,Cell_index,RSU_index)/10);
                
                R_betas(:,:,k_index,Cell_index,RSU_index) = betas(k_index,Cell_index,RSU_index) * R(:,:,k_index,Cell_index,RSU_index);
                
                Rsqrt = sqrtm(R_betas(:,:,k_index,Cell_index,RSU_index));
                
                
                H(:,:,k_index,Cell_index,RSU_index) = sqrt(0.5)*Rsqrt*H_uncorrelatedRealizations(:,:,k_index,Cell_index,RSU_index);
            else
                betas(k_index,Cell_index,RSU_index) = 0;
                R_betas(:,:,k_index,Cell_index,RSU_index) = 0;
                H(:,:,k_index,Cell_index,RSU_index) = 0;
            end
        end
    end
end

end

