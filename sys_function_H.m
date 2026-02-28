function [R,H] = sys_function_H(R,channelGainOverNoise,nbrOfChannelRealizations,K_Range)




K_max = max(K_Range);
M = size(R,1);
L = size(R,5);


for j = 1:L
    K_j = K_Range(j);
    for l = 1:L
        R(:,:,K_j+1:end,j,l) = 0;
    end
end


H = randn(M,nbrOfChannelRealizations,K_max,L,L)+1i*randn(M,nbrOfChannelRealizations,K_max,L,L);



for j = 1:L
	
	for l = 1:L
        
        for k = 1:K_max
            
            if channelGainOverNoise(k,j,l)>-Inf
                
                
                betas = 10^(channelGainOverNoise(k,j,l)/10); 
                
                
                R(:,:,k,j,l) = betas * R(:,:,k,j,l);
                
                
                
                if (R(1,1,k,j,l) ~= 0)
                    Rsqrt = sqrtm(R(:,:,k,j,l));
                else
                    Rsqrt=zeros(M);
                end
                
                
                
                H(:,:,k,j,l) = sqrt(0.5)*Rsqrt*H(:,:,k,j,l);
            else
                R(:,:,k,j,l) = 0;
                H(:,:,k,j,l) = 0;                
            end
        end
	end
end 























































































































































