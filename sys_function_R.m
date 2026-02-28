function [R,channelGaindB,K_Range] = sys_function_R(M,UEpositions,RSUpositions,R_flag,ASDdeg,antennaSpacing)

disp('Beginning calculate R ......');
tic


alpha = 3.8;



constantTerm = -34.53;


sigma_sf = 10;


RSU_h = 35;

L = size(UEpositions,2);
K_Range = zeros(L,1);

for j = 1:L
    
    K_Range(j,1) = find(UEpositions(:,j), 1, 'last' );
end

K_max = max(K_Range);


channelGaindB = zeros(K_max,L,L);
R = zeros(M,M,K_max,L,L);


for l = 1:L

    K_l = K_Range(l);
    
    
    for j = 1:L
                
        
        UE_data_dis = abs(UEpositions(1:K_l,l) - RSUpositions(j));
        
        
        proDisj = sqrt(UE_data_dis.^2 + RSU_h^2);
        
        
        channelGaindB(1:K_l,l,j) = constantTerm - alpha*10*log10(proDisj);
        
        
        for k = 1:K_l
            
            
            angleRSUj = angle(UEpositions(k,l) - RSUpositions(j));
            
            if R_flag == 1
                
                
                R(:,:,k,l,j) = functionRlocalscattering(M,angleRSUj,ASDdeg,antennaSpacing);
            elseif R_flag == 2
                
                R(:,:,k,l,j) = functionRlocalscatteringApprox(M,angleRSUj,ASDdeg,antennaSpacing);
            elseif R_flag == 3
                
                r = 0.5;
                
                R(:,:,k,l,j) = toeplitz((r*exp(1i*angleRSUj)).^(0:M-1));
            elseif R_flag == 4
                
                R(:,:,k,l,j) = eye(M);
            else
                disp('R_flag input error ......');
                return;
            end            
            
        end
    end
    
    
    for k = 1:K_l
        
        
        shadowing = sigma_sf*randn(1,1,L);
        channelGainShadowing = channelGaindB(k,l,:) + shadowing;
        
        
        
        while channelGainShadowing(l) < max(channelGainShadowing)
            
            
            
            shadowing = sigma_sf*randn(1,1,L);
            channelGainShadowing = channelGaindB(k,l,:) + shadowing;
            
        end
        
        
        channelGaindB(k,l,:) = channelGainShadowing;
    
    end
end

toc
