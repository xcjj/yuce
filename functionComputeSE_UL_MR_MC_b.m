function [SE_MR] = functionComputeSE_UL_MR_MC_b(Hhat,C,tau_c,tau_p_matrix,nbrOfRealizations,M,K_Range,K,L,p)
 

eyeM = eye(M);


C_totM = reshape(p*sum(sum(C(:,:,:,:,:),3),4),[M M L]);


prelogFactor_matrix = (tau_c-tau_p_matrix)/tau_c;


SE_MR = zeros(K,L);


for n = 1:nbrOfRealizations
    
    
    for j = 1:L
        
        
        Hhatallj = reshape(Hhat(:,n,1:K_Range(j),:,j),[M K_Range(j)*L]);
        
        
        V_MR = Hhatallj(:,K_Range(j)*(j-1)+1:K_Range(j)*j);
        
        
        for k = 1:K_Range(j)
        
            
            v = V_MR(:,k);
            
            
            signal = p*abs(v'*Hhat(:,n,k,j,j))^2;
            interfnoise = p*sum(abs(v'*Hhatallj).^2) + v'*(C_totM(:,:,j)+eyeM)*v - signal;
            
            
            
            SE_MR(k,j) = SE_MR(k,j) + prelogFactor_matrix(j)*real(log2(1+signal/interfnoise))/nbrOfRealizations;


        end
        
    end
    
end

