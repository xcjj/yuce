function [SE_MR,SE_RZF,SE_MMMSE,SE_ZF,SE_SMMSE] = functionComputeSE_UL(Hhat,C,R,tau_c,tau_p_matrix,nbrOfRealizations,K_Range,p)

 

M = size(R,1);
L = size(R,5);

K_max = max(K_Range);

K = K_max;



eyeM = eye(M);














prelogFactor = (tau_c-tau_p_matrix)/tau_c;


SE_MR = zeros(K,L);

if nargout > 1
    SE_RZF = zeros(K,L);
end

if nargout > 2
    SE_MMMSE = zeros(K,L);
    
    
    C_totM = reshape(p*sum(sum(C,3),4),[M M L]);
    
end

if nargout > 3
    SE_ZF = zeros(K,L);
end

if nargout > 4
    SE_SMMSE = zeros(K,L);
    
    
    CR_totS = zeros(M,M,L);
    
    for j = 1:L
        CR_totS(:,:,j) = p*(sum(C(:,:,:,j,j),3)+sum(sum(R(:,:,:,[1:j-1 j+1:end],j),3),4));
    end
end




for n = 1:nbrOfRealizations
    
    
    for j = 1:L
        K_j = K_Range(j); 
        
        Hhatallj = reshape(Hhat(:,n,1:K_j,:,j),[M K_j*L]);
        
        
        V_MR = Hhatallj(:,K_j*(j-1)+1:K_j*j);
        
        if nargout > 1 
            V_RZF = (p*V_MR)/(p*(V_MR'*V_MR)+eye(K_j));
        end
        
        if nargout > 2 
            V_MMMSE = (p*(Hhatallj*Hhatallj')+C_totM(:,:,j)+eyeM)\(p*V_MR);
        end
        
        if nargout > 3 
            V_ZF = V_MR/(V_MR'*V_MR+1e-12*eye(K_j));
        end
        
        if nargout > 4 
            V_SMMSE = (p*(V_MR*V_MR')+CR_totS(:,:,j)+eyeM)\(p*V_MR);
        end
        
        
        
        for k = 1:K_j
            
            
            v = V_MR(:,k); 
            
            
            numerator = p*abs(v'*Hhat(:,n,k,j,j))^2;
            denominator = p*sum(abs(v'*Hhatallj).^2) + v'*(C_totM(:,:,j)+eyeM)*v - numerator;
            
            
            SE_MR(k,j) = SE_MR(k,j) + prelogFactor(j,1)*real(log2(1+numerator/denominator))/nbrOfRealizations;
            
            
            
            if nargout > 3
                
                v = V_ZF(:,k); 
                
                
                numerator = p*abs(v'*Hhat(:,n,k,j,j))^2;
                denominator = p*sum(abs(v'*Hhatallj).^2) + v'*(C_totM(:,:,j)+eyeM)*v - numerator;
                
                
                SE_ZF(k,j) = SE_ZF(k,j) + prelogFactor(j,1)*real(log2(1+numerator/denominator))/nbrOfRealizations;
                
            end
            
            
            
            if nargout > 1
                
                v = V_RZF(:,k); 
                
                
                numerator = p*abs(v'*Hhat(:,n,k,j,j))^2;
                denominator = p*sum(abs(v'*Hhatallj).^2) + v'*(C_totM(:,:,j)+eyeM)*v - numerator;
                
                
                SE_RZF(k,j) = SE_RZF(k,j) + prelogFactor(j,1)*real(log2(1+numerator/denominator))/nbrOfRealizations;
                
            end
            
            
            
            if nargout > 4
                
                v = V_SMMSE(:,k); 
                
                
                numerator = p*abs(v'*Hhat(:,n,k,j,j))^2;
                denominator = p*sum(abs(v'*Hhatallj).^2) + v'*(C_totM(:,:,j)+eyeM)*v - numerator;
                
                
                SE_SMMSE(k,j) = SE_SMMSE(k,j) + prelogFactor(j,1)*real(log2(1+numerator/denominator))/nbrOfRealizations;
                
            end
            
            
            
            if nargout > 2
                
                v = V_MMMSE(:,k); 
                
                
                numerator = p*abs(v'*Hhat(:,n,k,j,j))^2;
                denominator = p*sum(abs(v'*Hhatallj).^2) + v'*(C_totM(:,:,j)+eyeM)*v - numerator;
                
                
                SE_MMMSE(k,j) = SE_MMMSE(k,j) + prelogFactor(j,1)*real(log2(1+numerator/denominator))/nbrOfRealizations;
                
            end
            
        end
        
    end
    
end


