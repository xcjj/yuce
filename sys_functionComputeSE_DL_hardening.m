function [SE_MR,SE_RZF,SE_MMMSE,SE_ZF,SE_SMMSE] = sys_functionComputeSE_DL_hardening(H,Hhat,C,R,tau_c,tau_p_matrix,nbrOfRealizations,K_Range,p,rho)
 
M = size(R,1);
L = size(R,5);
K_max = max(K_Range);
warning('off')
 
 

eyeM = eye(M);

if nargout > 2


    C_totM = reshape(p*sum(sum(C,3),4),[M M L]);
end


if nargout>4
    
    CR_totS = zeros(M,M,L);
    
    for j = 1:L
        CR_totS(:,:,j) = p*(sum(C(:,:,:,j,j),3)+sum(sum(R(:,:,:,[1:j-1 j+1:end],j),3),4));
    end
    
end


prelogFactor = zeros(L,length(tau_c));

for i = 1:L
    for j = 1:length(tau_c)
        
        prelogFactor(i,j) = (tau_c-tau_p_matrix(i,1))./(tau_c);
    end
end


signal_MR = zeros(K_max,L);

if nargout > 1
    signal_RZF = zeros(K_max,L);
end

if nargout > 2
    signal_MMMSE = zeros(K_max,L);
end

if nargout > 3
    signal_ZF = zeros(K_max,L);
end

if nargout > 4
    signal_SMMSE = zeros(K_max,L);
end



interf_MR = zeros(K_max,L);

if nargout > 1
    interf_RZF = zeros(K_max,L);
end

if nargout > 2
    interf_MMMSE = zeros(K_max,L);
end

if nargout > 3
    interf_ZF = zeros(K_max,L);
end

if nargout > 4
    interf_SMMSE = zeros(K_max,L);
end




for n = 1:nbrOfRealizations
    
    
    for j = 1:L
        
        
        K_j = K_Range(j);
        
        
        Hallj = reshape(H(:,n,1:K_j,:,j),[M K_j*L]);
        
        
        Hhatallj = reshape(Hhat(:,n,1:K_j,:,j),[M K_j*L]);
        
        
        V_MR = Hhatallj(:,K_j*(j-1)+1:K_j*j);
        
        if nargout > 1 
            V_RZF = p*V_MR/(p*(V_MR'*V_MR)+eye(K_j));
        end
        
        if nargout > 2 
            V_MMMSE = p*(p*(Hhatallj*Hhatallj')+C_totM(:,:,j)+eyeM)\V_MR;
        end
        
        if nargout > 3 
            V_ZF = V_MR/(V_MR'*V_MR+1e-12*eye(K_j));
        end
        
        if nargout > 4 
            V_SMMSE = p*(p*(V_MR*V_MR')+CR_totS(:,:,j)+eyeM)\V_MR;
        end
        
        
        
        for k = 1:K_j
            
            if norm(V_MR(:,k))>0
                
                
                w = V_MR(:,k)/norm(V_MR(:,k));
                
                
                
                signal_MR(k,j) = signal_MR(k,j) + (w'*H(:,n,k,j,j))/nbrOfRealizations;
                interf_MR(1:K_j,:) = interf_MR(1:K_j,:) + rho*reshape(abs(w'*Hallj).^2,[K_j L])/nbrOfRealizations;
                
                
                
                if nargout > 1
                    
                    
                    w = V_RZF(:,k)/norm(V_RZF(:,k));
                    
                    
                    
                    signal_RZF(k,j) = signal_RZF(k,j) + (w'*H(:,n,k,j,j))/nbrOfRealizations;
                    interf_RZF(1:K_j,:) = interf_RZF(1:K_j,:) + rho*reshape(abs(w'*Hallj).^2,[K_j L])/nbrOfRealizations;
                    
                end
                
                
                
                if nargout > 2
                    
                    
                    w = V_MMMSE(:,k)/norm(V_MMMSE(:,k));
                    
                    
                    
                    signal_MMMSE(k,j) = signal_MMMSE(k,j) + (w'*H(:,n,k,j,j))/nbrOfRealizations;
                    interf_MMMSE(1:K_j,:) = interf_MMMSE(1:K_j,:) + rho*reshape(abs(w'*Hallj).^2,[K_j L])/nbrOfRealizations;
                    
                end
                
                
                
                if nargout > 3
                    
                    
                    w = V_ZF(:,k)/norm(V_ZF(:,k));
                    
                    
                    
                    signal_ZF(k,j) = signal_ZF(k,j) + (w'*H(:,n,k,j,j))/nbrOfRealizations;
                    interf_ZF(1:K_j,:) = interf_ZF(1:K_j,:) + rho*reshape(abs(w'*Hallj).^2,[K_j L])/nbrOfRealizations;
                    
                end
                
                
                
                if nargout > 4
                    
                    
                    w = V_SMMSE(:,k)/norm(V_SMMSE(:,k));
                    
                    
                    
                    signal_SMMSE(k,j) = signal_SMMSE(k,j) + (w'*H(:,n,k,j,j))/nbrOfRealizations;
                    interf_SMMSE(1:K_j,:) = interf_SMMSE(1:K_j,:) + rho*reshape(abs(w'*Hallj).^2,[K_j L])/nbrOfRealizations;
                    
                end
                
            end
            
        end
        
    end
    
end



SE_MR = zeros(K_max,L,length(tau_c));

if nargout > 1
    SE_RZF = zeros(K_max,L,length(tau_c));
end

if nargout > 2
    SE_MMMSE = zeros(K_max,L,length(tau_c));
end

if nargout > 3
    SE_ZF = zeros(K_max,L,length(tau_c));
end

if nargout > 4
    SE_SMMSE = zeros(K_max,L,length(tau_c));
end




    
for n = 1:length(tau_c)
    
    for j = 1:L
        
        K_j = K_Range(j);
        
        
        SE_MR(1:K_j,j,n) = prelogFactor(j,n)*real(log2(1+(rho*abs(signal_MR(1:K_j,j)).^2) ./ (interf_MR(1:K_j,j) - rho*abs(signal_MR(1:K_j,j)).^2 + 1)));

        if nargout > 1
            SE_RZF(1:K_j,j,n) = prelogFactor(j,n)*real(log2(1+(rho*abs(signal_RZF(1:K_j,j)).^2) ./ (interf_RZF(1:K_j,j) - rho*abs(signal_RZF(1:K_j,j)).^2 + 1)));
        end

        if nargout > 2
            SE_MMMSE(1:K_j,j,n) = prelogFactor(j,n)*real(log2(1+(rho*abs(signal_MMMSE(1:K_j,j)).^2) ./ (interf_MMMSE(1:K_j,j) - rho*abs(signal_MMMSE(1:K_j,j)).^2 +1)));
        end

        if nargout > 3
            SE_ZF(1:K_j,j,n) = prelogFactor(j,n)*real(log2(1+(rho*abs(signal_ZF(1:K_j,j)).^2) ./ (interf_ZF(1:K_j,j) - rho*abs(signal_ZF(1:K_j,j)).^2 + 1)));
        end

        if nargout > 4
            SE_SMMSE(1:K_j,j,n) = prelogFactor(j,n)*real(log2(1+(rho*abs(signal_SMMSE(1:K_j,j)).^2) ./ (interf_SMMSE(1:K_j,j) - rho*abs(signal_SMMSE(1:K_j,j)).^2 + 1)));
        end

    end
end




SE_MR(SE_MR<0) = 0;

if nargout > 1
    SE_RZF(SE_RZF<0) = 0;
end

if nargout > 2
    SE_MMMSE(SE_MMMSE<0) = 0;
end

if nargout > 3
    SE_ZF(SE_ZF<0) = 0;
end

if nargout > 4
    SE_SMMSE(SE_SMMSE<0) = 0;
end


