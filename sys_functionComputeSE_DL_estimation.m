function [SE_MR,SE_RZF,SE_MMMSE,SE_ZF,SE_SMMSE] = sys_functionComputeSE_DL_estimation(H,Hhat,C,R,tau_c,tau_p_matrix,nbrOfRealizations,K_Range,p,rho)
tic
disp('Beginning calculate DL-SE with estimation ......');


M = size(R,1);
L = size(R,5);
K_max = max(K_Range);

  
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
    
    prelogFactor(i,length(tau_c)) = (tau_c-tau_p_matrix(i,1))./(tau_c);
end


gain_MR = zeros(K_max,L,K_max);


gain2_MR = zeros(K_max,L,K_max);


signal_MR = zeros(K_max,L,nbrOfRealizations);


intraInterf_MR = zeros(K_max,L,nbrOfRealizations);


interInterf_MR = zeros(K_max,L);


if nargout > 1
    
    
    gain_RZF = zeros(K_max,L,K_max);
    
    
    gain2_RZF = zeros(K_max,L,K_max);
    
    
    signal_RZF = zeros(K_max,L,nbrOfRealizations);
    
    
    intraInterf_RZF = zeros(K_max,L,nbrOfRealizations);
    
    
    interInterf_RZF = zeros(K_max,L);
    
end


if nargout > 2
    
    
    gain_MMMSE = zeros(K_max,L,K_max);
    
    
    gain2_MMMSE = zeros(K_max,L,K_max);
    
    
    signal_MMMSE = zeros(K_max,L,nbrOfRealizations);
    
    
    intraInterf_MMMSE = zeros(K_max,L,nbrOfRealizations);
    
    
    interInterf_MMMSE = zeros(K_max,L);
    
end


if nargout > 3
    
    
    gain_ZF = zeros(K_max,L,K_max);
    
    
    gain2_ZF = zeros(K_max,L,K_max);
    
    
    signal_ZF = zeros(K_max,L,nbrOfRealizations);
    
    
    intraInterf_ZF = zeros(K_max,L,nbrOfRealizations);
    
    
    interInterf_ZF = zeros(K_max,L);
    
end


if nargout > 4
    
    
    gain_SMMSE = zeros(K_max,L,K_max);
    
    
    gain2_SMMSE = zeros(K_max,L,K_max);
    
    
    signal_SMMSE = zeros(K_max,L,nbrOfRealizations);
    
    
    intraInterf_SMMSE = zeros(K_max,L,nbrOfRealizations);
    
    
    interInterf_SMMSE = zeros(K_max,L);
    
end




for n = 1:nbrOfRealizations
    
    
    for j = 1:L
        
        
        K_j = K_Range(j);  
        
        
        Hhatallj = reshape(Hhat(:,n,1:K_j,:,j),[M K_j*L]);
        
        
        Hallj = reshape(H(:,n,1:K_j,:,j),[M K_j*L]);
        
        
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
                
                
                signal_MR(k,j,n) = abs(w'*H(:,n,k,j,j))^2;
                
                
                innerproductsAll = reshape(w'*Hallj,[K_j L]);
                
                
                interferenceIntra = Hallj(:,K_j*(j-1)+1:K_j*j)'*w;
                
                
                
                interInterf_MR(1:K_j,:) = interInterf_MR(1:K_j,:) + abs(innerproductsAll).^2/nbrOfRealizations;
                
                
                interInterf_MR(1:K_j,j) = interInterf_MR(1:K_j,j) - abs(interferenceIntra).^2/nbrOfRealizations;
                
                
                intraInterf_MR(1:K_j,j,n) = intraInterf_MR(1:K_j,j,n) + abs(interferenceIntra).^2;
                
                
                intraInterf_MR(k,j,n) = intraInterf_MR(k,j,n) - signal_MR(k,j,n);
                
                
                
                gain_MR(1:K_j,j,k) = gain_MR(1:K_j,j,k) + interferenceIntra/nbrOfRealizations;
                gain2_MR(1:K_j,j,k) = gain2_MR(1:K_j,j,k) + abs(interferenceIntra).^2/nbrOfRealizations;
                
                
                
                if nargout > 1
                    
                    
                    w = V_RZF(:,k)/norm(V_RZF(:,k));
                    
                    
                    signal_RZF(k,j,n) = abs(w'*H(:,n,k,j,j))^2;
                    
                    
                    innerproductsAll = reshape(w'*Hallj,[K_j L]);
                    
                    
                    interferenceIntra = Hallj(:,K_j*(j-1)+1:K_j*j)'*w;
                    
                    
                    
                    interInterf_RZF(1:K_j,:) = interInterf_RZF(1:K_j,:) + abs(innerproductsAll).^2/nbrOfRealizations;
                    
                    
                    interInterf_RZF(1:K_j,j) = interInterf_RZF(1:K_j,j) - abs(interferenceIntra).^2/nbrOfRealizations;
                    
                    
                    intraInterf_RZF(1:K_j,j,n) = intraInterf_RZF(1:K_j,j,n) + abs(interferenceIntra).^2;
                    
                    
                    intraInterf_RZF(k,j,n) = intraInterf_RZF(k,j,n) - signal_RZF(k,j,n);
                    
                    
                    
                    gain_RZF(1:K_j,j,k) = gain_RZF(1:K_j,j,k) + interferenceIntra/nbrOfRealizations;
                    gain2_RZF(1:K_j,j,k) = gain2_RZF(1:K_j,j,k) + abs(interferenceIntra).^2/nbrOfRealizations;
                    
                end
                
                
                
                if nargout > 2
                    
                    
                    w = V_MMMSE(:,k)/norm(V_MMMSE(:,k));
                    
                    
                    signal_MMMSE(k,j,n) = abs(w'*H(:,n,k,j,j))^2;
                    
                    
                    innerproductsAll = reshape(w'*Hallj,[K_j L]);
                    
                    
                    interferenceIntra = Hallj(:,K_j*(j-1)+1:K_j*j)'*w;
                    
                    
                    
                    interInterf_MMMSE(1:K_j,:) = interInterf_MMMSE(1:K_j,:) + abs(innerproductsAll).^2/nbrOfRealizations;
                    
                    
                    interInterf_MMMSE(1:K_j,j) = interInterf_MMMSE(1:K_j,j) - abs(interferenceIntra).^2/nbrOfRealizations;
                    
                    
                    intraInterf_MMMSE(1:K_j,j,n) = intraInterf_MMMSE(1:K_j,j,n) + abs(interferenceIntra).^2;
                    
                    
                    intraInterf_MMMSE(k,j,n) = intraInterf_MMMSE(k,j,n) - signal_MMMSE(k,j,n);
                    
                    
                    
                    gain_MMMSE(1:K_j,j,k) = gain_MMMSE(1:K_j,j,k) + interferenceIntra/nbrOfRealizations;
                    gain2_MMMSE(1:K_j,j,k) = gain2_MMMSE(1:K_j,j,k) + abs(interferenceIntra).^2/nbrOfRealizations;
                    
                end
                
                
                
                if nargout > 3
                    
                    
                    w = V_ZF(:,k)/norm(V_ZF(:,k));
                    
                    
                    signal_ZF(k,j,n) = abs(w'*H(:,n,k,j,j))^2;
                    
                    
                    innerproductsAll = reshape(w'*Hallj,[K_j L]);
                    
                    
                    interferenceIntra = Hallj(:,K_j*(j-1)+1:K_j*j)'*w;
                    
                    
                    
                    interInterf_ZF(1:K_j,:) = interInterf_ZF(1:K_j,:) + abs(innerproductsAll).^2/nbrOfRealizations;
                    
                    
                    interInterf_ZF(1:K_j,j) = interInterf_ZF(1:K_j,j) - abs(interferenceIntra).^2/nbrOfRealizations;
                    
                    
                    intraInterf_ZF(1:K_j,j,n) = intraInterf_ZF(1:K_j,j,n) + abs(interferenceIntra).^2;
                    
                    
                    intraInterf_ZF(k,j,n) = intraInterf_ZF(k,j,n) - signal_ZF(k,j,n);
                    
                    
                    
                    gain_ZF(1:K_j,j,k) = gain_ZF(1:K_j,j,k) + interferenceIntra/nbrOfRealizations;
                    gain2_ZF(1:K_j,j,k) = gain2_ZF(1:K_j,j,k) + abs(interferenceIntra).^2/nbrOfRealizations;
                    
                end
                
                
                
                if nargout > 4
                    
                    
                    w = V_SMMSE(:,k)/norm(V_SMMSE(:,k));
                    
                    
                    signal_SMMSE(k,j,n) = abs(w'*H(:,n,k,j,j))^2;
                    
                    
                    innerproductsAll = reshape(w'*Hallj,[K_j L]);
                    
                    
                    interferenceIntra = Hallj(:,K_j*(j-1)+1:K_j*j)'*w;
                    
                    
                    
                    interInterf_SMMSE(1:K_j,:) = interInterf_SMMSE(1:K_j,:) + abs(innerproductsAll).^2/nbrOfRealizations;
                    
                    
                    interInterf_SMMSE(1:K_j,j) = interInterf_SMMSE(1:K_j,j) - abs(interferenceIntra).^2/nbrOfRealizations;
                    
                    
                    intraInterf_SMMSE(1:K_j,j,n) = intraInterf_SMMSE(1:K_j,j,n) + abs(interferenceIntra).^2;
                    
                    
                    intraInterf_SMMSE(k,j,n) = intraInterf_SMMSE(k,j,n) - signal_SMMSE(k,j,n);
                    
                    
                    
                    gain_SMMSE(1:K_j,j,k) = gain_SMMSE(1:K_j,j,k) + interferenceIntra/nbrOfRealizations;
                    gain2_SMMSE(1:K_j,j,k) = gain2_SMMSE(1:K_j,j,k) + abs(interferenceIntra).^2/nbrOfRealizations;
                    
                end
                
            end
            
        end
        
    end
    
end



SE_MR = zeros(K_max,L,length(tau_c));
SE_ZF = zeros(K_max,L,length(tau_c));
SE_SMMSE = zeros(K_max,L,length(tau_c));
SE_RZF = zeros(K_max,L,length(tau_c));
SE_MMMSE = zeros(K_max,L,length(tau_c));




for j = 1:L
    
    K_j = K_Range(j);
    
    SE_MR_perfect(1:K_j,:) = mean(log2(1+(rho*signal_MR(1:K_j,:,:)) ./ (rho*intraInterf_MR(1:K_j,:,:) + repmat(rho*interInterf_MR(1:K_j,:),[1 1 nbrOfRealizations]) + 1)),3);

    if nargout > 1
        SE_RZF_perfect(1:K_j,:) = mean(log2(1+(rho*signal_RZF(1:K_j,:,:)) ./ (rho*intraInterf_RZF(1:K_j,:,:) + repmat(rho*interInterf_RZF(1:K_j,:),[1 1 nbrOfRealizations]) + 1)),3);
    end

    if nargout > 2
        SE_MMMSE_perfect(1:K_j,:) = mean(log2(1+(rho*signal_MMMSE(1:K_j,:,:)) ./ (rho*intraInterf_MMMSE(1:K_j,:,:) + repmat(rho*interInterf_MMMSE(1:K_j,:),[1 1 nbrOfRealizations]) + 1)),3);
    end

    if nargout > 3
        SE_ZF_perfect(1:K_j,:) = mean(log2(1+(rho*signal_ZF(1:K_j,:,:)) ./ (rho*intraInterf_ZF(1:K_j,:,:) + repmat(rho*interInterf_ZF(1:K_j,:),[1 1 nbrOfRealizations]) + 1)),3);
    end

    if nargout > 4
        SE_SMMSE_perfect(1:K_j,:) = mean(log2(1+(rho*signal_SMMSE(1:K_j,:,:)) ./ (rho*intraInterf_SMMSE(1:K_j,:,:) + repmat(rho*interInterf_SMMSE(1:K_j,:),[1 1 nbrOfRealizations]) + 1)),3);
    end
end



for n = 1:length(tau_c)
    
    for j = 1:L
        
        K_j = K_Range(j);
        
        SE_MR(1:K_j,j,n) = prelogFactor(j,n)*SE_MR_perfect(1:K_j,j) - log2(prod(1+rho*(tau_c(n)-tau_p_matrix(j,1))*(gain2_MR(1:K_j,j,1:K_j)-abs(gain_MR(1:K_j,j,1:K_j)).^2),3))/tau_c(n);

        if nargout > 1
            SE_RZF(1:K_j,j,n) = prelogFactor(j,n)*SE_RZF_perfect(1:K_j,j) - log2(prod(1+rho*(tau_c(n)-tau_p_matrix(j,1))*(gain2_RZF(1:K_j,j,1:K_j)-abs(gain_RZF(1:K_j,j,1:K_j)).^2),3))/tau_c(n);
        end

        if nargout > 2
            SE_MMMSE(1:K_j,j,n) = prelogFactor(j,n)*SE_MMMSE_perfect(1:K_j,j) - log2(prod(1+rho*(tau_c(n)-tau_p_matrix(j,1))*(gain2_MMMSE(1:K_j,j,1:K_j)-abs(gain_MMMSE(1:K_j,j,1:K_j)).^2),3))/tau_c(n);
        end

        if nargout > 3
            SE_ZF(1:K_j,j,n) = prelogFactor(j,n)*SE_ZF_perfect(1:K_j,j) - log2(prod(1+rho*(tau_c(n)-tau_p_matrix(j,1))*(gain2_ZF(1:K_j,j,1:K_j)-abs(gain_ZF(1:K_j,j,1:K_j)).^2),3))/tau_c(n);
        end

        if nargout > 4
            SE_SMMSE(1:K_j,j,n) = prelogFactor(j,n)*SE_SMMSE_perfect(1:K_j,j) - log2(prod(1+rho*(tau_c(n)-tau_p_matrix(j,1))*(gain2_SMMSE(1:K_j,j,1:K_j)-abs(gain_SMMSE(1:K_j,j,1:K_j)).^2),3))/tau_c(n);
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
toc