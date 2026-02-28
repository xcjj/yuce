function [Hhat_MMSE,C_MMSE,tau_p_matrix,PHI_EstimatesError,yp,Hhat_EW_MMSE,C_EW_MMSE,Hhat_LS,C_LS] = sys_functionChannelEstimates(R,H,nbrOfRealizations,K_Range,p,f)         
 
M = size(R,1);
L = size(R,5);
K_max = max(K_Range);

 


pilotPattern = zeros(L,1);

if f == 1
    pilotPattern = ones(L,1);
elseif f == 2 
    pilotPattern(1:2:L) = 1;
    pilotPattern(2:2:L) = 2;
elseif f==3 
	pilotPattern(1:3:L) = 1;
    pilotPattern(2:3:L) = 2;
    pilotPattern(3:3:L) = 3;
end


eyeM = eye(M);


Np = sqrt(0.5)*(randn(M,nbrOfRealizations,K_max,L,f) + 1i*randn(M,nbrOfRealizations,K_max,L,f));


for f_index = 1:f
	for j = 1:L
        if isempty(Np(:,:,K_Range(j)+1:end,j,f_index))
        else
        Np(:,:,K_Range(j)+1:end,j,f_index) = 0; 
        end
	end
end


Hhat_MMSE = zeros(M,nbrOfRealizations,K_max,L,L);


C_MMSE = zeros(M,M,K_max,L,L);

PHI_EstimatesError = zeros(M,M,K_max,L,L);


if nargout >= 6
    
    Hhat_EW_MMSE = zeros(M,nbrOfRealizations,K_max,L,L);

    
    C_EW_MMSE = zeros(M,M,K_max,L,L);
end


if nargout >= 8
    
    Hhat_LS = zeros(M,nbrOfRealizations,K_max,L,L);

    
    C_LS = zeros(M,M,K_max,L,L);
end


tau_p_matrix = zeros(L,1);


for j = 1:L
    
    
    tau_p_matrix(j,1) = f*K_Range(j);
    
    
    tau_p = tau_p_matrix(j,1);
    
    K_j = K_Range(j);
    
    for g = 1:f
        
        
        groupMembers = find(g==pilotPattern)';
        
        
        
        yp = sqrt(p)*tau_p*sum(H(:,:,:,g==pilotPattern,j),4) + sqrt(tau_p)*Np(:,:,:,j,g);
      
        
        for k = 1:K_j
            
            
            PsiInv = (p*tau_p*sum(R(:,:,k,g==pilotPattern,j),4) + eyeM);
            
            
            if nargout >= 6
                
                PsiInvDiag = diag(PsiInv);
            end
            
            
            for l = groupMembers
                
                
                
                RPsi = R(:,:,k,l,j) / PsiInv;
                Hhat_MMSE(:,:,k,l,j) = sqrt(p)*RPsi*yp(:,:,k);
                
                
                PHI_EstimatesError(:,:,k,l,j) = p*tau_p*RPsi*R(:,:,k,l,j);

                C_MMSE(:,:,k,l,j) = R(:,:,k,l,j) - PHI_EstimatesError(:,:,k,l,j);
                
                
                
                if nargout >= 6
                    
                    
                    A_EW_MMSE = diag(sqrt(p)*diag(R(:,:,k,l,j)) ./ PsiInvDiag);
                    Hhat_EW_MMSE(:,:,k,l,j) = A_EW_MMSE*yp(:,:,k);

                    
                    
                    productAR = A_EW_MMSE * R(:,:,k,l,j);

                    C_EW_MMSE(:,:,k,l,j) = R(:,:,k,l,j) - (productAR + productAR') * sqrt(p)*tau_p + tau_p*A_EW_MMSE*PsiInv*A_EW_MMSE';
                end
                
                
                
                if nargout >= 8 
                    
                    
                    A_LS = 1/(sqrt(p)*tau_p);
                    Hhat_LS(:,:,k,l,j) = A_LS*yp(:,:,k);

                    
                    
                    productAR = A_LS * R(:,:,k,l,j);

                    C_LS(:,:,k,l,j) = R(:,:,k,l,j) - (productAR + productAR') * sqrt(p)*tau_p + tau_p*A_LS*PsiInv*A_LS';

                end
            end
            
        end

    end
    
end


