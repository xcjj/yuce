function [Hhat_MMSE,C_MMSE,E_MMSE,tau_p_matrix,PHI_EstimatesError,yp,Hhat_EW_MMSE,C_EW_MMSE,Hhat_LS,C_LS] = sys_functionChannelEstimates_Aging_b(R,H,nbrOfRealizations,M,K_Range,K_max,L,p,f,alpha)         


 


pilotPattern = zeros(L,1);

if f == 1
    pilotPattern = ones(L,1);
elseif f == 2 
    for i = 1:L
        if mod(i,2) == 0
            pilotPattern(i,1) = 2;
        else
            pilotPattern(i,1) = 1;
        end
    end
end


eyeM = eye(M);


Np = zeros(M,nbrOfRealizations,K_max,L,f);

for f_index = 1:f
    for RSU_index = 1:L
        Np(:,:,1:K_Range(RSU_index),RSU_index,f_index) = sqrt(0.5)*(randn(M,nbrOfRealizations,K_Range(RSU_index),1,1) + 1i*randn(M,nbrOfRealizations,K_Range(RSU_index),1,1));
    end
end




Hhat_MMSE = zeros(M,nbrOfRealizations,K_max,L,L);


C_MMSE = zeros(M,M,K_max,L,L);
E_MMSE = zeros(M,M,K_max,L,L);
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

yp = zeros(M,nbrOfRealizations,K_max,L);

for RSU_index = 1:L
    
    
    tau_p_matrix(RSU_index,1) = f*K_Range(RSU_index);
    tau_p = tau_p_matrix(RSU_index,1);

    
    for g = 1:f
        
        
        groupMembers = find(g==pilotPattern)';
        
        
        
        yp(:,:,1:K_Range(RSU_index),RSU_index) = sqrt(p)*tau_p*sum(H(:,:,1:K_Range(RSU_index),g==pilotPattern,RSU_index),4) + sqrt(tau_p)*Np(:,:,1:K_Range(RSU_index),RSU_index,g);
      
        
        for k = 1:K_Range(RSU_index)
            
            
            PsiInv = (p*tau_p*sum(R(:,:,k,g==pilotPattern,RSU_index),4) + eyeM);
            
            
            if nargout >= 6
                
                PsiInvDiag = diag(PsiInv);
            end
            
            
            for l = groupMembers
                
                
                
                
                RPsi = R(:,:,k,l,RSU_index) / PsiInv;
                Hhat_MMSE(:,:,k,l,RSU_index) = sqrt(p)*RPsi*yp(:,:,k,RSU_index);
                
                
               
                PHI_EstimatesError(:,:,k,l,RSU_index) = p*tau_p*RPsi*R(:,:,k,l,RSU_index);
                                
                E_MMSE(:,:,k,l,RSU_index) = R(:,:,k,l,RSU_index) - alpha(k,l,RSU_index)^2*PHI_EstimatesError(:,:,k,l,RSU_index);
                
                C_MMSE(:,:,k,l,RSU_index) = R(:,:,k,l,RSU_index) - PHI_EstimatesError(:,:,k,l,RSU_index);
                
                if nargout >= 6
                    
                    
                    A_EW_MMSE = diag(sqrt(p)*diag(R(:,:,k,l,RSU_index)) ./ PsiInvDiag);
                    Hhat_EW_MMSE(:,:,k,l,RSU_index) = A_EW_MMSE*yp(:,:,k,RSU_index);

                    
                    
                    productAR = A_EW_MMSE * R(:,:,k,l,RSU_index);

                    C_EW_MMSE(:,:,k,l,RSU_index) = R(:,:,k,l,RSU_index) - (productAR + productAR') * sqrt(p)*tau_p + tau_p*A_EW_MMSE*PsiInv*A_EW_MMSE';
                end
                
                
                
                if nargout >= 8 
                    
                    
                    A_LS = 1/(sqrt(p)*tau_p);
                    Hhat_LS(:,:,k,l,RSU_index) = A_LS*yp(:,:,k,RSU_index);

                    
                    
                    productAR = A_LS * R(:,:,k,l,RSU_index);

                    C_LS(:,:,k,l,RSU_index) = R(:,:,k,l,RSU_index) - (productAR + productAR') * sqrt(p)*tau_p + tau_p*A_LS*PsiInv*A_LS';

                end
            end
            
        end

    end
    
end


