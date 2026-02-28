function [SE_MR, SE_MMSE,SE_MR_vAging,SE_MMMSE_vAging] = functionComputeSE_DL_MR_MC(Hhat,Hhat_aging,H_varying,C,E,nbrOfRealizations,M,K_Range,K,L,p,rho)
 
eyeM = eye(M);
warning('off','all')
 
C_totM = reshape(p*sum(sum(C(:,:,:,:,:),3),4),[M M L]);
E_totM = reshape(p*sum(sum(E(:,:,:,:,:),3),4),[M M L]);
 
 

signal_MR  = zeros(K,L);
signal_MMMSE  = zeros(K,L);  
interf_MMMSE =  zeros(K,L);
interf_MR =  zeros(K,L); 

signal_MR_vAging  = zeros(K,L);
signal_MMMSE_vAging  = zeros(K,L);  
interf_MMMSE_vAging =  zeros(K,L);
interf_MR_vAging =  zeros(K,L); 

 
for n = 1:nbrOfRealizations
    
     
    for j = 1:L

        K = K_Range(j);
        
 
         
         
        H_varying_allj = reshape(H_varying(:,n,1:K,:,j),[M K*L]);

        Hhatallj = reshape(Hhat(:,n,1:K,:,j),[M K*L]);
        Hhatallj_aging = reshape(Hhat_aging(:,n,1:K,:,j),[M K*L]);
         
        V_MR = Hhatallj(:,K*(j-1)+1:K*j);
        
        V_MMMSE = (p*(Hhatallj*Hhatallj')+C_totM(:,:,j)+eyeM)\(p*V_MR);

        V_MR_aging = Hhatallj_aging(:,K*(j-1)+1:K*j);
        V_MMMSE_aging = (p*(Hhatallj_aging*Hhatallj_aging')+E_totM(:,:,j)+eyeM)\(p*V_MR_aging);


 
         
        for k = 1:K
            
             
             
            w = V_MR(:,k)/norm(V_MR(:,k));

            signal_MR(k,j) = signal_MR(k,j) + (w'*Hhat_aging(:,n,k,j,j))/nbrOfRealizations;
            interf_MR(1:K,:) = interf_MR(1:K,:) + rho*reshape(abs(w'*H_varying_allj).^2,[K L])/nbrOfRealizations;

            w = V_MMMSE(:,k)/norm(V_MMMSE(:,k));
                    
             
             
            signal_MMMSE(k,j) = signal_MMMSE(k,j) + (w'*Hhat_aging(:,n,k,j,j))/nbrOfRealizations;
            interf_MMMSE(1:K,:) = interf_MMMSE(1:K,:) + rho*reshape(abs(w'*H_varying_allj).^2,[K L])/nbrOfRealizations;
                    

 
             
                  
            w = V_MR_aging(:,k)/norm(V_MR_aging(:,k));

            signal_MR_vAging(k,j) = signal_MR_vAging(k,j) + (w'*Hhat_aging(:,n,k,j,j))/nbrOfRealizations;
            interf_MR_vAging(1:K,:) = interf_MR_vAging(1:K,:) + rho*reshape(abs(w'*H_varying_allj).^2,[K L])/nbrOfRealizations;

            w = V_MMMSE_aging(:,k)/norm(V_MMMSE_aging(:,k));
                    
             
             
            signal_MMMSE_vAging(k,j) = signal_MMMSE_vAging(k,j) + (w'*Hhat_aging(:,n,k,j,j))/nbrOfRealizations;
            interf_MMMSE_vAging(1:K,:) = interf_MMMSE_vAging(1:K,:) + rho*reshape(abs(w'*H_varying_allj).^2,[K L])/nbrOfRealizations;
                  
        end
        
    end
    
end
 
 
SE_MR = real(log2(1+(rho*abs(signal_MR).^2) ./ (interf_MR - rho*abs(signal_MR).^2 + 1)));
SE_MMSE = real(log2(1+(rho*abs(signal_MMMSE).^2) ./ (interf_MMMSE - rho*abs(signal_MMMSE).^2 + 1)));

SE_MR_vAging = real(log2(1+(rho*abs(signal_MR_vAging).^2) ./ (interf_MR_vAging - rho*abs(signal_MR_vAging).^2 + 1)));
SE_MMMSE_vAging = real(log2(1+(rho*abs(signal_MMMSE_vAging).^2) ./ (interf_MMMSE_vAging - rho*abs(signal_MMMSE_vAging).^2 + 1)));


 
