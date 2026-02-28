function [SE_MR, SE_MMSE,SE_MR_vAging,SE_MMSE_vAging] = functionComputeSE_UL_MR_MC(Hhat,Hhat_aging,C,E,nbrOfRealizations,M,K_Range,K,L,p)
 
 
warning('off','all')
 
eyeM = eye(M);

 
C_totM = reshape(p*sum(sum(C(:,:,:,:,:),3),4),[M M L]);
E_totM = reshape(p*sum(sum(E(:,:,:,:,:),3),4),[M M L]);
 

 
SE_MR = zeros(K,L);
SE_MMSE = zeros(K,L);

SE_MR_vAging = zeros(K,L);
SE_MMSE_vAging = zeros(K,L);
 
for n = 1:nbrOfRealizations
    
     
    for j = 1:L
        K = K_Range(j);
         
        Hhatallj = reshape(Hhat(:,n,1:K,:,j),[M K*L]);
        Hhatallj_aging = reshape(Hhat_aging(:,n,1:K,:,j),[M K*L]);
         
        V_MR = Hhatallj(:,K*(j-1)+1:K*j);
        
        V_MMMSE = p*(p*(Hhatallj*Hhatallj')+C_totM(:,:,j)+eyeM)\V_MR;

        V_MR_aging = Hhatallj_aging(:,K*(j-1)+1:K*j);
        V_MMMSE_aging = p*(p*(Hhatallj_aging*Hhatallj_aging')+E_totM(:,:,j)+eyeM)\V_MR_aging;

         
        for k = 1:K
        
             
             
            v = V_MR(:,k);
            
             
            signal = p*abs(v'*Hhat_aging(:,n,k,j,j))^2;
            interfnoise = p*sum(abs(v'*Hhatallj_aging).^2) + v'*(E_totM(:,:,j)+eyeM)*v - signal;
            
             
             
 
            SE_MR(k,j) = SE_MR(k,j) + real(log2(1+signal/interfnoise))/nbrOfRealizations;

            

             
            v = V_MMMSE(:,k);
            
             
            signal = p*abs(v'*Hhat_aging(:,n,k,j,j))^2;
            interfnoise = p*sum(abs(v'*Hhatallj_aging).^2) + v'*(E_totM(:,:,j)+eyeM)*v - signal;
            
             
             
 
            SE_MMSE(k,j) = SE_MMSE(k,j) + real(log2(1+signal/interfnoise))/nbrOfRealizations;

             
             
            v = V_MR_aging(:,k);
            
             
            signal = p*abs(v'*Hhat_aging(:,n,k,j,j))^2;
            interfnoise = p*sum(abs(v'*Hhatallj_aging).^2) + v'*(E_totM(:,:,j)+eyeM)*v - signal;
            
             
             
            SE_MR_vAging(k,j) = SE_MR_vAging(k,j) + real(log2(1+signal/interfnoise))/nbrOfRealizations;



             
            v = V_MMMSE_aging(:,k);
            
             
            signal = p*abs(v'*Hhat_aging(:,n,k,j,j))^2;
            interfnoise = p*sum(abs(v'*Hhatallj_aging).^2) + v'*(E_totM(:,:,j)+eyeM)*v - signal;
            
             
             
            SE_MMSE_vAging(k,j) = SE_MMSE_vAging(k,j) + real(log2(1+signal/interfnoise))/nbrOfRealizations;

        end
        
    end
    
end

