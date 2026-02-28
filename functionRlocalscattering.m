function R = functionRlocalscattering(M,theta,ASDdeg,antennaSpacing,distribution)

 


if  nargin < 4
    
    
    antennaSpacing = 1/2;
    
end


if nargin<5
    distribution = 'Gaussian';
end



ASD = ASDdeg*pi/180;




firstRow = zeros(M,1);



for column = 1:M
    
    
    distance = antennaSpacing*(column-1);
    
    
    
    if strcmp(distribution,'Gaussian')
        
        
        F = @(Delta)exp(1i*2*pi*distance*sin(theta+Delta)).*exp(-Delta.^2/(2*ASD^2))/(sqrt(2*pi)*ASD);
        
        
        firstRow(column) = integral(F,-20*ASD,20*ASD);
        
        
    
    elseif strcmp(distribution,'Uniform')
        
        
        limits = sqrt(3)*ASD;
        
        
        F = @(Delta)exp(1i*2*pi*distance*sin(theta+Delta))/(2*limits);
        
        
        firstRow(column) = integral(F,-limits,limits);
        
        
    
    elseif strcmp(distribution,'Laplace')
        
        
        LaplaceScale = ASD/sqrt(2);
        
        
        F = @(Delta)exp(1i*2*pi*distance*sin(theta+Delta)).*exp(-abs(Delta)/LaplaceScale)/(2*LaplaceScale);
        
        
        firstRow(column) = integral(F,-20*ASD,20*ASD);
        
    end
    
end


R = toeplitz(firstRow);
