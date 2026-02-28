function R = functionRlocalscatteringApprox(M,theta,ASDdeg,antennaSpacing)

 

if  nargin < 4
    
    
    antennaSpacing = 1/2;
    
end



ASD = ASDdeg*pi/180; 




firstRow = zeros(M,1);



for column = 1:M
    
    
    distance = column-1;
    
    
    firstRow(column) = exp(1i*2*pi*antennaSpacing*sin(theta)*distance)*exp(-ASD^2/2 * ( 2*pi*antennaSpacing*cos(theta)*distance )^2);
    
end


R = toeplitz(firstRow);
