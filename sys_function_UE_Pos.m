function [UEpositions_maxtrix] = sys_function_UE_Pos(RSUpositions,numberOfRSU,inter_RSU_Dis,road_Width_perLine,road_NumberLine,UE_lambdaPerLine_vehicle_Per_m,min_VE_Distance)
disp('Beginning calculate UE positions ......');
tic

road_Width = road_Width_perLine * road_NumberLine;

road_Length = real(RSUpositions(numberOfRSU)) + inter_RSU_Dis/2;


massUEpoint = road_Length * UE_lambdaPerLine_vehicle_Per_m;
numLinePoint = poissrnd(massUEpoint);
line1_x=zeros(numLinePoint,1);
i = 1;
while i<=numLinePoint
    line1_x(i) = rand(1,1)*road_Length;
    if(i>=2)
        for j=1:i-1
            if(abs(line1_x(i)-line1_x(j)) < min_VE_Distance)
                i = i - 1;
                break;
            end
            
        end
    end
    i = i + 1;
end
line1_y = (road_Width_perLine/2 + (1-1)*road_Width_perLine)*ones(numLinePoint,1);


massUEpoint = road_Length * UE_lambdaPerLine_vehicle_Per_m;
numLinePoint = poissrnd(massUEpoint);
line2_x=zeros(numLinePoint,1);
i = 1;
while i<=numLinePoint
    line2_x(i) = rand(1,1)*road_Length;
    if(i>=2)
        for j=1:i-1
            if(abs(line2_x(i)-line2_x(j)) < min_VE_Distance)
                i = i - 1;
                break;
            end
            
        end
    end
    i = i + 1;
end
line2_y = (road_Width_perLine/2 + (2-1)*road_Width_perLine)*ones(numLinePoint,1);


massUEpoint = road_Length * UE_lambdaPerLine_vehicle_Per_m;
numLinePoint = poissrnd(massUEpoint);
line3_x=zeros(numLinePoint,1);
i = 1;
while i<=numLinePoint
    line3_x(i) = rand(1,1)*road_Length;
    if(i>=2)
        for j=1:i-1
            if(abs(line3_x(i)-line3_x(j)) < min_VE_Distance)
                i = i - 1;
                break;
            end
            
        end
    end
    i = i + 1;
end
line3_y = (road_Width_perLine/2 + (3-1)*road_Width_perLine)*ones(numLinePoint,1);


massUEpoint = road_Length * UE_lambdaPerLine_vehicle_Per_m;
numLinePoint = poissrnd(massUEpoint);
line4_x=zeros(numLinePoint,1);
i = 1;
while i<=numLinePoint
    line4_x(i) = rand(1,1)*road_Length;
    if(i>=2)
        for j=1:i-1
            if(abs(line4_x(i)-line4_x(j)) < min_VE_Distance)
                i = i - 1;
                break;
            end
            
        end
    end
    i = i + 1;
end
line4_y = (road_Width_perLine/2 + (4-1)*road_Width_perLine)*ones(numLinePoint,1);


massUEpoint = road_Length * UE_lambdaPerLine_vehicle_Per_m;
numLinePoint = poissrnd(massUEpoint);
line5_x=zeros(numLinePoint,1);
i = 1;
while i<=numLinePoint
    line5_x(i) = rand(1,1)*road_Length;
    if(i>=2)
        for j=1:i-1
            if(abs(line5_x(i)-line5_x(j)) < min_VE_Distance)
                i = i - 1;
                break;
            end
            
        end
    end
    i = i + 1;
end
line5_y = (road_Width_perLine/2 + (5-1)*road_Width_perLine)*ones(numLinePoint,1);


massUEpoint = road_Length * UE_lambdaPerLine_vehicle_Per_m;
numLinePoint = poissrnd(massUEpoint);
line6_x=zeros(numLinePoint,1);
i = 1;
while i<=numLinePoint
    line6_x(i) = rand(1,1)*road_Length;
    if(i>=2)
        for j=1:i-1
            if(abs(line6_x(i)-line6_x(j)) < min_VE_Distance)
                i = i - 1;
                break;
            end
            
        end
    end
    i = i + 1;
end
line6_y = (road_Width_perLine/2 + (6-1)*road_Width_perLine)*ones(numLinePoint,1);


Line_x = [line1_x;line2_x;line3_x;line4_x;line5_x;line6_x];
Line_y = [line1_y;line2_y;line3_y;line4_y;line5_y;line6_y];

UEpositions = Line_x + 1i*Line_y;





for k = 1:size(UEpositions)

    [~,j] = min(abs(UEpositions(k) - RSUpositions(:)));
    
    index(k) = j;
end

for j = 1:size(RSUpositions)
    
	indexi = find(index == j);
    
    UEpositions_maxtrix(1:size(indexi,2),j) = UEpositions(indexi);
end

toc
