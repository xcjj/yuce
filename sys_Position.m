function [Line_x, Line_y] = sys_Position(RSU_index, road_Length,road_WidthPerLine,road_NumberLine,UE_LambdaPerLine,min_VE_Distance)



disp('Beginning sys_Position ......');
tic

road_Width = road_WidthPerLine * road_NumberLine;


massPoint = UE_LambdaPerLine*road_Length;
numbLinePoints = poissrnd(massPoint); 
line1_x=zeros(numbLinePoints,1);
i = 1;
while i<=numbLinePoints
    line1_x(i) = rand(1,1)*road_Length*1000;
    if(i>=2)
        for j=1:i-1
            if(abs(line1_x(i)-line1_x(j))<min_VE_Distance)
                i = i - 1;
                break;
            end
            
        end
    end
    i = i + 1;
end
line1_y = (road_WidthPerLine/2 + (1-1)*road_WidthPerLine)*ones(numbLinePoints,1);


massPoint = UE_LambdaPerLine*road_Length;
numbLinePoints = poissrnd(massPoint); 
line2_x=zeros(numbLinePoints,1);
i = 1;
while i<=numbLinePoints
    line2_x(i) = rand(1,1)*road_Length*1000;
    if(i>=2)
        for j=1:i-1
            if(abs(line2_x(i)-line2_x(j))<min_VE_Distance)
                i = i - 1;
                break;
            end
            
        end
    end
    i = i + 1;
end
line2_y = (road_WidthPerLine/2 + (2-1)*road_WidthPerLine)*ones(numbLinePoints,1);


massPoint = UE_LambdaPerLine*road_Length;
numbLinePoints = poissrnd(massPoint); 
line3_x=zeros(numbLinePoints,1);
i = 1;
while i<=numbLinePoints
    line3_x(i) = rand(1,1)*road_Length*1000;
    if(i>=2)
        for j=1:i-1
            if(abs(line3_x(i)-line3_x(j))<min_VE_Distance)
                i = i - 1;
                break;
            end
            
        end
    end
    i = i + 1;
end
line3_y = (road_WidthPerLine/2 + (3-1)*road_WidthPerLine)*ones(numbLinePoints,1);


massPoint = UE_LambdaPerLine*road_Length;
numbLinePoints = poissrnd(massPoint); 
line4_x=zeros(numbLinePoints,1);
i = 1;
while i<=numbLinePoints
    line4_x(i) = rand(1,1)*road_Length*1000;
    if(i>=2)
        for j=1:i-1
            if(abs(line4_x(i)-line4_x(j))<min_VE_Distance)
                i = i - 1;
                break;
            end
            
        end
    end
    i = i + 1;
end
line4_y = (road_WidthPerLine/2 + (4-1)*road_WidthPerLine)*ones(numbLinePoints,1);



massPoint = UE_LambdaPerLine*road_Length;
numbLinePoints = poissrnd(massPoint); 
line5_x=zeros(numbLinePoints,1);
i = 1;
while i<=numbLinePoints
    line5_x(i) = rand(1,1)*road_Length*1000;
    if(i>=2)
        for j=1:i-1
            if(abs(line5_x(i)-line5_x(j))<min_VE_Distance)
                i = i - 1;
                break;
            end
            
        end
    end
    i = i + 1;
end
line5_y = (road_WidthPerLine/2 + (5-1)*road_WidthPerLine)*ones(numbLinePoints,1);



massPoint = UE_LambdaPerLine*road_Length;
numbLinePoints = poissrnd(massPoint); 
line6_x=zeros(numbLinePoints,1);
i = 1;
while i<=numbLinePoints
    line6_x(i) = rand(1,1)*road_Length*1000;
    if(i>=2)
        for j=1:i-1
            if(abs(line6_x(i)-line6_x(j))<min_VE_Distance)
                i = i - 1;
                break;
            end
            
        end
    end
    i = i + 1;
end
line6_y = (road_WidthPerLine/2 + (6-1)*road_WidthPerLine)*ones(numbLinePoints,1);



Line_x = [line1_x;line2_x;line3_x;line4_x;line5_x;line6_x];
Line_y = [line1_y;line2_y;line3_y;line4_y;line5_y;line6_y];

if RSU_index <= 1
    figure
    
    plot([0,road_Length*1000],[0,0],'-b');hold on
    plot([0,road_Length*1000],[road_Width,road_Width],'-b');
    plot([0,0],[0,road_Width],'-b');
    plot([road_Length*1000,road_Length*1000],[0,road_Width],'-b');
    plot([road_Length*1000,road_Length*1000],[0,road_Width],'-b');

    
    plot([0,road_Length*1000],[road_WidthPerLine/2,road_WidthPerLine/2],'--g');
    plot([0,road_Length*1000],[road_WidthPerLine/2 + road_WidthPerLine,road_WidthPerLine/2 + road_WidthPerLine],'--g');
    plot([0,road_Length*1000],[road_WidthPerLine/2 + road_WidthPerLine*2,road_WidthPerLine/2 + road_WidthPerLine*2],'--g');
    plot([0,road_Length*1000],[road_WidthPerLine/2 + road_WidthPerLine*3,road_WidthPerLine/2 + road_WidthPerLine*3],'--g');

    
    plot(line1_x,line1_y,'.r');
    plot(line2_x,line2_y,'.r');
    plot(line3_x,line3_y,'.r');
    plot(line4_x,line4_y,'.r');
end

disp('Ending sys_Position ......');
toc
end
