function [RSUpositions] = sys_function_RSU_Pos(numberOfRSU,inter_RSU_Dis,RSU_Road_Distance,road_Width_perLine,road_NumberLine)

disp('Beginning calculate RSU positions ......');
tic

road_Width = road_Width_perLine * road_NumberLine;


RSU_Horizontal = [inter_RSU_Dis/2 : inter_RSU_Dis : numberOfRSU*inter_RSU_Dis-inter_RSU_Dis/2];
RSU_Vertical_up = repmat([road_Width + RSU_Road_Distance],[1,floor(numberOfRSU/2)]);
RSU_Vertical_down = repmat([-RSU_Road_Distance],[1,ceil(numberOfRSU/2)]);
RSU_Vertical = zeros(1,numberOfRSU);
RSU_Vertical(2:2:numberOfRSU) = RSU_Vertical_up;
RSU_Vertical(1:2:numberOfRSU) = RSU_Vertical_down;

RSUpositions = RSU_Horizontal(:) + 1i*RSU_Vertical(:);

toc