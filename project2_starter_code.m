a.	 Use a command like the following:
%Load in the data, replace C:\your_folder\ with the location of the
% data on your HDD:
cd ‘C:\your_folder\’

load Project2_data.mat

grid_loop = 2; %This is the column of data we will select, 
%it determines the boundary of the control volume 

%Compute the flow properties here such as Velocity, density, viscosity and
%p_infty



%Compute the direction vectors:
%Here we are computing the distance between each grid point:
x_direc = grid.x(2:end,grid_loop) - grid.x(1:end-1,grid_loop);
y_direc = grid.y(2:end,grid_loop) - grid.y(1:end-1,grid_loop);
%Find the length between each point
s_length = sqrt(x_direc.^2 + y_direc.^2); 
%Generate a cumulative sum which is the path distance to a specific point
%around the edge of the control volume:
s_total  = cumsum(s_length) ;

%Find the surface normals using the direction vectors:

%Find the midpoint of each line segment where the surface normal acts:


%Make a plot to confirm you did everything correctly:
%To get the correct plot scaling after you plot your data use: axis equal 


%Find the midpoint velocities and pressures:


%Perform the dot product of the velocity with the surface normal for each
%segment:


%Multiply the dot product result at each segment with the local x or y
%component to find the drag or lift:


%Compute the pressure terms:


%Perform the integration of the momentum flux and pressure terms:


%Sum the results to find lift and drag, normalize to get the coefficients:









