%%AERSP311 - Project 2: Control-volume lift and drag
%%Francesco Brenna & Ethan Georgoff
%This script and Project2_data.mat need to be in the same folder before
%running this script.

clear; clc; close all;

%% Load data
script_folder = fileparts(mfilename('fullpath'));
if isempty(script_folder)
    script_folder = pwd;
end
load(fullfile(script_folder,'Project2_data.mat'),'grid','flow');

%% 1. Calculate freestream properties
Re = double(flow.Re);                               % Reynolds number
M = flow.Mach;                                      % Mach number
alpha = double(flow.alpha);                         % Angle of attack
T_inf = flow.Tinf;                                  % Temperature
R = flow.R;                                         % Gas constant
gamma = 1.4;                                        
mu_inf = 3.62e-7;                                   % Dynamic viscosity
c = double(grid.chord);                             % Chord length: 1ft

a_inf = sqrt(gamma*R*T_inf);                        % Speed of sound (ft/s)
U_inf = M*a_inf;                                    % Freestream speed (ft/s)
rho_inf = Re*mu_inf/(U_inf*c);                      % Freestream density (slug/ft^3)
p_inf = rho_inf*R*T_inf;                            % Freestream pressure (lbf/ft^2)
q_inf = 0.5*rho_inf*U_inf^2;                        % Dynamic pressure (lbf/ft^2)
force_ref = q_inf*c;                                % Reference force per unit span (lbf/ft)

%% 2. Control boundary and calculating its geometry
grid_loop = 2;
x = grid.x(:,grid_loop);
y = grid.y(:,grid_loop);

x_direc = grid.x(2:end,grid_loop)-grid.x(1:end-1,grid_loop);        % Segment x-displacement (ft)
y_direc = grid.y(2:end,grid_loop)-grid.y(1:end-1,grid_loop);        % Segment y-displacement (ft)
s_length = sqrt(x_direc.^2+y_direc.^2);                             % Individual segment lengths (ft)
s_total = cumsum(s_length);                                         % Distance to segment endpoints (ft)
path_length = s_total(end);

nx = y_direc./s_length;                                             % Clockwise rotation gives outward normal
ny = -x_direc./s_length;
x_mid = (x(2:end)+x(1:end-1))./2;
y_mid = (y(2:end)+y(1:end-1))./2;

%% 3. Averaging the flow quantities to each segment midpoint
u_mid = (flow.u(2:end,grid_loop)+flow.u(1:end-1,grid_loop))./2;
v_mid = (flow.v(2:end,grid_loop)+flow.v(1:end-1,grid_loop))./2;
rho_mid = (flow.rho(2:end,grid_loop)+flow.rho(1:end-1,grid_loop))./2;
p_mid = (flow.p(2:end,grid_loop)+flow.p(1:end-1,grid_loop))./2;
p_gauge = p_mid-p_inf;


%% 4. Momentum and pressure contributions for each segment
Uvec = [u_mid v_mid];                               % One velocity vector per row
nvec = [nx ny];                                     % One normal vector per row
flux_vel = dot(Uvec,nvec,2);                        % U dot n for each segment

mass_flux = rho_mid.*flux_vel.*s_length;             % Per unit span: slug/(ft*s)

% Mx,My are the outgoing momentum-flux terms in fluid eq
Mx = mass_flux.*u_mid;                              % lbf/ft
My = mass_flux.*v_mid;                              % lbf/ft
Px = p_gauge.*nx.*s_length;                         % Integral of p*n
Py = p_gauge.*ny.*s_length;                         

% Force on the airfoil is opposite to the airfoil on fluid reaction
dFx_mom = -Mx;
dFy_mom = -My;
dFx_pres = -Px;
dFy_pres = -Py;

% The grid is in chord axes. Rotate into directions parallel/perpendicular
% to the freestream
dD_mom = dFx_mom*cosd(alpha)+dFy_mom*sind(alpha);
dL_mom = -dFx_mom*sind(alpha)+dFy_mom*cosd(alpha);
dD_pres = dFx_pres*cosd(alpha)+dFy_pres*sind(alpha);
dL_pres = -dFx_pres*sind(alpha)+dFy_pres*cosd(alpha);

%Dimensionless contribution from each segment
dCd_mom = dD_mom/force_ref;
dCl_mom = dL_mom/force_ref;
dCd_pres = dD_pres/force_ref;
dCl_pres = dL_pres/force_ref;
dCd = dCd_mom+dCd_pres;
dCl = dCl_mom+dCl_pres;


%% 5. Integration and comparison with CFD
% Each segment contribution contains ds already, so only needs to be summed
% once
D_mom = sum(dD_mom);
L_mom = sum(dL_mom);
D_pres = sum(dD_pres);
L_pres = sum(dL_pres);
D = D_mom+D_pres;
L = L_mom+L_pres;
Fx = sum(dFx_mom+dFx_pres);
Fy = sum(dFy_mom+dFy_pres);
Cd = D/force_ref;
Cl = L/force_ref;

Cl_CFD = 0.908;
Cd_CFD = 0.00867;
Cl_error_pct = 100*(Cl-Cl_CFD)/Cl_CFD;
Cd_error_pct = 100*(Cd-Cd_CFD)/Cd_CFD;

fprintf('\nAERSP311 - Project 2\n');
fprintf('Freestream speed of sound = %.6f ft/s\n',a_inf);
fprintf('Freestream velocity = %.6f ft/s\n',U_inf);
fprintf('Freestream density = %.10f slug/ft^3\n',rho_inf);
fprintf('Freestream pressure = %.6f lbf/ft^2\n',p_inf);
fprintf('Dynamic pressure = %.6f lbf/ft^2\n',q_inf);
fprintf('Selected grid column = %d\n',grid_loop);
fprintf('Number of segments = %d\n',length(s_length));
fprintf('Total contour length = %.9f ft\n',path_length);

fprintf('\nContribution         Cd                Cl\n');
fprintf('Momentum       % .9e % .9e\n',sum(dCd_mom),sum(dCl_mom));
fprintf('Pressure       % .9e % .9e\n',sum(dCd_pres),sum(dCl_pres));
fprintf('Total          % .9e % .9e\n',Cd,Cl);
fprintf('CFD            % .9e % .9e\n',Cd_CFD,Cl_CFD);
fprintf('Signed error   % .6f%%      % .6f%%\n',Cd_error_pct,Cl_error_pct);

fprintf('\nFx = %.9f lbf/ft; Fy = %.9f lbf/ft\n',Fx,Fy);
fprintf('D = %.9f lbf/ft; L = %.9f lbf/ft\n',D,L);

%% 6. Figures
blue = [0 0.35 0.70];
red = [0.80 0.20 0.15];

figure(1); set(gcf, 'Color', 'w', 'Position',[100 100 1100 480]);
subplot(1,2,1);
plot(x,y,'kx-','MarkerSize',2); 
hold on;
quiver(x_mid,y_mid,0.018*c*nx,0.018*c*ny,0,'Color',red);
axis equal;
grid on;
xlabel('x (ft)');
ylabel('y (ft)');
title(sprintf('Control boundary: column %d',grid_loop));
legend('Control boundary','Outward unit normals (scaled)','Location','best');
subplot(1,2,2);
plot(x,y,'kx-','MarkerSize',3);
hold on;
quiver(x_mid,y_mid,0.008*c*nx,0.008*c*ny,0,'Color',red);
axis equal;
xlim([-0.015 0.06]*c);
ylim([-0.025 0.055]*c);
grid on;
xlabel('x (ft)'); ylabel('y (ft)');
title('Leading-edge detail');
legend('Control boundary', 'Outward unit normals (scaled)', 'Location', 'best');

figure(2);
set(gcf,'Color','w');
plot(s_total,u_mid,'Color',blue,'LineWidth',1.2);
grid on;
xlabel('Distance along contour, starting at TE (ft)');
ylabel('u (ft/s)');
title('Midpoint x-velocity');
legend('u at segment midpoints','Location','best');
xlim([0 path_length]);

figure(3);
set(gcf,'Color','w');
plot(s_total,v_mid,'Color',red,'LineWidth',1.2);
grid on;
xlabel('Distance along contour, starting at TE (ft)');
ylabel('v (ft/s)');
title('Midpoint y-velocity');
legend('v at segment midpoints','Location','best');
xlim([0 path_length]);

figure(4);
set(gcf,'Color','w');
subplot(2,1,1);
plot(s_total,dD_mom,'Color',blue,'LineWidth',1.1);
hold on;
plot(s_total,dL_mom,'Color',red,'LineWidth',1.1);
grid on;
xlabel('Distance along contour, starting at TE (ft)');
ylabel('Force / span (lbf/ft)');
title('Momentum-flux contribution from each segment');
legend('Drag contribution','Lift contribution','Location','best');
xlim([0 path_length]);
subplot(2,1,2);
plot(s_total,dCd_mom,'Color',blue,'LineWidth',1.1);
hold on;
plot(s_total,dCl_mom,'Color',red,'LineWidth',1.1);
grid on
xlabel('Distance along contour, starting at TE (ft)');
ylabel('Coefficient contribution (-)');
legend('dC_d, momentum','dC_l, momentum','Location','best');
xlim([0 path_length]);

figure(5);
set(gcf,'Color','w');
subplot(2,1,1);
plot(s_total,dD_pres,'Color',blue,'LineWidth',1.1);
hold on;
plot(s_total,dL_pres,'Color',red,'LineWidth',1.1);
grid on;
xlabel('Distance along contour, starting at TE (ft)');
ylabel('Force / span (lbf/ft)');
title('Gauge-pressure contribution from each segment');
legend('Drag contribution','Lift contribution','Location','best');
xlim([0 path_length]);
subplot(2,1,2);
plot(s_total,dCd_pres,'Color',blue,'LineWidth',1.1);
hold on;
plot(s_total,dCl_pres,'Color',red,'LineWidth',1.1);
grid on;
xlabel('Distance along contour, starting at TE (ft)');
ylabel('Coefficient contribution (-)');
legend('dC_d, pressure','dC_l, pressure','Location','best');
xlim([0 path_length]);

%Make every figure, subplot, and legend use a white background
for k = 1:5
    fig = figure(k);
    set(fig, 'Color','w');

    ax = findall(fig,'Type','axes');
    set(ax,'Color','w','XColor','k','YColor','k');

    set(findall(fig,'Type','text'),'Color','k');

    set(findall(fig,'Type','legend'),'Color','w','TextColor','k','EdgeColor','k');
end
