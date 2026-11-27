%%AERSP311 - Project 2: Control-volume lift and drag
%This script and Project2_data.mat need to be in the same folder before
%running this script.

clear; clc; close all;

%% Load data
scipt_folder = fileparts(mfilename('fullpath'));
if isempty(scipt_folder)
    scipt_folder = pwd;
end
load(fullfile(scipt_folder,'Project2_data.mat'),'grid','flow');

%% 1. Calculate freestream properties
Re = flow.Re;                                       % Reynolds number
M = flow.mach;                                      % Mach number
alpha = flow.alpha;                                 % Angle of attack
T_inf = flow.Tinf;                                  % Temperature
R = flow.R;                                         % Gas constant
gamma = 1.4;                                        
mu_inf = 3.62e-7;                                   % Dynamic viscosity
c = grid.chord;                                     % Chord length: 1ft

a_inf = sqrt(gamma*R*T_inf);                        % Speed of sound (ft/s)
U_inf = M*a_inf;                                    % Freestream speed (ft/s)
rho_inf = Re*mu_inf/(U_inf*c);                      % Freestream density (slug/ft^3)
p_inf = rho_inf*R*T_inf;                            % Freestream pressure (lbf/ft^2)
q_inf = 0.5*rho_inf*U_inf^2;                        % Dynamic pressure (lb/ft^2)
force_ref = q_inf*c;                                % Reference force per unit span (lbf/ft)

%% 2. Control boundary and calculating its geometry
grid_loop = 2;
x = grid.x(:,grid_loop);
y = grid.y(:,grid_loop);

x_direc = diff(x);                                  % Segment x-displacement (ft)
y_direc = diff(y);                                  % Segment y-displacement (ft)
s_length = sqrt(x_direc.^2+y_direc.^2);             % Individual segment lengths (ft)
s_total = cumsum(s_length);                         % Distance to segment endpoints (ft)
s_mid = s_total-0.5*s_length;                       % Distance to segment midpoints (ft)
path_length = s_total(end);

nx = y_direc./s_length;                             % Clockwise rotation gives outward normal
ny = -x_direc./s_length;
x_mid = 0.5*(x(1:end-1)+x(2:end));
y_mid = 0.5*(y(1:end-1)+y(2:end));

%% 3. Averaging the flow quantities to each segment midpoint
u_mid = 0.5*(flow.u(1:end-1,grid_loop)+flow.u(2:end,grid_loop));
v_mid = 0.5*(flow.v(1:end-1,grid_loop)+flow.v(2:end,grid_loop));
rho_mid = 0.5*(flow.rho(1:end-1,grid_loop)+flow.rho(2:end,grid_loop));
p_mid = 0.5*(flow.p(1:end-1,grid_loop)+flow.p(2:end,grid_loop));
p_gauge = p_mid-p_inf;


%% 4. Momentum and pressure contributions for each segment
V_dot_n = u_mid.*nx+v_mid.*ny;                      % Normal velocity (ft/s)
mass_flux = rho_mid.*V_dot_n.*s_length;             % Per unit span: slug/(ft*s)

% Mx,My are the outgoing momentum-flux terms in fluid eq
Mx = mass_flux.*u_mid;                              % lbf/ft
My = mass_flux.*v_mid;                              % lbf/ft
Px = p_gauge.*nx.*s_length;                         % Integral of p*n
Py = p_gauge.*ny.*s_length;                         

% Reaction of the force of the airfoil on the fluid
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
