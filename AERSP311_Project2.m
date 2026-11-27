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
assert(all(s_length > 0), 'A zero-length segment was found.');
s_total = cumsum(s_length);                         % Distance to segment endpoints (ft)
s_mid = s_total-0.5*s_length;                       % Distance to segment midpoints (ft)
path_length = s_total(end);

nx = y_direc./s_length;                             % Clockwise rotation gives outward normal
ny = -x_direc./s_length;
x_mid = 0.5*(x(1:end-1)+x(2:end));
y_mid = 0.5*(y(1:end-1)+y(2:end));

%%
