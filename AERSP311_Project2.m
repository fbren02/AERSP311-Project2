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

a_inf = sqrt(gamma*R*T_inf);                        % Speed of sound(ft/s)