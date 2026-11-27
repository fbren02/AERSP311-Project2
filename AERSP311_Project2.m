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