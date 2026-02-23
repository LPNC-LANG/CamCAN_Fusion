% Clément Guichet, UGA CNRS UMR 5105 LPNC, February 2025
%% IMPORT DATA

clc
clearvars
close all

%%

n_subjects = 597;
n_regions = 360;

data = readtable("E:/Research_Projects/CamCAN_Fusion/Neurocognitive_analysis/dataset_for_pls_sdi.csv");
brain_data = table2array(data(:,18:end));
size(data);
%% Define all the inputs
% Cognitive data
% Cattell, Proverb, Naming, ToT_Ratio, Hotel_Task, Sentence_Comprehension, 
% Story_Recall, Verbal_Fluency 
cog_matrix = table2array(data(:,9:16)); 

% Gender, Hand, TIV, FD
covariates = table2array(data(:,[6,5,7,17])); 
% Regress out covariates
[cog_matrix_preprocessed, ~, ~, ~] = CBIG_glm_regress_matrix(...
    cog_matrix,...
    cat(2, covariates(:,1),zscore(covariates(:,2:end)))... % Gender contrast need not be normalized
    );
disp("*Regressing covariates out - DONE*");

%% Adding age into the matrix
cog_age = table2array(data(:,3)); % Age

% Create piece-wise contrasts
age = (19:89)';
midlife_age = 53; % Inflection of age-related trajectories

% Compute the linear term
linear_term = age;

% Compute the quadratic term centered at midlife
shifted_age = age - midlife_age;
quadratic_term = -shifted_age.^2; % Inverted U-shape

% Normalize the quadratic term to match the scale of the linear term
quadratic_term = (quadratic_term - min(quadratic_term)) / (max(quadratic_term) - min(quadratic_term));
quadratic_term = quadratic_term * (max(linear_term) - min(linear_term)) + min(linear_term);

% Compute the term that levels off at midlife
level_off_term = zeros(size(age));
midlife_idx = find(age == midlife_age, 1); % Ensure a valid index
level_off_term(age <= midlife_age) = quadratic_term(age <= midlife_age);
level_off_term(age > midlife_age) = quadratic_term(midlife_idx);

% Mirror the level off behavior for the acceleration term
acceleration_term = zeros(size(age));
acceleration_term(age <= midlife_age) = quadratic_term(midlife_idx);
acceleration_term(age > midlife_age) = quadratic_term(age > midlife_age);

%% Apply the piecewise functions to the continuous age values in the sample
% Preallocate for speed
quadratic_cog_age = zeros(size(cog_age));
level_off_cog_age = zeros(size(cog_age));
acceleration_cog_age = zeros(size(cog_age));

for idx = 1:length(cog_age)
    value = round(cog_age(idx)); % Round age to nearest integer
    if value >= 19 && value <= 89  % Ensure age is within bounds
        adjusted_index = value - 18; % MATLAB uses 1-based indexing
        quadratic_cog_age(idx) = quadratic_term(adjusted_index);
        level_off_cog_age(idx) = level_off_term(adjusted_index);
        acceleration_cog_age(idx) = acceleration_term(adjusted_index);
    else
        quadratic_cog_age(idx) = NaN; % Handle out-of-bounds cases
        level_off_cog_age(idx) = NaN;
        acceleration_cog_age(idx) = NaN;
    end
end

% Plot results
figure
hold on
scatter(cog_age, quadratic_cog_age, 'filled') % Show quadratic relationship
plot(age, level_off_term, 'g', 'LineWidth', 2)
plot(age, acceleration_term, 'b', 'LineWidth', 2)
legend('Data', 'Stabilization', 'Acceleration')
xlabel('Age (Years)')
ylabel('Age mapped')
title('Age-related Polynomial Functions')
hold off

%%
cog_matrix_age = cat(2,level_off_cog_age, acceleration_cog_age, cog_matrix_preprocessed);
cog_labels = cat(2,...
    "level_off", "accelerate", ...
    data.Properties.VariableNames(1,9:16)...
    );

clearvars -except brain_data cog_matrix_age cog_labels
disp("*Data preparation - DONE*");
%% Check all inputs for validity
grouped_plots = 0;

output_path = 'E:/Research_Projects/CamCAN_Fusion/Neurocognitive_analysis/PLS_output'; 
inputs_PLS_sdi
[input,pls_opts,save_opts] = myPLS_initialize(input,pls_opts,save_opts);
%% Run PLS analysis (including permutation testing and bootstrapping)
res = myPLS_analysis(input,pls_opts); 

%% Bootstrap sampling ratios
BSR_U = res.U./res.boot_results.Ub_std; % Cognition
BSR_age = BSR_U(1:2,:);
BSR_cog = BSR_U(3:end,:);

BSR_ratios_brain = res.V./res.boot_results.Vb_std; % Brain

writematrix(res.Lx, fullfile(output_path, 'Lx.txt'), 'Delimiter', 'tab'); % Save as TXT
writematrix(res.Ly, fullfile(output_path, 'Ly.txt'), 'Delimiter', 'tab'); % Save as TXT
writematrix(BSR_ratios_brain, fullfile(output_path, 'BSR_BRAIN.txt'), 'Delimiter', 'tab'); % Save as TXT
writematrix(BSR_U, fullfile(output_path, 'BSR_COG.txt'), 'Delimiter', 'tab'); % Save as TXT

%% Save results struct
% disp('... Saving results ...');
% save(fullfile(save_opts.output_path,[save_opts.prefix '_res']),'res','-v7.3');
% disp(' ');
% myPLS_plot_results(res,save_opts);