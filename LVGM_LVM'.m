clc; clear;
%%%%%%%%%% Read simulation data %%%%%%%%%%%%%
load('noisy_signal_SNR15.mat'); % Load data, variable noisy_signal will appear in workspace
data = noisy_signal;
load('original_signal.mat'); % Load data, variable sum_signal will appear in workspace
data_sum_signal = sum_signal;
% %%%%%%%%%% Read voltammetry data %%%%%%%%%%%%%%%%%%%%%%
% % Specify the file path directly
% filename = 'turbine_oil_acid_value_voltammetry_curve_noise.xlsx';  % Replace with your Excel filename
% 
% % Read all data
% data_all = readtable('turbine_oil_acid_value_voltammetry_curve_noise.xlsx');
% 
% % Extract the third column as data_sum_signal
% data_sum_signal = data_all{:, 3};
% data_sum_signal = data_sum_signal';
% 
% % Extract the fifth column as data
% data = data_all{:, 5};
% data = data';

% Get the size of the data
arraySize = size(data);
numDims = ndims(data);

% If the data is a 1D array (row vector or column vector), convert to 3D array
if numDims == 1
    data3D = reshape(data, [1, 1, size(data)]);
elseif numDims == 2
    data3D = reshape(data, [size(data), 1]);
else
    data3D = data;
end

% Get the size of the 3D array
PageSize = size(data3D, 3); % Number of pages
Rows = size(data3D, 1);     % Number of rows
Columns = size(data3D, 2);  % Number of columns

% Output array results
fprintf('Number of rows: %d, columns: %d, pages: %d\n', Rows, Columns, PageSize);

% Define parameters
Y = zeros(Rows, Columns, PageSize); % Initialize an input 3D array
Y(:, :, 1) = data; % Fill the first page of the 3D array with data
M = [PageSize, Rows, Columns]; % Get the size of the 3D array

% Remember to change the following parameters each time you modify
N1 = 3; % Set filter window size
M0 = M(1);
M1 = M(2);
M2 = M(3);

Z1 = [Rows, Columns]; % Structure map data subset, equivalent to extracting rows and columns of M
Z2 = min(Z1); % Maximum and minimum of structure map array, extract the minimum
X1 = 2 * N1 + 1; % Structure map calculation framework
X2 = (Z2 - 1) / 2; % Structure map calculation framework

if Z2 > X1
    Z3 = false; % If Z2 is greater than X1, return false
else
    Z3 = true; % Otherwise return true
end

if Z3 == true
    Z4 = N1; % Z4 is the structure map initialization array
else
    Z4 = X2;
end

N = Z4; % Actual filter window size input to the system
initial_window = N; % Initial window size
adaptive_windows = zeros(1, size(Y, 3));
for i = 1:size(Y, 2)
    % Assume the adaptive_window function exists; if not, comment this section or provide the original function
    adaptive_windows(i) = adaptive_window(Y(1, i, 1), initial_window);
end

Gx = zeros(Rows, Columns); % Initialize a 3D array of the same size as M
Gy = zeros(Rows, Columns); % Initialize a 3D array of the same size as M
Gx(1, :) = data; % Initialize a 3D array of the same size as M

% ====== Attribute normalization factors and weight parameters ======
sigmaP = 8; 
sigmaA = 90; 
sigmaG = 7.2; 
sigmaLV = 18.2; 
SigmaG2 = sigmaG^2;
SigmaA2 = sigmaA^2;
SigmaP2 = sigmaP^2;
SigmaLV2 = sigmaLV^2;

% New: 3-ADWA/LVM' specific parameters
sigmaM_prime = 15.0; % Normalization factor for directional local variance
SigmaM_prime2 = sigmaM_prime^2;

alpha = 1; 
beta = 2;   
gamma = 500; % 4-ADWA gradient weight
delta = 500; % 4-ADWA local variance weight
epsilon = 500; % 3-ADWA directional local variance (M') weight
% ======================================

% Dynamically set SPS
if max(abs(diff(Y))) > 2 * sigmaG
    SPS = 1; % If obvious impulse noise exists in the signal, enable anti-impulse selection
else
    SPS = 0; % Otherwise, use the original signal directly
end

% ====== 1. Compute traditional local variance (for 4-ADWA) ======
local_var_window = 10; 
local_var = zeros(Rows, Columns); % Initialize local variance array
for j1 = 1:Rows
    for j2 = 1:Columns
        row_start = max(1, j1 - floor(local_var_window / 2));
        row_end = min(Rows, j1 + floor(local_var_window / 2));
        col_start = max(1, j2 - floor(local_var_window / 2));
        col_end = min(Columns, j2 + floor(local_var_window / 2));
        local_data = Y(row_start:row_end, col_start:col_end, 1);
        local_var(j1, j2) = var(local_data(:));
    end
end
min_var = min(local_var(:));
max_var = max(local_var(:));
normalized_local_var = (local_var - min_var) / (max_var - min_var);

% ====== 2. New: Compute directional local variance M' (for 3-ADWA) ======
r_M = 5; % Define forward/backward window radius
M_prime = zeros(Rows, Columns);
for j1 = 1:Rows
    for j2 = 1:Columns
        % Forward window W_f: [i, i+r]
        col_f_start = j2;
        col_f_end = min(Columns, j2 + r_M);
        data_f = Y(j1, col_f_start:col_f_end, 1);
        M_f = var(data_f(:));
        
        % Backward window W_b: [i-r, i]
        col_b_start = max(1, j2 - r_M);
        col_b_end = j2;
        data_b = Y(j1, col_b_start:col_b_end, 1);
        M_b = var(data_b(:));
        
        % Compute D_var = M_f - M_b
        M_prime(j1, j2) = M_f - M_b;
    end
end
min_M_prime = min(M_prime(:));
max_M_prime = max(M_prime(:));
if max_M_prime > min_M_prime
    normalized_M_prime = (M_prime - min_M_prime) / (max_M_prime - min_M_prime);
else
    normalized_M_prime = zeros(Rows, Columns);
end
% =========================================================

%% ====== Core computation process (4-ADWA and 3-ADWA in parallel) ======
Sx = zeros(Rows, Columns, PageSize);       % 4-ADWA result
Sx_3 = zeros(Rows, Columns, PageSize);     % New: 3-ADWA result

h = waitbar(0, 'Processing data and comparing two models...');
for page = 1:Columns
    waitbar(page / Columns, h, sprintf('Completed %d%%', round(page / Columns * 100)));
    
    current_window = adaptive_windows(page);
    Z1 = [Rows, Columns];
    Z2 = min(Z1);
    X1 = 2 * current_window + 1;
    X2 = (Z2 - 1) / 2;
    if Z2 > X1; Z3 = false; else; Z3 = true; end
    if Z3 == true; Z4 = current_window; else; Z4 = X2; end
    N = Z4;
    
    Gx = zeros(Rows, Columns); 
    Gy = zeros(Rows, Columns); 
    Gx(1, :) = data; 
    
    if max(abs(diff(Y))) > 2 * sigmaG; SPS = 1; else; SPS = 0; end
    
    for j1 = 0:M1 - 1
        if j1 < N
            is1 = N - j1; ie1 = 2 * N;
        elseif j1 < M1 - N
            is1 = 0; ie1 = 2 * N;
        else
            is1 = 0; ie1 = M1 - j1 + N - 1;
        end
        for j2 = 0:M2 - 1
            if j2 < N
                is2 = N - j2; ie2 = 2 * N;
            elseif j2 < M2 - N
                is2 = 0; ie2 = 2 * N;
            else
                is2 = 0; ie2 = M2 - j2 + N - 1;
            end
            
            Yj1j2 = zeros(M0, 1); 
            Gxj1j2 = zeros(M0, 1); 
            Gyj1j2 = zeros(M0, 1); 
            
            % 4-ADWA accumulators
            EWiYi = zeros(M0, 1); 
            EWi = 0; 
            % 3-ADWA accumulators
            EWiYi_3 = zeros(M0, 1);
            EWi_3 = 0;

            if SPS == 0
                for p = 0:M0 - 1
                    Yj1j2(p + 1) = Y(j1 + 1, j2 + 1, p + 1);
                    Gxj1j2 = Gx(j1 + 1, j2 + 1);
                    Gyj1j2 = Gy(j1 + 1, j2 + 1);
                end
            else
                if j1 == 0 || j1 == M1 - 1 || j2 == 0 || j2 == M2 - 1
                    for p = 0:M0 - 1
                        Yj1j2(p + 1) = Y(j1 + 1, j2 + 1, p + 1);
                        Gxj1j2 = Gx(j1 + 1, j2 + 1);
                        Gyj1j2 = Gy(j1 + 1, j2 + 1);
                    end
                else
                    for p = 0:M0 - 1
                        Yj1j2(p + 1) = (Y(j1, j2 + 1, p + 1) + Y(j1 + 2, j2 + 1, p + 1) + Y(j1 + 1, j2 + 2, p + 1)) / 3;
                        Gxj1j2 = Gx(j1 + 1, j2 + 1);
                        Gyj1j2 = Gy(j1 + 1, j2 + 1);
                    end
                end
            end
            
            for p = 0:M0 - 1
                for i1 = is1:ie1 - 1
                    for i2 = is2:ie2 - 1
                        % Position distance P
                        dx = N - i1;
                        dy = N - i2;
                        deltaP2 = dx^2 + dy^2;
                        
                        % Amplitude distance A
                        Aj1j2D = 0;
                        Ai1i2D = 0;
                        Aj1j2D = Aj1j2D + Yj1j2(1)^2;
                        Ai1i2D = Ai1i2D + Y(1, j2 - N + i2 + 1, 1)^2;
                        dA = sqrt(Aj1j2D) - sqrt(Ai1i2D);
                        deltaA2 = dA^2;
                        
                        idx1 = j1 - N + i1 + 1;
                        idx2 = j2 - N + i2 + 1;
                        
                        % ---- 4-ADWA specific attributes (G and M) ----
                        local_var_j1j2 = normalized_local_var(j1 + 1, j2 + 1);
                        if idx1 >= 1 && idx1 <= Rows && idx2 >= 1 && idx2 <= Columns
                            local_var_i1i2 = normalized_local_var(idx1, idx2);
                        else
                            local_var_i1i2 = 0; 
                        end
                        Gxi1i2 = Gx(1, j2 - N + i2 + 1);
                        Gyi1i2 = Gy(1, j2 - N + i2 + 1);
                        deltaG2 = (Gxi1i2 - Gxj1j2)^2 + (Gyi1i2 - Gyj1j2)^2;
                        deltaV2 = (local_var_i1i2 - local_var_j1j2)^2;
                        
                        % ---- 3-ADWA specific attributes (M') ----
                        M_prime_j1j2 = normalized_M_prime(j1 + 1, j2 + 1);
                        if idx1 >= 1 && idx1 <= Rows && idx2 >= 1 && idx2 <= Columns
                            M_prime_i1i2 = normalized_M_prime(idx1, idx2);
                        else
                            M_prime_i1i2 = 0;
                        end
                        deltaM_prime2 = (M_prime_i1i2 - M_prime_j1j2)^2;
                        
                        % ==== Weight calculation ====
                        % 1. 4-ADWA weight
                        Wi = exp(-alpha*(deltaP2 / SigmaP2) - beta*(deltaA2 / SigmaA2) - gamma*(deltaG2 / SigmaG2) - delta * (deltaV2 / SigmaLV2));
                        EWiYi = EWiYi + Wi * Y(1, j2 - N + i2 + 1, 1);
                        EWi = EWi + Wi;
                        
                        % 2. 3-ADWA weight (exclude G and V, add M')
                        Wi_3 = exp(-alpha*(deltaP2 / SigmaP2) - beta*(deltaA2 / SigmaA2) - epsilon*(deltaM_prime2 / SigmaM_prime2));
                        EWiYi_3 = EWiYi_3 + Wi_3 * Y(1, j2 - N + i2 + 1, 1);
                        EWi_3 = EWi_3 + Wi_3;
                    end
                end
            end
            
            % ==== Assign results ====
            for p = 0:M0 - 1
                if EWi == 0
                    Sx(p + 1, j2 + 1) = Y(1, j2 + 1, 1);
                else
                    Sx(p + 1, j2 + 1) = EWiYi(p + 1) / EWi;
                end
                
                if EWi_3 == 0
                    Sx_3(p + 1, j2 + 1) = Y(1, j2 + 1, 1);
                else
                    Sx_3(p + 1, j2 + 1) = EWiYi_3(p + 1) / EWi_3;
                end
            end
        end
    end
end
close(h);

%% ====== Post-processing (filtering and edge protection) ======
Sx_smoothed = zeros(Rows, Columns, PageSize);     % 4-ADWA
Sx_smoothed_3 = zeros(Rows, Columns, PageSize);   % 3-ADWA

for page = 1:PageSize
    % 4-ADWA median and Gaussian
    Sx_combined = medfilt1(squeeze(Sx(:,:,page)), 8, 'omitnan', 'truncate');
    sigma_gauss = 0.8;  
    filter_size = 21;
    Sx_smoothed(:,:,page) = imgaussfilt(Sx_combined, sigma_gauss, 'FilterSize', filter_size);
    
    % 3-ADWA median and Gaussian
    Sx_combined_3 = medfilt1(squeeze(Sx_3(:,:,page)), 8, 'omitnan', 'truncate');
    Sx_smoothed_3(:,:,page) = imgaussfilt(Sx_combined_3, sigma_gauss, 'FilterSize', filter_size);
end

% Weighted fusion to avoid abrupt changes
for i = 1:Rows
    for j = 1:Columns
        % 4-ADWA
        diff_value = abs(Sx_smoothed(i, j, 1) - data(i, j));
        if diff_value > 45
            blend_weight = min(0.7, max(0.3, 45/diff_value));
            Sx_smoothed(i, j, 1) = blend_weight * Sx_smoothed(i, j, 1) + (1 - blend_weight) * data(i, j);
        end
        
        % 3-ADWA
        diff_value_3 = abs(Sx_smoothed_3(i, j, 1) - data(i, j));
        if diff_value_3 > 45
            blend_weight_3 = min(0.7, max(0.3, 45/diff_value_3));
            Sx_smoothed_3(i, j, 1) = blend_weight_3 * Sx_smoothed_3(i, j, 1) + (1 - blend_weight_3) * data(i, j);
        end
    end
end

%% ====== Compute comprehensive comparison metrics ======
original_signal = data_sum_signal;   % Clean simulation signal
reference_signal = data;            % Noisy signal
filtered_signal_4 = squeeze(Sx_smoothed(:, :, 1));
filtered_signal_3 = squeeze(Sx_smoothed_3(:, :, 1));

% Extract flat region
flat_start = 1; flat_end = 100;
sum_flat = original_signal(flat_start:flat_end);
filt_flat_4 = filtered_signal_4(flat_start:flat_end);
filt_flat_3 = filtered_signal_3(flat_start:flat_end);

% Extract feature region
feat_start = 550; feat_end = 900;
sum_feat = original_signal(feat_start:feat_end);
filt_feat_4 = filtered_signal_4(feat_start:feat_end);
filt_feat_3 = filtered_signal_3(feat_start:feat_end);

% Global power calculation
signal_power = mean(original_signal.^2);

% ==================== 4-ADWA metric calculation ====================
% 4-ADWA flat region
snr_flat_4 = 10 * log10(mean(sum_flat.^2) / mean((filt_flat_4 - sum_flat).^2));
mae_flat_4 = mean(abs(filt_flat_4 - sum_flat));
numerator_flat_4 = sum((filt_flat_4 - reference_signal(flat_start:flat_end)).^2) + 1e-10;
denominator_flat_4 = sum((filt_flat_4 - sum_flat).^2) + 1e-10;
iosnr_flat_4 = 10 * log10(numerator_flat_4 / denominator_flat_4);
rmse_flat_4 = sqrt(mean((filt_flat_4 - sum_flat).^2));

% 4-ADWA feature region
snr_feat_4 = 10 * log10(mean(sum_feat.^2) / mean((filt_feat_4 - sum_feat).^2));
mae_feat_4 = mean(abs(filt_feat_4 - sum_feat));
numerator_feat_4 = sum((filt_feat_4 - reference_signal(feat_start:feat_end)).^2) + 1e-10;
denominator_feat_4 = sum((filt_feat_4 - sum_feat).^2) + 1e-10;
iosnr_feat_4 = 10 * log10(numerator_feat_4 / denominator_feat_4);
rmse_feat_4 = sqrt(mean((filt_feat_4 - sum_feat).^2));

% 4-ADWA global
noise_power_global_4 = mean((filtered_signal_4 - original_signal).^2);
snr_global_4 = 10 * log10(signal_power / (noise_power_global_4 + 1e-10));
rmse_global_4 = sqrt(mean((filtered_signal_4 - reference_signal).^2));
mae_global_4 = mean(abs(filtered_signal_4 - reference_signal));
num_global_4 = sum((filtered_signal_4 - reference_signal).^2) + 1e-10;
den_global_4 = sum((filtered_signal_4 - original_signal).^2) + 1e-10;
iosnr_global_4 = 10 * log10(num_global_4 / den_global_4);
[ncc_global_4, ~] = calculate_ncc(original_signal, filtered_signal_4, 30);


% ==================== 3-ADWA metric calculation ====================
% 3-ADWA flat region
snr_flat_3 = 10 * log10(mean(sum_flat.^2) / mean((filt_flat_3 - sum_flat).^2));
mae_flat_3 = mean(abs(filt_flat_3 - sum_flat));
numerator_flat_3 = sum((filt_flat_3 - reference_signal(flat_start:flat_end)).^2) + 1e-10;
denominator_flat_3 = sum((filt_flat_3 - sum_flat).^2) + 1e-10;
iosnr_flat_3 = 10 * log10(numerator_flat_3 / denominator_flat_3);
rmse_flat_3 = sqrt(mean((filt_flat_3 - sum_flat).^2));

% 3-ADWA feature region
snr_feat_3 = 10 * log10(mean(sum_feat.^2) / mean((filt_feat_3 - sum_feat).^2));
mae_feat_3 = mean(abs(filt_feat_3 - sum_feat));
numerator_feat_3 = sum((filt_feat_3 - reference_signal(feat_start:feat_end)).^2) + 1e-10;
denominator_feat_3 = sum((filt_feat_3 - sum_feat).^2) + 1e-10;
iosnr_feat_3 = 10 * log10(numerator_feat_3 / denominator_feat_3);
rmse_feat_3 = sqrt(mean((filt_feat_3 - sum_feat).^2));

% 3-ADWA global
noise_power_global_3 = mean((filtered_signal_3 - original_signal).^2);
snr_global_3 = 10 * log10(signal_power / (noise_power_global_3 + 1e-10));
rmse_global_3 = sqrt(mean((filtered_signal_3 - reference_signal).^2));
mae_global_3 = mean(abs(filtered_signal_3 - reference_signal));
num_global_3 = sum((filtered_signal_3 - reference_signal).^2) + 1e-10;
den_global_3 = sum((filtered_signal_3 - original_signal).^2) + 1e-10;
iosnr_global_3 = 10 * log10(num_global_3 / den_global_3);
[ncc_global_3, ~] = calculate_ncc(original_signal, filtered_signal_3, 30);

% Noise RMSE
noise_signal = reference_signal - original_signal;
noise_rmse = sqrt(mean(noise_signal.^2));

%% ====== Output full metric comparison table ======
fprintf('\n================================== Comprehensive dimensionality reduction comparison results ==================================\n');
fprintf('%-15s | %-25s | %-25s\n', 'Region/Metric', '4-ADWA/LVGM (Original)', '3-ADWA/LVM'' (Reduced)');
fprintf('------------------------------------------------------------------------------------------\n');
fprintf('[Flat region (1-100)]\n');
fprintf('%-18s | %-26.4f | %-26.4f\n', 'RMSE_F', rmse_flat_4, rmse_flat_3);
fprintf('%-18s | %-26.4f | %-26.4f\n', 'SNR_F (dB)', snr_flat_4, snr_flat_3);
fprintf('%-18s | %-26.4f | %-26.4f\n', 'MAE_F', mae_flat_4, mae_flat_3);
fprintf('%-18s | %-26.4f | %-26.4f\n', 'IOSNR_F (dB)', iosnr_flat_4, iosnr_flat_3);
fprintf('------------------------------------------------------------------------------------------\n');
fprintf('[Feature region (550-900)]\n');
fprintf('%-18s | %-26.4f | %-26.4f\n', 'RMSE_D', rmse_feat_4, rmse_feat_3);
fprintf('%-18s | %-26.4f | %-26.4f\n', 'SNR_D (dB)', snr_feat_4, snr_feat_3);
fprintf('%-18s | %-26.4f | %-26.4f\n', 'MAE_D', mae_feat_4, mae_feat_3);
fprintf('%-18s | %-26.4f | %-26.4f\n', 'IOSNR_D (dB)', iosnr_feat_4, iosnr_feat_3);
fprintf('------------------------------------------------------------------------------------------\n');
fprintf('[Global metrics]\n');
fprintf('%-18s | %-26.4f | %-26.4f\n', 'Global RMSE', rmse_global_4, rmse_global_3);
fprintf('%-18s | %-26.4f | %-26.4f\n', 'Global SNR (dB)', snr_global_4, snr_global_3);
fprintf('%-18s | %-26.4f | %-26.4f\n', 'Global MAE', mae_global_4, mae_global_3);
fprintf('%-18s | %-26.4f | %-26.4f\n', 'Global IOSNR (dB)', iosnr_global_4, iosnr_global_3);
fprintf('%-18s | %-26.4f | %-26.4f\n', 'Global NCC', ncc_global_4, ncc_global_3);
fprintf('==========================================================================================\n');
fprintf('Note: Original noise RMSE is: %.4f\n', noise_rmse);

%% Plotting (perfectly retain and overlay comparison)
figure;
hold on;
plot(squeeze(data), 'Color', [0.8 0.8 0.8], 'LineWidth', 1); % Noisy signal (light gray background)
plot(squeeze(Sx_smoothed(:, :, 1)), 'b', 'LineWidth', 1.5); % 4-ADWA (blue)
plot(squeeze(Sx_smoothed_3(:, :, 1)), 'r', 'LineWidth', 1.5); % 3-ADWA (red)
title('Filtering effect comparison before and after dimensionality reduction (4-ADWA vs 3-ADWA)');
xlabel('Time point');
ylabel('Signal amplitude');
legend('Noisy signal', '4-ADWA/LVGM', '3-ADWA/LVM''');
grid on;

%% ====== Save filtering results to Excel files (save to script folder) ======
% Get the folder path of the current script
script_dir = fileparts(mfilename('fullpath'));

% Extract SNR value from the loaded noise file name
noise_file_name = 'noisy_signal_SNR15.mat';   % Consistent with the file name in load
snr_match = regexp(noise_file_name, 'SNR(\d+)', 'tokens');
if ~isempty(snr_match)
    snr_value = snr_match{1}{1};
else
    snr_value = 'unknown';
end

% Prepare data
signal_4ADWA = filtered_signal_4(:);
signal_3ADWA = filtered_signal_3(:);
T_4 = table(signal_4ADWA, 'VariableNames', {'4-ADWA_LVGM'});
T_3 = table(signal_3ADWA, 'VariableNames', {'3-ADWA_LVMprime'});

% Generate full paths in the script directory
file_4 = fullfile(script_dir, ['4-ADWA-LVGM_SNR', snr_value, '.xlsx']);
file_3 = fullfile(script_dir, ['3-ADWA-LVM1_SNR', snr_value, '.xlsx']);

% Write files
writetable(T_4, file_4);
writetable(T_3, file_3);

% Prompt save locations
fprintf('Files saved to:\n%s\n%s\n', file_4, file_3);

%% Function to compute global and local NCC
function [ncc_global, ncc_local] = calculate_ncc(reference_signal, filtered_signal, segment_length)
    mean_ref = mean(reference_signal(:));
    mean_fil = mean(filtered_signal(:));
    covariance = mean((reference_signal(:) - mean_ref) .* (filtered_signal(:) - mean_fil));
    std_ref = std(reference_signal(:));
    std_fil = std(filtered_signal(:));
    ncc_global = covariance / (std_ref * std_fil + 1e-10);
    n_segments = floor(length(reference_signal) / segment_length);
    ncc_local = zeros(n_segments, 1);
    for i = 1:n_segments
        seg_ref = reference_signal((i-1)*segment_length+1 : i*segment_length);
        seg_fil = filtered_signal((i-1)*segment_length+1 : i*segment_length);
        cov_seg = cov(seg_ref, seg_fil);
        std_seg_ref = std(seg_ref);
        std_seg_fil = std(seg_fil);
        ncc_local(i) = cov_seg(1,2) / (std_seg_ref * std_seg_fil + 1e-10);
    end
end