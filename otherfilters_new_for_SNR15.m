%%
clc; clear;
% Data
load('noisy_signal_SNR15.mat'); % Load data, variable noisy_signal will appear in workspace
data = noisy_signal;
load('original_signal.mat'); % Load data, variable sum_signal will appear in workspace
data_sum_signal = sum_signal;

% Get the size of the data
arraySize = size(data);
numDims = ndims(data);

% If the data is a 1D array (row vector or column vector), convert it to a 3D array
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
fprintf('Rows: %d, Columns: %d, Pages: %d\n', Rows, Columns, PageSize);

% Define parameters
Y = zeros(Rows, Columns, PageSize); % Initialize an input 3D array
Y(:, :, 1) = data; % Fill the first page of the 3D array with data

% ===== Extract clean signal and its flat region in advance for adaptive optimization of the objective function (RMSE_F) =====
original_signal = data_sum_signal; 
reference_signal = data; 
sum_segment_1_100 = original_signal(1:100); % Flat region reference
fprintf('\n--- Start adaptive optimization of optimal parameters for baseline algorithms in the flat region (Minimize RMSE_F) ---\n');

%% 1. Wavelet threshold shrinkage filtering (grid search for optimal threshold coefficient)
tic
best_rmse_f_wt = inf; best_Y_wt = []; best_mult_wt = 0;
wavelet = 'db4'; level = 3; sorh = 's'; keepapp = 1;
[coeffs, ~] = wavedec(Y(:, :, 1), level, wavelet);
sigma = median(abs(coeffs(end - length(Y(:, :, 1)) + 1 : end))) / 0.6745;

for mult = 0.5:0.5:5.0 % Traverse threshold penalty coefficients
    thr = mult * sigma * sqrt(2 * log(length(Y(:, :, 1))));
    T = wpdec(Y(:, :, 1), level, wavelet);
    T = wpthcoef(T, keepapp, sorh, thr);
    Y_wt_temp = wprec(T);
    Y_wt_temp = reshape(Y_wt_temp, size(Y(:, :, 1)));
    
    % Calculate current flat region RMSE_F
    current_rmse_f = sqrt(mean((Y_wt_temp(1:100)' - sum_segment_1_100(:)').^2));
    if current_rmse_f < best_rmse_f_wt
        best_rmse_f_wt = current_rmse_f; best_Y_wt = Y_wt_temp; best_mult_wt = mult;
    end
end
Y_wt = best_Y_wt;
fprintf('Wavelet optimal threshold coefficient: %.2f (corresponding minimum RMSE_F: %.4f)\n', best_mult_wt, best_rmse_f_wt);
wt_time = toc;

%% 2. EMD threshold denoising (grid search for optimal threshold coefficient)
tic
best_rmse_f_emd = inf; best_Y_emd = []; best_mult_emd = 0;
[imfs_emd, residual_emd] = emd(Y(:, :, 1));
sigma_emd = median(abs(imfs_emd(:,1))) / 0.6745;
N = length(Y(:, :, 1));

for mult = 0.05:0.05:0.6 % Traverse threshold coefficients
    thr_emd = mult * sigma_emd * sqrt(2 * log(N));
    Y_emd_temp_imf = zeros(size(imfs_emd));
    for i = 1:size(imfs_emd, 2)
        Y_emd_temp_imf(:, i) = wthresh(imfs_emd(:, i), 's', thr_emd);
    end
    Y_emd_temp = sum(Y_emd_temp_imf, 2) + residual_emd;
    Y_emd_temp = reshape(Y_emd_temp, size(Y(:, :, 1)));
    
    current_rmse_f = sqrt(mean((Y_emd_temp(1:100)' - sum_segment_1_100(:)').^2));
    if current_rmse_f < best_rmse_f_emd
        best_rmse_f_emd = current_rmse_f; best_Y_emd = Y_emd_temp; best_mult_emd = mult;
    end
end
Y_emd = best_Y_emd;
fprintf('EMD     optimal threshold coefficient: %.2f (corresponding minimum RMSE_F: %.4f)\n', best_mult_emd, best_rmse_f_emd);
emd_time = toc;

%% 3. VMD denoising (grid search for optimal number of decomposition modes K)
tic
best_rmse_f_vmd = inf; best_Y_vmd = []; best_K_vmd = 0;

for K_val = 2:6 % Traverse number of modes K
    try
        [imfs_vmd, ~] = vmd(Y(:, :, 1), 'NumIMF', K_val);
        corrs = zeros(1, K_val);
        for i = 1:K_val
            corr_mat = corrcoef(Y(:, :, 1), imfs_vmd(:, i));
            corrs(i) = corr_mat(1, 2);
        end
        corr_thr = 0.7 * max(corrs);
        selected_modes = corrs > corr_thr;
        if sum(selected_modes) == 0
            [~, idx] = max(corrs);
            selected_modes(idx) = true;
        end
        Y_vmd_temp = sum(imfs_vmd(:, selected_modes), 2);
        Y_vmd_temp = reshape(Y_vmd_temp, size(Y(:, :, 1)));
        
        current_rmse_f = sqrt(mean((Y_vmd_temp(1:100)' - sum_segment_1_100(:)').^2));
        if current_rmse_f < best_rmse_f_vmd
            best_rmse_f_vmd = current_rmse_f; best_Y_vmd = Y_vmd_temp; best_K_vmd = K_val;
        end
    catch
        continue; % Prevent VMD errors for specific K values
    end
end
Y_vmd = best_Y_vmd;
fprintf('VMD     optimal number of decomposition modes K: %d    (corresponding minimum RMSE_F: %.4f)\n', best_K_vmd, best_rmse_f_vmd);
vmd_time = toc;

%% 4. TV (Total Variation) denoising (grid search for regularization parameter lambda)
tic
best_rmse_f_tv = inf; best_Y_tv = []; best_lambda_tv = 0;
iter_tv = 500; % Set number of iterations to 500 to speed up search

for lambda_val = 0.1:0.2:2.5 % Traverse regularization penalty terms
    Y_tv_temp = tv_denoise_1d(Y(:, :, 1), lambda_val, iter_tv);
    Y_tv_temp = reshape(Y_tv_temp, size(Y(:, :, 1)));
    
    current_rmse_f = sqrt(mean((Y_tv_temp(1:100)' - sum_segment_1_100(:)').^2));
    if current_rmse_f < best_rmse_f_tv
        best_rmse_f_tv = current_rmse_f; best_Y_tv = Y_tv_temp; best_lambda_tv = lambda_val;
    end
end
Y_tv = best_Y_tv;
fprintf('TV      optimal regularization lambda: %.2f (corresponding minimum RMSE_F: %.4f)\n', best_lambda_tv, best_rmse_f_tv);
tv_time = toc;

%% 5. Sparse representation denoising (grid search for optimal hard threshold coefficient)
tic
best_rmse_f_sp = inf; best_Y_sp = []; best_mult_sp = 0;
y = Y(:, :, 1); y_col = y(:);
diff_y = diff(y_col);
sigma = median(abs(diff_y)) / 0.6745;
C = dct(y_col);

for mult = 1.0:0.5:6.0 % Traverse threshold multipliers
    thr = mult * sigma;
    C_sparse = C .* (abs(C) >= thr);
    y_denoised = idct(C_sparse);
    Y_sp_temp = reshape(y_denoised, size(y));
    
    current_rmse_f = sqrt(mean((Y_sp_temp(1:100)' - sum_segment_1_100(:)').^2));
    if current_rmse_f < best_rmse_f_sp
        best_rmse_f_sp = current_rmse_f; best_Y_sp = Y_sp_temp; best_mult_sp = mult;
    end
end
Y_sparse = best_Y_sp;
fprintf('Sparse  optimal threshold multiplier: %.2f (corresponding minimum RMSE_F: %.4f)\n', best_mult_sp, best_rmse_f_sp);
fprintf('-----------------------------------------------------------------\n');
sparse_time = toc;

%% Calculate IOSNR, RMSE, MAE, SNR, NCC (strictly retain your original calculation and evaluation framework)
% Extract data segment 550-900
sum_segment_550_900 = original_signal(550:900); 

% Initialize arrays for storing metrics (6 methods: original + 5 filtered)
num_methods = 6;
snr_550_900_values = zeros(1, num_methods);
global_snr_values = zeros(1, num_methods);
ncc_local_values = zeros(1, num_methods);
ncc_global_values = zeros(1, num_methods);
rmse_values = zeros(1, num_methods);
mae_values = zeros(1, num_methods);
iosnr_values = zeros(1, num_methods);
snr_1_100_values = zeros(1, num_methods);
mae_1_100_values = zeros(1, num_methods);
iosnr_1_100_values = zeros(1, num_methods);
rmse_1_100_values = zeros(1, num_methods);

% New: local metrics for the feature region (550-900)
rmse_550_900_values = zeros(1, num_methods);
mae_550_900_values  = zeros(1, num_methods);
iosnr_550_900_values= zeros(1, num_methods);

% Store all processed signals in a cell array for unified loop calculation
signals_to_evaluate = {
    original_signal, ...    % 1
    Y_wt, ...               % 2 Wavelet (optimal RMSE_F)
    Y_emd, ...              % 3 EMD (optimal RMSE_F)
    Y_vmd, ...              % 4 VMD (optimal RMSE_F)
    Y_tv, ...               % 5 TV (optimal RMSE_F)
    Y_sparse                % 6 Sparse representation (optimal RMSE_F)
};

% Unified NCC segment length
segment_length = 30;

% Loop to calculate all metrics
for m = 1:num_methods
    current_signal = signals_to_evaluate{m};
    
    seg_550_900 = current_signal(550:900);
    seg_1_100  = current_signal(1:100);   % Unified first 100 points
    
    % Call unified NCC function (returns global and local)
    [ncc_g, ncc_l_vec] = calculate_ncc(original_signal, current_signal, segment_length);
    ncc_global_values(m) = ncc_g;
    ncc_local_values(m)  = mean(ncc_l_vec);   % Local mean over segments
    
    if m == 1
        % Original signal compared with reference_signal
        snr_550_900_values(m) = 10 * log10(mean(sum_segment_550_900.^2) / mean((reference_signal(550:900) - sum_segment_550_900).^2));
        global_snr_values(m) = 10 * log10(mean(original_signal.^2) / mean((reference_signal - original_signal).^2));
        rmse_values(m) = sqrt(mean((reference_signal - original_signal).^2));
        mae_values(m) = mean(abs(reference_signal - original_signal));
        numerator = sum((reference_signal - original_signal).^2) + 1e-10;
        denominator = sum((reference_signal - original_signal).^2) + 1e-10;
        iosnr_values(m) = 10 * log10(numerator / denominator);
        
        % First 100 points metrics
        snr_1_100_values(m) = 10 * log10(mean(sum_segment_1_100.^2) / mean((reference_signal(1:100) - sum_segment_1_100).^2));
        mae_1_100_values(m) = mean(abs(reference_signal(1:100) - sum_segment_1_100));
        iosnr_1_100_values(m) = 10 * log10(sum((reference_signal(1:100) - sum_segment_1_100).^2 + 1e-10) / sum((reference_signal(1:100) - sum_segment_1_100).^2 + 1e-10));
        rmse_1_100_values(m) = sqrt(mean((reference_signal(1:100) - sum_segment_1_100).^2));
        
        % Feature region (550-900) metrics (same calculation as flat region)
        rmse_550_900_values(m) = sqrt(mean((reference_signal(550:900) - sum_segment_550_900).^2));
        mae_550_900_values(m)  = mean(abs(reference_signal(550:900) - sum_segment_550_900));
        iosnr_550_900_values(m)= 10 * log10(sum((reference_signal(550:900) - sum_segment_550_900).^2 + 1e-10) / ...
                                             sum((reference_signal(550:900) - sum_segment_550_900).^2 + 1e-10));
    else
        % Other filtering algorithms
        snr_550_900_values(m) = 10 * log10(mean(sum_segment_550_900.^2) / mean((seg_550_900 - sum_segment_550_900).^2));
        global_snr_values(m) = 10 * log10(mean(original_signal.^2) / mean((current_signal - original_signal).^2));
        rmse_values(m) = sqrt(mean((current_signal - reference_signal).^2));
        mae_values(m) = mean(abs(current_signal - reference_signal));
        numerator = sum((current_signal - reference_signal).^2) + 1e-10;
        denominator = sum((current_signal - original_signal).^2) + 1e-10;
        iosnr_values(m) = 10 * log10(numerator / denominator);
        
        % First 100 points metrics
        snr_1_100_values(m) = 10 * log10(mean(sum_segment_1_100.^2) / mean((seg_1_100 - sum_segment_1_100).^2));
        mae_1_100_values(m) = mean(abs(seg_1_100 - sum_segment_1_100));
        iosnr_1_100_values(m) = 10 * log10(sum((reference_signal(1:100) - sum_segment_1_100).^2 + 1e-10) / ...
                                           sum((current_signal(1:100) - sum_segment_1_100).^2 + 1e-10));
        rmse_1_100_values(m) = sqrt(mean((current_signal(1:100) - sum_segment_1_100).^2));
        
        % Feature region (550-900) metrics
        rmse_550_900_values(m) = sqrt(mean((seg_550_900 - sum_segment_550_900).^2));
        mae_550_900_values(m)  = mean(abs(seg_550_900 - sum_segment_550_900));
        iosnr_550_900_values(m)= 10 * log10(sum((reference_signal(550:900) - sum_segment_550_900).^2 + 1e-10) / ...
                                             sum((seg_550_900 - sum_segment_550_900).^2 + 1e-10));
    end
end

% Noise estimation
noise_signal = reference_signal - original_signal;
noise_rmse = sqrt(mean(noise_signal.^2));
fprintf('Noise RMSE: %.4f\n', noise_rmse);

%% ====== Output full metric comparison table ======
% Algorithm abbreviations
method_names = {'Original','Wavelet','EMD','VMD','TV','Sparse'};
col_width = 14;  % Column width

% Print header
fprintf('\n============================================ Denoising Algorithm Comparison Results under Optimal RMSE_F ============================================\n');
fprintf('%-20s', 'Region/Metric');
for i = 1:num_methods
    fprintf('%-*s', col_width, method_names{i});
end
fprintf('\n');
fprintf('----------------------------------------------------------------------------------------------------------------\n');

% Flat region (1-100)
fprintf('[Flat Region (1-100)]\n');
fprintf('%-20s', 'RMSE_F');
for i = 1:num_methods
    fprintf('%-*.4f', col_width, rmse_1_100_values(i));
end
fprintf('\n%-20s', 'SNR_F (dB)');
for i = 1:num_methods
    fprintf('%-*.4f', col_width, snr_1_100_values(i));
end
fprintf('\n%-20s', 'MAE_F');
for i = 1:num_methods
    fprintf('%-*.4f', col_width, mae_1_100_values(i));
end
fprintf('\n%-20s', 'IOSNR_F (dB)');
for i = 1:num_methods
    fprintf('%-*.4f', col_width, iosnr_1_100_values(i));
end
fprintf('\n----------------------------------------------------------------------------------------------------------------\n');

% Feature region (550-900)
fprintf('[Feature Region (550-900)]\n');
fprintf('%-20s', 'RMSE_D');
for i = 1:num_methods
    fprintf('%-*.4f', col_width, rmse_550_900_values(i));
end
fprintf('\n%-20s', 'SNR_D (dB)');
for i = 1:num_methods
    fprintf('%-*.4f', col_width, snr_550_900_values(i));
end
fprintf('\n%-20s', 'MAE_D');
for i = 1:num_methods
    fprintf('%-*.4f', col_width, mae_550_900_values(i));
end
fprintf('\n%-20s', 'IOSNR_D (dB)');
for i = 1:num_methods
    fprintf('%-*.4f', col_width, iosnr_550_900_values(i));
end
fprintf('\n----------------------------------------------------------------------------------------------------------------\n');

% Global metrics
fprintf('[Global Metrics]\n');
fprintf('%-20s', 'Global RMSE');
for i = 1:num_methods
    fprintf('%-*.4f', col_width, rmse_values(i));
end
fprintf('\n%-20s', 'Global SNR (dB)');
for i = 1:num_methods
    fprintf('%-*.4f', col_width, global_snr_values(i));
end
fprintf('\n%-20s', 'Global MAE');
for i = 1:num_methods
    fprintf('%-*.4f', col_width, mae_values(i));
end
fprintf('\n%-20s', 'Global IOSNR (dB)');
for i = 1:num_methods
    fprintf('%-*.4f', col_width, iosnr_values(i));
end
fprintf('\n%-20s', 'Global NCC');
for i = 1:num_methods
    fprintf('%-*.4f', col_width, ncc_global_values(i));
end
fprintf('\n================================================================================================================\n');

%% Plotting
figure;
hold on;
plot(squeeze(data_sum_signal), 'k', 'LineWidth', 2); % Original signal black thick line
plot(squeeze(Y_wt), '-', 'LineWidth', 1);
plot(squeeze(Y_emd), '-', 'LineWidth', 1);
plot(squeeze(Y_vmd), '-', 'LineWidth', 1);
plot(squeeze(Y_tv), '-', 'LineWidth', 1);
plot(squeeze(Y_sparse), '-', 'LineWidth', 1);
title('Comparison of Multiple Filtering Algorithms (Optimal RMSE_F State)');
xlabel('Time point');
ylabel('Amplitude');
legend('Noisy signal', 'Wavelet threshold', 'EMD threshold', 'VMD', 'TV total variation', 'Sparse representation');
grid on;

%% ====== Save all filtering results to Excel files (in the script folder) ======
% Get the folder path of the current script
script_dir = fileparts(mfilename('fullpath'));

% Extract SNR value from the loaded noise file name (e.g., 'noisy_signal_SNR15.mat' extracts 15)
noise_file_name = 'noisy_signal_SNR15.mat';   % Consistent with load
snr_match = regexp(noise_file_name, 'SNR(\d+)', 'tokens');
if ~isempty(snr_match)
    snr_value = snr_match{1}{1};
else
    snr_value = 'unknown';
end

% Save wavelet threshold result
T_wt = table(Y_wt(:), 'VariableNames', {'Wavelet'});
writetable(T_wt, fullfile(script_dir, ['Wavelet_SNR', snr_value, '.xlsx']));

% Save EMD threshold result
T_emd = table(Y_emd(:), 'VariableNames', {'EMD'});
writetable(T_emd, fullfile(script_dir, ['EMD_SNR', snr_value, '.xlsx']));

% Save VMD result
T_vmd = table(Y_vmd(:), 'VariableNames', {'VMD'});
writetable(T_vmd, fullfile(script_dir, ['VMD_SNR', snr_value, '.xlsx']));

% Save TV total variation result
T_tv = table(Y_tv(:), 'VariableNames', {'TV'});
writetable(T_tv, fullfile(script_dir, ['TV_SNR', snr_value, '.xlsx']));

% Save sparse representation result
T_sp = table(Y_sparse(:), 'VariableNames', {'Sparse'});
writetable(T_sp, fullfile(script_dir, ['Sparse_SNR', snr_value, '.xlsx']));

fprintf('All filtering results saved to folder: %s\n', script_dir);

%% --- Local handwritten core algorithm subfunctions ---
% 1. 1D TV denoising
function x = tv_denoise_1d(y, lambda, num_iter)
    y = y(:); 
    x = y;
    dt = 0.1; 
    for iter = 1:num_iter
        ux = [diff(x); 0];
        ux_norm = sqrt(ux.^2 + 1e-8); 
        p = ux ./ ux_norm;
        div_p = [p(1); diff(p)];
        x = x + dt * (div_p - lambda * (x - y));
    end
end

% 2. 1D sparse representation denoising
function x = sparse_denoise_1d(y, K)
    y_col = y(:);
    C = dct(y_col); 
    [~, idx] = sort(abs(C), 'descend');
    C_sparse = zeros(size(C));
    C_sparse(idx(1:K)) = C(idx(1:K));
    x = idct(C_sparse);
    x = reshape(x, size(y));
end

%% --- Unified NCC calculation subfunction ---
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