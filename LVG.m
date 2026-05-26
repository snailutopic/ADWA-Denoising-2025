clc; clear;
%%%%%%%%%% Read simulation data %%%%%%%%%%%%%
load('noisy_signal_SNR15.mat'); % Load data, variable noisy_signal will appear in workspace
data = noisy_signal;

load('original_signal.mat'); % Load data, variable sum_signal will appear in workspace
data_sum_signal = sum_signal; 

%%

% Get the size of the data
arraySize = size(data);
numDims = ndims(data);
% If the data is a 1D array (row or column vector), convert it to a 3D array
if numDims == 1
    % Convert to 3D array 1×1×n
    data3D = reshape(data, [1, 1, size(data)]);
elseif numDims == 2
    % Convert to 3D array m×n×1
    data3D = reshape(data, [size(data), 1]);
else
    % Data is already a 3D array, no conversion needed
    data3D = data;
end
% Get the size of the 3D array
PageSize = size(data3D, 3); % Number of pages
Rows = size(data3D, 1);     % Number of rows
Columns = size(data3D, 2);  % Number of columns
% Output array results
fprintf('Rows: %d, Columns: %d, Pages: %d\n', Rows, Columns, PageSize);

% Define parameters
Y = zeros(Rows, Columns, PageSize); % Initialize a 3D input array
Y(:, :, 1) = data; % Fill the first page of the 3D array with data
M = [PageSize, Rows, Columns];% Get the size of the 3D array
% Remember to modify the subsequent parameters each time changes are made
N1 = 3; % Set filter window size

M0 = M(1);
M1 = M(2);
M2 = M(3);
Z1 = [Rows, Columns]; % Structure map data subset, equivalent to extracting rows and columns of M
Z2 = min(Z1);% Maximum and minimum values of the structure map array, extract the minimum
X1 = 2*N1+1;% Structure map calculation framework
X2 = (Z2-1)/2;% Structure map calculation framework
if Z2 > X1
        % Z3 = true; % If Z2 is greater than X1, return true, Z3 is the structure map guidance array
            Z3 = false;
    else
        % Z3 = false; % Otherwise return false
            Z3 = true;
end

if Z3 == true
    Z4 = N1;% Z4 is the structure map initialization array
else
    Z4 = X2;
end
N = Z4;% Actual filter window size input to the system
initial_window = N; % Initial window size
adaptive_windows = zeros(1, size(Y, 3));
for i = 1:size(Y, 2)
    adaptive_windows(i) = adaptive_window(Y(1, i, 1), initial_window);
end

Gx = zeros(Rows, Columns); % Initialize a 3D array of the same size as M
Gy = zeros(Rows, Columns); % Initialize a 3D array of the same size as M
Gx(1,:) = data; % Initialize a 3D array of the same size as M

sigmaP = 8; 
sigmaA = 90; 
sigmaG = 7.2; 
SigmaG2 = sigmaG^2;
SigmaA2 = sigmaA^2;
SigmaP2 = sigmaP^2;

% Dynamically set SPS
if max(abs(diff(Y))) > 2 * sigmaG
    SPS = 1; % If there is obvious impulse noise in the signal, enable anti-impulse selection
else
    SPS = 0; % Otherwise, use the original signal directly
end

% Calculation process
% Smoothing filter
Sx = zeros(Rows, Columns, PageSize);
% Create a waitbar
h = waitbar(0, 'Processing data...');
for page = 1:Columns
    % Update waitbar
    waitbar(page/Columns, h, sprintf('Completed %d%%', round(page/Columns*100)));
    % Get the adaptive window size for the current page
    current_window = adaptive_windows(page);

    % Recalculate relevant parameters based on the adaptive window size
    Z1 = [Rows, Columns];
    Z2 = min(Z1);
    X1 = 2*current_window + 1;
    X2 = (Z2-1)/2;
    if Z2 > X1
        Z3 = false;
    else
        Z3 = true;
    end

    if Z3 == true
        Z4 = current_window;
    else
        Z4 = X2;
    end
    N = Z4;

    Gx = zeros(Rows, Columns); % Initialize a 3D array of the same size as M
    Gy = zeros(Rows, Columns); % Initialize a 3D array of the same size as M
    Gx(1,:) = data; % Initialize a 3D array of the same size as M

    % Dynamically set SPS
    if max(abs(diff(Y))) > 2 * sigmaG
        SPS = 1; % If there is obvious impulse noise in the signal, enable anti-impulse selection
    else
        SPS = 0; % Otherwise, use the original signal directly
    end

    % Calculation process
    for j1 = 0:M1-1
        if j1 < N
            is1 = N - j1;
            ie1 = 2 * N;

        elseif j1 < M1 - N
            is1 = 0;
            ie1 = 2 * N;
        else
            is1 = 0;
            ie1 = M1 - j1 + N - 1;
        end

        for j2 = 0:M2-1
            if j2 < N
                is2 = N - j2;
                ie2 = 2 * N;
            elseif j2 < M2 - N
                is2 = 0;
                ie2 = 2 * N;
            else
                is2 = 0;
                ie2 = M2 - j2 + N - 1;
            end

            Yj1j2 = zeros(M0, 1); % Initialize Yj1j2 as a zero array
            Gxj1j2 = zeros(M0, 1); % Initialize Gx1j2 as a zero array
            Gyj1j2 = zeros(M0, 1); % Initialize Gyj1j2 as a zero array
            deltaA = zeros(M0, 1); % Initialize deltaA as a zero array
            EWiYi = zeros(M0, 1); % Initialize EWiYi as a zero array
            EWi = 0; % Initialize EWi
            if SPS == 0
                for p=0:M0-1
                     Yj1j2(p+1) = Y(j1+1, j2+1, p+1);
                     Gxj1j2 = Gx(j1+1,j2+1);
                     Gyj1j2 = Gy(j1+1,j2+1);
                end
            else
                if j1 == 0 ||j1 ==M1-1 || j2==0 || j2==M2-1
                     for p = 0:M0-1
                         Yj1j2(p+1) = Y(j1+1, j2+1, p+1); 
                         Gxj1j2 = Gx(j1+1,j2+1);
                         Gyj1j2 = Gy(j1+1,j2+1);
                     end
                else
                    for p=0:M0-1
                        Yj1j2(p+1) = (Y(j1, j2+1, p+1) + Y(j1+2, j2+1, p+1) + Y(j1+1, j2+2, p+1))/3; 
                        Gxj1j2 = Gx(j1+1,j2+1);
                        Gyj1j2 = Gy(j1+1,j2+1);
                    end
                end
            end

            for p=0:M0-1
                for i1 = is1 : ie1 -1
                    for i2 = is2 : ie2 -1
                        % Calculate relative positions
                        dx = N - i1;
                        dy = N - i2;
                        % temp1 = N - i1;
                        % temp2 = N - i2;
                        % Calculate squared phase positions
                        deltaL2 = dx^2 + dy^2;
                        deltaP2 = dx^2 + dy^2;
                        Aj1j2D = 0;
                        Ai1i2D = 0;
                            % for p1 =0:M0-1
                            %     Aj1j2D = Aj1j2D + Yj1j2(p1+1)^2;
                            %     Ai1i2D = Ai1i2D + Y(j1-N+i1+1,j2-N+i2+1,p1+1)^2;
                            % end
                            % for p1 =0:M0-1
                                Aj1j2D = Aj1j2D + Yj1j2(1)^2;
                                Ai1i2D = Ai1i2D + Y(1,j2-N+i2+1,1)^2;
                            % end
                        % Assign distance squared
                        dA = sqrt(Aj1j2D)-sqrt(Ai1i2D);% Assign distance squared
                        deltaA2 = dA^2;
                        % Gradient distance squared
                        % Gxi1i2 = Gx(j1-N+i1+1,j2-N+i2+1);
                        % Gyi1i2 = Gy(j1-N+i1+1,j2-N+i2+1);
                        Gxi1i2 = Gx(1,j2-N+i2+1);
                        Gyi1i2 = Gy(1,j2-N+i2+1);
                        deltaG2 = (Gxi1i2-Gxj1j2)^2+(Gyi1i2-Gyj1j2)^2;
                        Wi = exp(-(deltaP2/SigmaP2)-(deltaA2/SigmaA2)-(deltaG2/SigmaG2));% Calculate weight function
                            % for p2=0:M0-1
                            %         EWiYi(p2+1)+Wi*Y(j1-N+i1+1,j2-N+i2+1,p2+1);
                            % end
                            % for p2=0:M0-1
                         EWiYi = EWiYi+Wi*Y(1,j2-N+i2+1,1);
                         EWi = EWi+Wi;
                            % end
                    end                
                end
            end

            for p = 0:M0-1
                if EWi == 0
                    Sx(p+1, j2+1) = Y(1, j2+1, 1);
                else
                    Sx(p+1, j2+1) = EWiYi(p+1) / EWi;
                end
            end
        end
    end
end
Sx_combined = zeros(Rows, Columns, PageSize); 
Sx_smoothed = zeros(Rows, Columns, PageSize); 

for page = 1:PageSize
    Sx_combined(:,:,page) = medfilt1(squeeze(Sx(:,:,page)), 15, Wi, 2, 'omitnan', 'truncate');
    Sx_smoothed(:,:,page) = imgaussfilt(Sx_combined(:,:,page), 200, 'FilterSize', 5);
end

diff_values = zeros(Rows, Columns); 

for i = 1:Rows
    for j = 1:Columns
        diff_value = abs(Sx_smoothed(i, j, 1) - data(i, j));
        diff_values(i, j) = diff_value; % Store the difference
        if diff_value > 45 
            Sx_smoothed(i, j, 1) = data(i, j);
        end
    end
end

% Close the waitbar
close(h);

%% Calculate metrics: original signal (noisy) vs. LVG filtered signal
original_signal = data_sum_signal;        % Clean signal
reference_signal = data;                  % Noisy signal (input)
filtered_signal_smoothed = squeeze(Sx_smoothed(:, :, 1)); % LVG filtering result

% Common segmented data
seg_clean_1_100 = original_signal(1:100);
seg_clean_550_900 = original_signal(550:900);

seg_noisy_1_100 = reference_signal(1:100);
seg_noisy_550_900 = reference_signal(550:900);

seg_lvg_1_100 = filtered_signal_smoothed(1:100);
seg_lvg_550_900 = filtered_signal_smoothed(550:900);

% ---------- Local metrics of the original (noisy) signal ----------
% Flat region
rmse_noisy_flat = sqrt(mean((seg_noisy_1_100 - seg_clean_1_100).^2));
snr_noisy_flat = 10*log10(mean(seg_clean_1_100.^2) / mean((seg_noisy_1_100 - seg_clean_1_100).^2));
mae_noisy_flat = mean(abs(seg_noisy_1_100 - seg_clean_1_100));
% IOSNR: for the noisy signal relative to itself, numerator = denominator, result 0 dB
iosnr_noisy_flat = 0;

% Feature region
rmse_noisy_feat = sqrt(mean((seg_noisy_550_900 - seg_clean_550_900).^2));
snr_noisy_feat = 10*log10(mean(seg_clean_550_900.^2) / mean((seg_noisy_550_900 - seg_clean_550_900).^2));
mae_noisy_feat = mean(abs(seg_noisy_550_900 - seg_clean_550_900));
iosnr_noisy_feat = 0;

% ---------- Local metrics of the LVG filtered signal ----------
% Flat region
rmse_lvg_flat = sqrt(mean((seg_lvg_1_100 - seg_clean_1_100).^2));
snr_lvg_flat = 10*log10(mean(seg_clean_1_100.^2) / mean((seg_lvg_1_100 - seg_clean_1_100).^2));
mae_lvg_flat = mean(abs(seg_lvg_1_100 - seg_clean_1_100));
iosnr_lvg_flat = 10*log10( sum((seg_lvg_1_100 - seg_noisy_1_100).^2 + eps) / ...
                           sum((seg_lvg_1_100 - seg_clean_1_100).^2 + eps) );

% Feature region
rmse_lvg_feat = sqrt(mean((seg_lvg_550_900 - seg_clean_550_900).^2));
snr_lvg_feat = 10*log10(mean(seg_clean_550_900.^2) / mean((seg_lvg_550_900 - seg_clean_550_900).^2));
mae_lvg_feat = mean(abs(seg_lvg_550_900 - seg_clean_550_900));
iosnr_lvg_feat = 10*log10( sum((seg_lvg_550_900 - seg_noisy_550_900).^2 + eps) / ...
                           sum((seg_lvg_550_900 - seg_clean_550_900).^2 + eps) );

% ---------- Global metrics ----------
% Global original signal
rmse_noisy_global = sqrt(mean((reference_signal - original_signal).^2));
signal_power = mean(original_signal.^2);
snr_noisy_global = 10*log10(signal_power / (mean((reference_signal - original_signal).^2) + eps));
mae_noisy_global = mean(abs(reference_signal - original_signal));
iosnr_noisy_global = 0;   % The IOSNR of the noisy signal itself is 0
[ncc_noisy_global, ~] = calculate_ncc(original_signal, reference_signal, 30);

% Global LVG
rmse_lvg_global = sqrt(mean((filtered_signal_smoothed - original_signal).^2));
snr_lvg_global = 10*log10(signal_power / (mean((filtered_signal_smoothed - original_signal).^2) + eps));
mae_lvg_global = mean(abs(filtered_signal_smoothed - original_signal));
iosnr_lvg_global = 10*log10( sum((filtered_signal_smoothed - reference_signal).^2 + eps) / ...
                             sum((filtered_signal_smoothed - original_signal).^2 + eps) );
[ncc_lvg_global, ~] = calculate_ncc(original_signal, filtered_signal_smoothed, 30);

% Original noise RMSE (for reference)
noise_rmse = rmse_noisy_global;

%% ====== Output full metric comparison table ======
col_width = 14;  % Column width
method1 = 'Original (Noisy)';
method2 = 'LVG Filtered';

fprintf('\n============================================ Denoising Algorithm Comparison Results ============================================\n');
fprintf('%-20s %-*s %-*s\n', 'Region/Metric', col_width, method1, col_width, method2);
fprintf('----------------------------------------------------------------------------------------------------------------\n');

% Flat region (1-100)
fprintf('[Flat Region (1-100)]\n');
fprintf('%-20s %-*.4f %-*.4f\n', 'RMSE_F', col_width, rmse_noisy_flat, col_width, rmse_lvg_flat);
fprintf('%-20s %-*.4f %-*.4f\n', 'SNR_F (dB)', col_width, snr_noisy_flat, col_width, snr_lvg_flat);
fprintf('%-20s %-*.4f %-*.4f\n', 'MAE_F', col_width, mae_noisy_flat, col_width, mae_lvg_flat);
fprintf('%-20s %-*.4f %-*.4f\n', 'IOSNR_F (dB)', col_width, iosnr_noisy_flat, col_width, iosnr_lvg_flat);
fprintf('----------------------------------------------------------------------------------------------------------------\n');

% Feature region (550-900)
fprintf('[Feature Region (550-900)]\n');
fprintf('%-20s %-*.4f %-*.4f\n', 'RMSE_D', col_width, rmse_noisy_feat, col_width, rmse_lvg_feat);
fprintf('%-20s %-*.4f %-*.4f\n', 'SNR_D (dB)', col_width, snr_noisy_feat, col_width, snr_lvg_feat);
fprintf('%-20s %-*.4f %-*.4f\n', 'MAE_D', col_width, mae_noisy_feat, col_width, mae_lvg_feat);
fprintf('%-20s %-*.4f %-*.4f\n', 'IOSNR_D (dB)', col_width, iosnr_noisy_feat, col_width, iosnr_lvg_feat);
fprintf('----------------------------------------------------------------------------------------------------------------\n');

% Global metrics
fprintf('[Global Metrics]\n');
fprintf('%-20s %-*.4f %-*.4f\n', 'Global RMSE', col_width, rmse_noisy_global, col_width, rmse_lvg_global);
fprintf('%-20s %-*.4f %-*.4f\n', 'Global SNR (dB)', col_width, snr_noisy_global, col_width, snr_lvg_global);
fprintf('%-20s %-*.4f %-*.4f\n', 'Global MAE', col_width, mae_noisy_global, col_width, mae_lvg_global);
fprintf('%-20s %-*.4f %-*.4f\n', 'Global IOSNR (dB)', col_width, iosnr_noisy_global, col_width, iosnr_lvg_global);
fprintf('%-20s %-*.4f %-*.4f\n', 'Global NCC', col_width, ncc_noisy_global, col_width, ncc_lvg_global);
fprintf('================================================================================================================\n');
fprintf('Note: Original noise RMSE is: %.4f\n', noise_rmse);

%% Plotting
figure;
hold on;
plot(squeeze(data), 'b', 'LineWidth', 1.5); 
plot(squeeze(Sx_smoothed(:, :, 1)), 'g', 'LineWidth', 1.5); 
title('LVG');
xlabel('Time point');
ylabel('Value');
legend('Noisy signal', 'LVG filtered signal');
grid on;
%% ====== Save filtering result to Excel file (LVG) ======
% 1. Get the folder path of the current script
script_dir = fileparts(mfilename('fullpath'));

% 2. Extract the SNR value from the loaded noise file name (e.g., 'noisy_signal_SNR15.mat' extracts 15)
noise_file_name = 'noisy_signal_SNR15.mat';   % Consistent with the file name in load
snr_match = regexp(noise_file_name, 'SNR(\d+)', 'tokens');
if ~isempty(snr_match)
    snr_value = snr_match{1}{1};
else
    snr_value = 'unknown';
end

% 3. Prepare the LVG filtering result to save (convert to column vector)
signal_lvg = filtered_signal_smoothed(:);   % Squeezed LVG result

% 4. Generate a labeled table (indicating the algorithm)
T_lvg = table(signal_lvg, 'VariableNames', {'LVG_Filtered'});

% 5. Generate the full path in the script directory and write to Excel
file_lvg = fullfile(script_dir, ['3LVG_SNR', snr_value, '.xlsx']);
writetable(T_lvg, file_lvg);

% 6. Prompt the save location
fprintf('Filtering result saved to: %s\n', file_lvg);
%% Define function to compute global and local NCC
function [ncc_global, ncc_local] = calculate_ncc(reference_signal, filtered_signal, segment_length)
    % Compute global NCC
    mean_ref = mean(reference_signal(:));
    mean_fil = mean(filtered_signal(:));
    covariance = mean((reference_signal(:) - mean_ref) .* (filtered_signal(:) - mean_fil));
    std_ref = std(reference_signal(:));
    std_fil = std(filtered_signal(:));
    ncc_global = covariance / (std_ref * std_fil + 1e-10);
    
    % Compute local NCC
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