% =========================================================================
% Ultimate Automated Monte Carlo Experimental Framework: Full-Dimensional Evaluation of LVG vs LVM' vs LVGM
% Includes 5 noise types, 3 algorithms, 14 metrics, execution time, and dynamic boxplot generation
% =========================================================================
clc; clear; close all;

% 1. Load clean signal
data_clean = load('original_signal.mat');
varNames = fieldnames(data_clean);
userVars = varNames(~startsWith(varNames, '__'));
clean_signal = data_clean.(userVars{1});
clean_signal = clean_signal(:)';   % 1×N row vector

% 2. Experimental global parameters
N_MC = 100; % Test stage use 10, for final results change to 1000

% 3. Define noise configuration matrix to traverse
noise_configs = {
    'gaussian',       15,   'Gaussian (SNR:15dB)';
    'gaussian',       30,   'Gaussian (SNR:30dB)';
    'multiplicative', 0.05, 'Multiplicative (sigma:0.05)';
    'multiplicative', 0.1,  'Multiplicative (sigma:0.10)';
    'shot',           0,    'Shot (Random Intensity)'
};

num_configs = size(noise_configs, 1);
num_algos = 3; 
fprintf('========== Monte Carlo Experimental Full-Dimensional and Time Cost Summary (Repeats: %d) ==========\n\n', N_MC);

% ==================== Dedicated storage matrices for plotting ====================
plot_rmse_g_mean = zeros(num_configs, num_algos); 
plot_rmse_g_std  = zeros(num_configs, num_algos);
raw_rmse_g       = zeros(N_MC, num_configs, num_algos); % Raw scatter points for boxplot
plot_x_labels    = cell(1, num_configs);
algo_names       = {'LVG (Baseline)', '3-ADWA (LVM'')', '4-ADWA (LVGM)'};
% ========================================================================

% 4. Outer large loop: traverse all noise configurations
for c = 1:num_configs
    current_type = noise_configs{c, 1};
    current_param = noise_configs{c, 2};
    display_name = noise_configs{c, 3};
    plot_x_labels{c} = display_name;
    
    fprintf('Running Monte Carlo simulation for [%s], please wait...\n', display_name);
    
    % Initialize storage matrices (13 metrics + 1 time)
    % Metric distribution: [F_RMSE, F_SNR, F_MAE, F_IOSNR, D_RMSE, D_SNR, D_MAE, D_IOSNR, G_RMSE, G_SNR, G_MAE, G_IOSNR, G_NCC, Time]
    res_LVG  = zeros(N_MC, 14);
    res_LVM  = zeros(N_MC, 14);
    res_LVGM = zeros(N_MC, 14);
    
    % Inner loop: Monte Carlo test
    for mc = 1:N_MC
        noisy = add_noise(clean_signal, current_type, current_param);
        
        % --- Run algorithms and time them ---
        tic; f_LVG  = LVG_filter(noisy);  t_LVG = toc;
        tic; f_LVM  = ADWA_filter(noisy, 'LVM');  t_LVM = toc;
        tic; f_LVGM = ADWA_filter(noisy, 'LVGM'); t_LVGM = toc;
        
        % --- Unified metric calculation function ---
        % Arguments: filtered signal, noisy signal, reference signal, time
        calc_all = @(fil, ns, rf, time) [ ...
            sqrt(mean((fil(1:100)-rf(1:100)).^2)), ...        % 1. F_RMSE
            10*log10(mean(rf(1:100).^2)/(mean((fil(1:100)-rf(1:100)).^2)+1e-10)), ... % 2. F_SNR
            mean(abs(fil(1:100)-rf(1:100))), ...               % 3. F_MAE
            10*log10((sum((ns(1:100)-rf(1:100)).^2)+1e-10)/(sum((fil(1:100)-rf(1:100)).^2)+1e-10)), ... % 4. F_IOSNR
            sqrt(mean((fil(550:900)-rf(550:900)).^2)), ...     % 5. D_RMSE
            10*log10(mean(rf(550:900).^2)/(mean((fil(550:900)-rf(550:900)).^2)+1e-10)), ... % 6. D_SNR
            mean(abs(fil(550:900)-rf(550:900))), ...            % 7. D_MAE
            10*log10((sum((ns(550:900)-rf(550:900)).^2)+1e-10)/(sum((fil(550:900)-rf(550:900)).^2)+1e-10)), ... % 8. D_IOSNR
            sqrt(mean((fil-rf).^2)), ...                       % 9. G_RMSE
            10*log10(mean(rf.^2)/(mean((fil-rf).^2)+1e-10)), ... % 10. G_SNR
            mean(abs(fil-rf)), ...                             % 11. G_MAE
            10*log10((sum((ns-rf).^2)+1e-10)/(sum((fil-rf).^2)+1e-10)), ... % 12. G_IOSNR
            corr(rf', fil'), ...                               % 13. G_NCC
            time ...                                           % 14. Time
        ];
        
        res_LVG(mc, :)  = calc_all(f_LVG, noisy, clean_signal, t_LVG);
        res_LVM(mc, :)  = calc_all(f_LVM, noisy, clean_signal, t_LVM);
        res_LVGM(mc, :) = calc_all(f_LVGM, noisy, clean_signal, t_LVGM);
    end
    
    % --- Calculate statistics and print all parameters (mean ± std) ---
    m_LVG = mean(res_LVG); s_LVG = std(res_LVG);
    m_LVM = mean(res_LVM); s_LVM = std(res_LVM);
    m_LVGM = mean(res_LVGM); s_LVGM = std(res_LVGM);
    
    fprintf('\n===== Noise scenario: %s =====\n', display_name);
    fprintf('%-15s | %-20s | %-20s | %-20s\n', 'Metric (mean±std)', 'LVG (Baseline)', '3-ADWA (LVM'')', '4-ADWA (LVGM)');
    fprintf('--------------------------------------------------------------------------------------------\n');
    labels = {'Time (s)', 'F_RMSE', 'F_SNR (dB)', 'F_MAE', 'F_IOSNR (dB)', 'D_RMSE', 'D_SNR (dB)', 'D_MAE', 'D_IOSNR (dB)', 'G_RMSE', 'G_SNR (dB)', 'G_MAE', 'G_IOSNR (dB)', 'G_NCC'};
    idx_order = [14, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13]; % print order
    for i = idx_order
        fprintf('%-15s | %6.4f ± %.4f | %6.4f ± %.4f | %6.4f ± %.4f\n', labels{i}, m_LVG(i), s_LVG(i), m_LVM(i), s_LVM(i), m_LVGM(i), s_LVGM(i));
    end
    fprintf('--------------------------------------------------------------------------------------------\n');
    
    % --- Store plotting data (only global RMSE) ---
    plot_rmse_g_mean(c, :) = [m_LVG(9), m_LVM(9), m_LVGM(9)];
    plot_rmse_g_std(c, :)  = [s_LVG(9), s_LVM(9), s_LVGM(9)];
    raw_rmse_g(:, c, 1) = res_LVG(:, 9);
    raw_rmse_g(:, c, 2) = res_LVM(:, 9);
    raw_rmse_g(:, c, 3) = res_LVGM(:, 9);
end

% 6. Call plotting functions
plot_monte_carlo_bars(plot_rmse_g_mean, plot_rmse_g_std, plot_x_labels, algo_names, 'Global RMSE', 'Global RMSE Comparison (Monte Carlo)');
plot_monte_carlo_boxchart(raw_rmse_g, plot_x_labels, algo_names, 'Global RMSE', 'Global RMSE Distribution (Boxchart)');

% ==================== Subfunction definitions (preserving user logic) ====================

function noisy = add_noise(clean, type, param)
    switch lower(type)
        case 'gaussian'
            noise = sqrt(var(clean)/(10^(param/10))) * randn(size(clean));
            noisy = clean + noise;
        case 'multiplicative'
            noisy = clean .* (1 + param * randn(size(clean)));
        case 'shot'
            min_v = min(clean); shifted = clean - min_v + 1e-6;
            noisy = poissrnd(shifted) + min_v;
        otherwise; error('Unknown noise type');
    end
end

function Sx_smoothed = LVG_filter(data)
    data = double(data(:)'); N = length(data);
    sigmaP = 8; sigmaA = 90; sigmaG = 7.2;
    SigmaG2 = sigmaG^2; SigmaA2 = sigmaA^2; SigmaP2 = sigmaP^2;
    initial_window = 3; adaptive_windows = repmat(initial_window, 1, N);
    Sx = zeros(1, N);
    SPS = (max(abs(diff(data))) > 2 * sigmaG);
    for j2 = 1:N
        N_win = adaptive_windows(j2); num = 0; den = 0;
        for k = max(1, j2-N_win) : min(N, j2+N_win)
            dx = j2 - k; deltaP2 = dx^2;
            Gxj = data(j2) - data(max(1, j2-1)); Gxk = data(k) - data(max(1, k-1));
            deltaG2 = (Gxk - Gxj)^2;
            dA = sqrt(data(j2)^2) - sqrt(data(k)^2); deltaA2 = dA^2;
            W = exp(-(deltaP2/SigmaP2) - (deltaA2/SigmaA2) - (deltaG2/SigmaG2));
            if SPS == 1 && (j2 == 1 || j2 == N)
                num = data(j2); den = 1; break;
            else; num = num + W * data(k); den = den + W; end
        end
        if den == 0; Sx(j2) = data(j2); else; Sx(j2) = num / den; end
    end
    Sx_med = medfilt1(Sx, 15, 'omitnan', 'truncate');
    Sx_smooth = imgaussfilt(Sx_med, 200, 'FilterSize', 5);
    diff_abs = abs(Sx_smooth - data); Sx_smooth(diff_abs > 45) = data(diff_abs > 45);
    Sx_smoothed = Sx_smooth;
end

function y = ADWA_filter(x, mode)
    x = double(x(:)'); N_len = length(x);
    sigmaP = 8; sigmaA = 90; sigmaG = 7.2; sigmaLV = 18.2;
    alpha = 1; beta = 2; gamma = 500;
    delta = iif(strcmp(mode, 'LVGM'), 500, 0);
    initial_window = 3; local_var_window = 10;
    local_var = zeros(1, N_len); half_win = floor(local_var_window / 2);
    for j = 1:N_len
        idx_s = max(1, j - half_win); idx_e = min(N_len, j + half_win);
        local_var(j) = var(x(idx_s:idx_e));
    end
    normalized_lv = (local_var - min(local_var)) / (max(local_var) - min(local_var) + 1e-10);
    Gx = [diff(x), 0]; y_raw = zeros(1, N_len);
    SPS = (max(abs(diff(x))) > 2 * sigmaG);
    for j = 1:N_len
        k_s = max(1, j - initial_window); k_e = min(N_len, j + initial_window);
        if SPS == 0; c_v = x(j); c_g = Gx(j); c_l = normalized_lv(j);
        else; if j==1||j==N_len; y_raw(j)=x(j); continue; end
            c_v = (x(j-1)+x(j+1))/2; c_g = (Gx(j-1)+Gx(j+1))/2; c_l = (normalized_lv(j-1)+normalized_lv(j+1))/2;
        end
        num = 0; den = 0;
        for k = k_s:k_e
            W = exp(-alpha*(j-k)^2/sigmaP^2 - beta*(sqrt(c_v^2)-sqrt(x(k)^2))^2/sigmaA^2 ...
                - gamma*(Gx(k)-c_g)^2/sigmaG^2 - delta*(normalized_lv(k)-c_l)^2/sigmaLV^2);
            num = num + W * x(k); den = den + W;
        end
        y_raw(j) = iif(den==0, x(j), num/den);
    end
    y_med = medfilt1(y_raw, 8, 'omitnan', 'truncate');
    y_gauss = imgaussfilt(y_med, 0.8, 'FilterSize', 21);
    df = abs(y_gauss - x); 
    for j=1:N_len; if df(j)>45; bw=min(0.7,max(0.3,45/df(j))); y_gauss(j)=bw*y_gauss(j)+(1-bw)*x(j); end; end
    y = y_gauss;
end

function out = iif(cond, t, f); if cond; out = t; else; out = f; end; end

function plot_monte_carlo_bars(m, s, xl, ln, yl, tit)
    colors = [0.4 0.4 0.4; 0.2 0.6 0.8; 0.8 0.4 0.2];
    figure('Color', 'w', 'Position', [100 100 900 450]); hold on;
    b = bar(m, 'grouped', 'EdgeColor', 'k');
    for i = 1:3; b(i).FaceColor = colors(i,:); xp = b(i).XEndPoints;
        errorbar(xp, m(:,i), s(:,i), 'k', 'linestyle', 'none', 'LineWidth', 1.2, 'CapSize', 6);
    end
    set(gca, 'XTick', 1:length(xl), 'XTickLabel', xl, 'FontName', 'Times New Roman', 'FontSize', 11);
    xtickangle(15); ylabel(yl); title(tit); legend(ln, 'Location', 'best'); grid on;
end

function plot_monte_carlo_boxchart(rd, xl, ln, yl, tit)
    [N, C, A] = size(rd); ay = []; ax = []; ag = [];
    for c = 1:C; for a = 1:A; ay = [ay; rd(:,c,a)]; ax = [ax; repmat(xl(c),N,1)]; ag = [ag; repmat(ln(a),N,1)]; end; end
    colors = [0.4 0.4 0.4; 0.2 0.6 0.8; 0.8 0.4 0.2];
    figure('Color', 'w', 'Position', [150 150 900 450]);
    bc = boxchart(categorical(ax, xl), ay, 'GroupByColor', categorical(ag, ln));
    for i = 1:3; bc(i).BoxFaceColor = colors(i,:); bc(i).MarkerStyle = '.'; end
    set(gca, 'FontName', 'Times New Roman', 'FontSize', 11);
    xtickangle(15); ylabel(yl); title(tit); legend('Location', 'best'); grid on;
end