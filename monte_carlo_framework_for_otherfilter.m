% =========================================================================
% Traditional Algorithm Monte Carlo Evaluation Framework: Strongest Form with Adaptive Grid Search
% Algorithms evaluated: Wavelet, EMD, VMD, TV, Sparse (optimal parameters automatically found in each loop)
% Includes full-dimensional metric output and dynamic boxplot generation
% =========================================================================
clc; clear; close all;

% 1. Load clean signal
data_clean = load('original_signal.mat');
varNames = fieldnames(data_clean);
userVars = varNames(~startsWith(varNames, '__'));
clean_signal = data_clean.(userVars{1});
clean_signal = clean_signal(:)';   % 1×N row vector

% 2. Experimental global parameters
N_MC = 100; % [EXTREME WARNING] Due to nested grid search, computational cost is very high. Please test with 5-10 first, then run 1000 for final results.

% 3. Define noise configuration matrix to traverse
noise_configs = {
    'gaussian',       15,   'Gaussian (SNR:15dB)';
    'gaussian',       30,   'Gaussian (SNR:30dB)';
    'multiplicative', 0.05, 'Multiplicative (sigma:0.05)';
    'multiplicative', 0.1,  'Multiplicative (sigma:0.10)';
    'shot',           0,    'Shot (Random Intensity)'
};

num_configs = size(noise_configs, 1);
num_algos = 5; 
fprintf('========== Monte Carlo Experimental Full-Dimensional and Time Cost Summary (Repeats: %d) ==========\n', N_MC);
fprintf('Note: All compared algorithms automatically obtain optimal parameters via grid search in each loop.\n\n');

% ==================== Dedicated storage matrices for plotting ====================
plot_rmse_g_mean = zeros(num_configs, num_algos); 
plot_rmse_g_std  = zeros(num_configs, num_algos);
raw_rmse_g       = zeros(N_MC, num_configs, num_algos);
plot_x_labels    = cell(1, num_configs);
algo_names       = {'Wavelet (Opt)', 'EMD (Opt)', 'VMD (Opt)', 'TV (Opt)', 'Sparse (Opt)'};
% ========================================================================

% 4. Outer large loop: traverse all noise configurations
for c = 1:num_configs
    current_type = noise_configs{c, 1};
    current_param = noise_configs{c, 2};
    display_name = noise_configs{c, 3};
    plot_x_labels{c} = display_name;
    
    fprintf('Running Monte Carlo simulation for [%s], please be patient...\n', display_name);
    
    % Initialize storage matrices (13 metrics + 1 time)
    res_WT = zeros(N_MC, 14); res_EMD = zeros(N_MC, 14);
    res_VMD = zeros(N_MC, 14); res_TV = zeros(N_MC, 14); res_SP = zeros(N_MC, 14);
    
    ref_flat = clean_signal(1:100); % baseline for optimization
    
    % Inner loop: Monte Carlo test
    for mc = 1:N_MC
        noisy = add_noise(clean_signal, current_type, current_param);
        
        % --- Adaptive grid search filtering with timing ---
        [f_wt, t_wt]   = optimize_wavelet(noisy, ref_flat);
        [f_emd, t_emd] = optimize_emd(noisy, ref_flat);
        [f_vmd, t_vmd] = optimize_vmd(noisy, ref_flat);
        [f_tv, t_tv]   = optimize_tv(noisy, ref_flat);
        [f_sp, t_sp]   = optimize_sparse(noisy, ref_flat);
        
        % --- Unified metric calculation function ---
        calc_all = @(fil, ns, rf, time) [ ...
            sqrt(mean((fil(1:100)-rf(1:100)).^2)), ...        % F_RMSE
            10*log10(mean(rf(1:100).^2)/(mean((fil(1:100)-rf(1:100)).^2)+1e-10)), ... % F_SNR
            mean(abs(fil(1:100)-rf(1:100))), ...               % F_MAE
            10*log10((sum((ns(1:100)-rf(1:100)).^2)+1e-10)/(sum((fil(1:100)-rf(1:100)).^2)+1e-10)), ... % F_IOSNR
            sqrt(mean((fil(550:900)-rf(550:900)).^2)), ...     % D_RMSE
            10*log10(mean(rf(550:900).^2)/(mean((fil(550:900)-rf(550:900)).^2)+1e-10)), ... % D_SNR
            mean(abs(fil(550:900)-rf(550:900))), ...            % D_MAE
            10*log10((sum((ns(550:900)-rf(550:900)).^2)+1e-10)/(sum((fil(550:900)-rf(550:900)).^2)+1e-10)), ... % D_IOSNR
            sqrt(mean((fil-rf).^2)), ...                       % G_RMSE
            10*log10(mean(rf.^2)/(mean((fil-rf).^2)+1e-10)), ... % G_SNR
            mean(abs(fil-rf)), ...                             % G_MAE
            10*log10((sum((ns-rf).^2)+1e-10)/(sum((fil-rf).^2)+1e-10)), ... % G_IOSNR
            corr(rf', fil'), ...                               % G_NCC
            time ...                                           % Time
        ];
        
        res_WT(mc, :)  = calc_all(f_wt, noisy, clean_signal, t_wt);
        res_EMD(mc, :) = calc_all(f_emd, noisy, clean_signal, t_emd);
        res_VMD(mc, :) = calc_all(f_vmd, noisy, clean_signal, t_vmd);
        res_TV(mc, :)  = calc_all(f_tv, noisy, clean_signal, t_tv);
        res_SP(mc, :)  = calc_all(f_sp, noisy, clean_signal, t_sp);
    end
    
    % --- Calculate statistics for all algorithms ---
    m_WT = mean(res_WT); s_WT = std(res_WT);
    m_EMD = mean(res_EMD); s_EMD = std(res_EMD);
    m_VMD = mean(res_VMD); s_VMD = std(res_VMD);
    m_TV = mean(res_TV); s_TV = std(res_TV);
    m_SP = mean(res_SP); s_SP = std(res_SP);
    
    % --- Extract data for final plotting ---
    plot_rmse_g_mean(c, :) = [m_WT(9), m_EMD(9), m_VMD(9), m_TV(9), m_SP(9)];
    plot_rmse_g_std(c, :)  = [s_WT(9), s_EMD(9), s_VMD(9), s_TV(9), s_SP(9)];
    
    raw_rmse_g(:, c, 1) = res_WT(:, 9);
    raw_rmse_g(:, c, 2) = res_EMD(:, 9);
    raw_rmse_g(:, c, 3) = res_VMD(:, 9);
    raw_rmse_g(:, c, 4) = res_TV(:, 9);
    raw_rmse_g(:, c, 5) = res_SP(:, 9);
    
    % --- Print terminal results (dynamically adjust column width) ---
    fprintf('\n===== Noise scenario: %s =====\n', display_name);
    fprintf('%-15s | %-16s | %-16s | %-16s | %-16s | %-16s\n', 'Metric(mean±std)', 'Wavelet', 'EMD', 'VMD', 'TV', 'Sparse');
    fprintf(repmat('-', 1, 110)); fprintf('\n');
    labels = {'Time (s)', 'F_RMSE', 'F_SNR (dB)', 'F_MAE', 'F_IOSNR (dB)', 'D_RMSE', 'D_SNR (dB)', 'D_MAE', 'D_IOSNR (dB)', 'G_RMSE', 'G_SNR (dB)', 'G_MAE', 'G_IOSNR (dB)', 'G_NCC'};
    idx_order = [14, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13];
    for i = idx_order
        fprintf('%-15s | %5.3f±%.3f | %5.3f±%.3f | %5.3f±%.3f | %5.3f±%.3f | %5.3f±%.3f\n', ...
            labels{i}, m_WT(i), s_WT(i), m_EMD(i), s_EMD(i), m_VMD(i), s_VMD(i), m_TV(i), s_TV(i), m_SP(i), s_SP(i));
    end
    fprintf(repmat('-', 1, 110)); fprintf('\n');
end

fprintf('\nExperiment completed! Generating figures...\n');
plot_monte_carlo_bars(plot_rmse_g_mean, plot_rmse_g_std, plot_x_labels, algo_names, 'Global RMSE', 'Comparison of Baseline Methods (Global RMSE)');
plot_monte_carlo_boxchart(raw_rmse_g, plot_x_labels, algo_names, 'Global RMSE', 'Distribution of Baseline Methods (Global RMSE)');


% =========================================================================
% ========================= Core Grid Search Subfunctions =================
% =========================================================================

% 1. Wavelet threshold adaptive optimization
function [best_sig, exec_time] = optimize_wavelet(noisy, ref_flat)
    tic;
    wavelet = 'db4'; level = 3; sorh = 's'; keepapp = 1;
    [coeffs, ~] = wavedec(noisy, level, wavelet);
    sigma = median(abs(coeffs(end - length(noisy) + 1 : end))) / 0.6745;
    best_rmse_f = inf; best_sig = noisy;
    for mult = 0.5:0.5:5.0
        thr = mult * sigma * sqrt(2 * log(length(noisy)));
        T = wpdec(noisy, level, wavelet);
        T = wpthcoef(T, keepapp, sorh, thr);
        sig_temp = wprec(T); sig_temp = sig_temp(:)';
        current_rmse = sqrt(mean((sig_temp(1:100) - ref_flat).^2));
        if current_rmse < best_rmse_f
            best_rmse_f = current_rmse; best_sig = sig_temp;
        end
    end
    exec_time = toc;
end

% 2. EMD threshold adaptive optimization
function [best_sig, exec_time] = optimize_emd(noisy, ref_flat)
    tic;
    [imfs_emd, residual_emd] = emd(noisy);
    if isempty(imfs_emd)
        best_sig = noisy; exec_time = toc; return;
    end
    sigma_emd = median(abs(imfs_emd(:,1))) / 0.6745;
    N = length(noisy);
    best_rmse_f = inf; best_sig = noisy;
    for mult = 0.05:0.05:0.6
        thr_emd = mult * sigma_emd * sqrt(2 * log(N));
        sig_temp_imf = zeros(size(imfs_emd));
        for i = 1:size(imfs_emd, 2)
            sig_temp_imf(:, i) = wthresh(imfs_emd(:, i), 's', thr_emd);
        end
        sig_temp = sum(sig_temp_imf, 2)' + residual_emd';
        current_rmse = sqrt(mean((sig_temp(1:100) - ref_flat).^2));
        if current_rmse < best_rmse_f
            best_rmse_f = current_rmse; best_sig = sig_temp;
        end
    end
    exec_time = toc;
end

% 3. VMD adaptive optimization
function [best_sig, exec_time] = optimize_vmd(noisy, ref_flat)
    tic;
    best_rmse_f = inf; best_sig = noisy;
    for K_val = 2:6
        try
            [imfs_vmd, ~] = vmd(noisy, 'NumIMF', K_val);
            corrs = zeros(1, K_val);
            for i = 1:K_val
                corr_mat = corrcoef(noisy(:), imfs_vmd(:, i));
                corrs(i) = corr_mat(1, 2);
            end
            corr_thr = 0.7 * max(corrs);
            selected_modes = corrs > corr_thr;
            if sum(selected_modes) == 0
                [~, idx] = max(corrs); selected_modes(idx) = true;
            end
            sig_temp = sum(imfs_vmd(:, selected_modes), 2)';
            current_rmse = sqrt(mean((sig_temp(1:100) - ref_flat).^2));
            if current_rmse < best_rmse_f
                best_rmse_f = current_rmse; best_sig = sig_temp;
            end
        catch
            continue;
        end
    end
    exec_time = toc;
end

% 4. TV (Total Variation) adaptive optimization
function [best_sig, exec_time] = optimize_tv(noisy, ref_flat)
    tic;
    best_rmse_f = inf; best_sig = noisy;
    iter_tv = 500; 
    for lambda_val = 0.1:0.2:2.5
        sig_temp = tv_denoise_1d(noisy, lambda_val, iter_tv);
        current_rmse = sqrt(mean((sig_temp(1:100) - ref_flat).^2));
        if current_rmse < best_rmse_f
            best_rmse_f = current_rmse; best_sig = sig_temp;
        end
    end
    exec_time = toc;
end

% 5. Sparse representation adaptive optimization
function [best_sig, exec_time] = optimize_sparse(noisy, ref_flat)
    tic;
    best_rmse_f = inf; best_sig = noisy;
    y_col = noisy(:);
    diff_y = diff(y_col);
    sigma = median(abs(diff_y)) / 0.6745;
    C = dct(y_col);
    for mult = 1.0:0.5:6.0
        thr = mult * sigma;
        C_sparse = C .* (abs(C) >= thr);
        y_denoised = idct(C_sparse);
        sig_temp = y_denoised';
        current_rmse = sqrt(mean((sig_temp(1:100) - ref_flat).^2));
        if current_rmse < best_rmse_f
            best_rmse_f = current_rmse; best_sig = sig_temp;
        end
    end
    exec_time = toc;
end

% Dependency subfunction: 1D TV denoising
function x = tv_denoise_1d(y, lambda, num_iter)
    x = y(:); dt = 0.1; 
    for iter = 1:num_iter
        ux = [diff(x); 0];
        ux_norm = sqrt(ux.^2 + 1e-8); 
        p = ux ./ ux_norm;
        div_p = [p(1); diff(p)];
        x = x + dt * (div_p - lambda * (x - y(:)));
    end
    x = x';
end

% Dependency subfunction: noise addition
function noisy = add_noise(clean, type, param)
    switch lower(type)
        case 'gaussian'
            noise = sqrt(var(clean)/(10^(param/10))) * randn(size(clean)); noisy = clean + noise;
        case 'multiplicative'
            noisy = clean .* (1 + param * randn(size(clean)));
        case 'shot'
            min_v = min(clean); shifted = clean - min_v + 1e-6; noisy = poissrnd(shifted) + min_v;
    end
end

% ========================= General Plotting Subfunctions =========================
function plot_monte_carlo_bars(data_mean, data_std, x_labels, legend_names, y_label_text, title_text)
    [num_conditions, num_algos] = size(data_mean);
    colors = [0.2 0.6 0.8; 0.8 0.4 0.2; 0.4 0.7 0.4; 0.9 0.7 0.2; 0.6 0.4 0.8];
    figure('Position', [100, 100, 1000, 450], 'Color', 'w'); hold on;
    b = bar(data_mean, 'grouped', 'EdgeColor', 'k', 'LineWidth', 1.0);
    for i = 1:num_algos
        b(i).FaceColor = colors(i, :); xp = b(i).XEndPoints;
        errorbar(xp, data_mean(:, i), data_std(:, i), 'k', 'linestyle', 'none', 'LineWidth', 1.2, 'CapSize', 6);
    end
    set(gca, 'XTick', 1:num_conditions, 'XTickLabel', x_labels, 'FontSize', 12, 'FontName', 'Times New Roman', 'LineWidth', 1.2);
    xtickangle(15); ylabel(y_label_text, 'FontSize', 14, 'FontWeight', 'bold');
    title(title_text, 'FontSize', 16, 'FontWeight', 'bold'); legend(legend_names, 'Location', 'best'); grid on; set(gca, 'GridAlpha', 0.2);
end

function plot_monte_carlo_boxchart(raw_data, x_labels, legend_names, y_label_text, title_text)
    [N_MC, num_conditions, num_algos] = size(raw_data);
    all_y = []; all_x = []; all_g = [];
    for c = 1:num_conditions
        for a = 1:num_algos
            all_y = [all_y; raw_data(:, c, a)]; all_x = [all_x; repmat(x_labels(c), N_MC, 1)]; all_g = [all_g; repmat(legend_names(a), N_MC, 1)];
        end
    end
    colors = [0.2 0.6 0.8; 0.8 0.4 0.2; 0.4 0.7 0.4; 0.9 0.7 0.2; 0.6 0.4 0.8];
    figure('Position', [150, 150, 1000, 450], 'Color', 'w');
    bc = boxchart(categorical(all_x, x_labels), all_y, 'GroupByColor', categorical(all_g, legend_names));
    for i = 1:num_algos
        bc(i).BoxFaceColor = colors(i, :); bc(i).MarkerStyle = '.'; bc(i).MarkerColor = colors(i, :);
    end
    set(gca, 'FontSize', 12, 'FontName', 'Times New Roman', 'LineWidth', 1.2); xtickangle(15);
    ylabel(y_label_text, 'FontSize', 14, 'FontWeight', 'bold'); title(title_text, 'FontSize', 16, 'FontWeight', 'bold');
    legend('Location', 'best', 'FontSize', 11); grid on; set(gca, 'GridAlpha', 0.2);
end