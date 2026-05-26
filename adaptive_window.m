% 自适应滤波窗口大小函数
function window = adaptive_window(Y, initial_window)
    % 计算信号的局部噪声水平
    noise_level = calculate_local_noise(Y, initial_window);

    % 定义噪声阈值
    noise_threshold = 0.5 * max(noise_level); % 使用噪声的峰值作为阈值

    % 初始化窗口大小
    window = initial_window;

    % 根据噪声水平调整窗口大小
    window = initial_window + 2 * (noise_level > noise_threshold) - 2 * (noise_level <= noise_threshold);

    % 确保窗口大小在合理范围内
    window = max(1, min(2*initial_window, window));
end

% 辅助函数：计算局部噪声水平
function noise = calculate_local_noise(Y, window)
    % 使用移动标准差作为噪声估计
    noise = std(Y); % 使用整个信号的标准差
end