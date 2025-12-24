clc;

% ==== PARAMETERS ====
theta_band = [4 8];     % Hz
gamma_band = [30 50];   % Hz
event_labels = {'5', '6'}; % odors
ch = 1;  % Channel index to analyze

fs = EEG.srate;

time_window = 0.5;     % seconds
overlap_pct = 95;      % %
step = time_window * (1 - overlap_pct/100);

% Convert to samples
win_len_samples = round(time_window * fs);
step_samples = round(step * fs);

% ==== LOOP OVER ODORS ====
figure;
for e = 1:length(event_labels)
    % Select epochs
    EEG_tmp = pop_selectevent(EEG, 'type', event_labels{e});

    % Extract data
    data = EEG_tmp.data; % channels x points x trials

    % Filter using MATLAB bandpass (works on each trial separately)
    theta_filt = zeros(size(data));
    gamma_filt = zeros(size(data));
    for t = 1:EEG_tmp.trials
        theta_filt(:,:,t) = bandpass(squeeze(data(:,:,t))', theta_band, fs)';
        gamma_filt(:,:,t) = bandpass(squeeze(data(:,:,t))', gamma_band, fs)';
    end

    % Hilbert transform
    theta_phase = angle(hilbert(theta_filt));
    gamma_amp   = abs(hilbert(gamma_filt));

    % Time parameters
    n_trials = EEG_tmp.trials;
    n_points = size(theta_phase, 2);
    idx = 1;

    % Loop over windows
    for w = 1:step_samples:(n_points - win_len_samples)
        win_phase = theta_phase(ch, w:w+win_len_samples-1, :);
        win_amp   = gamma_amp(ch, w:w+win_len_samples-1, :);
        temp_mvl = zeros(1, n_trials);
        for t = 1:n_trials
            phase_t = squeeze(win_phase(:, :, t));
            amp_t = squeeze(win_amp(:, :, t));
            temp_mvl(t) = abs(mean(amp_t .* exp(1i * phase_t)));
        end
        mvl_time(e, idx) = mean(temp_mvl);
        time_vector(idx) = (w + win_len_samples/2) / fs + EEG_tmp.xmin;
        idx = idx + 1;
    end

    % ==== PLOT ====
    plot(time_vector, mvl_time(e, :), 'LineWidth', 2); hold on;
    disp(['Odor ' event_labels{e} ' Mean MVL: ' num2str(mean(mvl_time(e, :)))]);
    disp(['Odor ' event_labels{e} ' Variance MVL: ' num2str(var(mvl_time(e, :)))]);
end

xlabel('Time (s)');
ylabel('MVL');
legend(arrayfun(@(x) ['Odor ' num2str(x)], 1:length(event_labels), 'UniformOutput', false));
ylim([0 1]);
title('Time-resolved MVL for each Odor');
