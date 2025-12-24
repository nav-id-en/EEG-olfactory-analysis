% ==== PARAMETERS ====
theta_band   = [4 8];        % Theta band in Hz
gamma_band   = [30 50];      % Gamma band in Hz
event_labels = {'5', '6'};   % Odor event labels
ch           = 2;            % Channel index
nbins        = 18;           % Number of bins for phase histogram
edges        = linspace(-pi, pi, nbins+1); % Phase bin edges

fs = EEG.srate;

for e = 1:length(event_labels)
    % Select epochs corresponding to current odor
    EEG_tmp = pop_selectevent(EEG, 'type', event_labels{e});

    % Extract data
    data = EEG_tmp.data; % channels x points x trials

    % Filter signals in theta and gamma bands (trial-by-trial)
    theta_filt = zeros(size(data));
    gamma_filt = zeros(size(data));
    for t = 1:EEG_tmp.trials
        theta_filt(:,:,t) = bandpass(squeeze(data(:,:,t))', theta_band, fs)';
        gamma_filt(:,:,t) = bandpass(squeeze(data(:,:,t))', gamma_band, fs)';
    end

    % Compute theta phase and gamma amplitude using Hilbert transform
    theta_phase = angle(hilbert(theta_filt(ch, :, :)));
    gamma_amp   = abs(hilbert(gamma_filt(ch, :, :)));

    n_trials = EEG_tmp.trials; % Number of trials

    % Preallocate vectors for mean vector length and angle per trial
    trial_vectors = zeros(1, n_trials);
    trial_angles  = zeros(1, n_trials);

    % Calculate MVL vector and angle for each trial
    for t = 1:n_trials
        phase_t = squeeze(theta_phase(:, :, t));
        amp_t   = squeeze(gamma_amp(:, :, t));
        vec = sum(amp_t .* exp(1i * phase_t), 2);
        trial_vectors(t) = abs(vec) / sum(amp_t);
        trial_angles(t)  = angle(vec);
    end

    % Compute mean vector length and angle across all trials
    mean_vec_complex = mean(trial_vectors .* exp(1i * trial_angles));
    mean_angle  = angle(mean_vec_complex);
    mean_length = abs(mean_vec_complex);

    % === Plotting ===
    figure('Name', ['Odor ' event_labels{e}], 'Color', 'w');
    
    % Plot individual trial vectors as blue dots
    polarplot(trial_angles, trial_vectors, 'bo', 'MarkerSize', 10, 'DisplayName', 'Trial vectors'); 
    hold on;
    
    % Plot mean vector as a red thick line
    polarplot([mean_angle mean_angle], [0 mean_length], 'r-', 'LineWidth', 3, 'DisplayName', 'Mean vector');
    
    % Adjust radius limits for clarity
    rlim([0 max(trial_vectors)*1.2]);
    
    % Add grid, title, legend, and better font
    thetaticks(-180:45:180);
    thetaticklabels({'-180°','-135°','-90°','-45°','0°','45°','90°','135°','180°'});
    rticks([0 0.5 1]);
    grid on;
    title(sprintf('Odor %s — Mean Vector Length = %.3f', event_labels{e}, mean_length), ...
          'FontSize', 14, 'FontWeight', 'bold');
    legend('Location', 'bestoutside');
    set(gca, 'FontSize', 12);
    hold off;
end
