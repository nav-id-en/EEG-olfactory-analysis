% ==== PARAMETERS ====
theta_band   = [4 8];        % Theta band in Hz
gamma_band   = [30 50];      % Gamma band in Hz
event_labels = {'5', '6'};   % Odor event labels
ch           = 1;            % Channel index
fs           = EEG.srate;    % Sampling frequency from EEG structure
nbins = 18;                  % Number of phase bins for histogram
edges = linspace(-pi, pi, nbins+1); % Bin edges for phase histogram

for e = 1:length(event_labels)
    % Select epochs for this odor
    EEG_tmp = pop_selectevent(EEG, 'type', event_labels{e});
    n_trials = EEG_tmp.trials;

    % Preallocate trial vectors and angles
    trial_vectors = zeros(1, n_trials);
    trial_angles  = zeros(1, n_trials);

    for t = 1:n_trials
        signal = squeeze(EEG_tmp.data(ch, :, t)); % 1D signal for this trial

        % Theta band wavelet transform
        [wt_theta, ~] = cwt(signal, fs, FrequencyLimits=theta_band);
        theta_phase = angle(mean(wt_theta, 1));  % Average phase across theta freqs

        % Gamma band wavelet transform
        [wt_gamma, ~] = cwt(signal, fs, FrequencyLimits=gamma_band);
        gamma_amp = abs(mean(wt_gamma, 1));      % Average amplitude across gamma freqs

        % Compute trial MVL vector
        vec = sum(gamma_amp .* exp(1i * theta_phase));
        trial_vectors(t) = abs(vec) / sum(gamma_amp);
        trial_angles(t)  = angle(vec);
    end

    % Mean vector across trials
    mean_vec_complex = mean(trial_vectors .* exp(1i * trial_angles));
    mean_angle  = angle(mean_vec_complex);
    mean_length = abs(mean_vec_complex);

    % === Plotting ===
    figure('Name', ['Odor ' event_labels{e}], 'Color', 'w', 'Position', [100 100 900 400]);

    % Polar plot (left)
    subplot(1,2,1);
    polarplot(trial_angles, trial_vectors, 'bo', 'MarkerSize', 10, 'DisplayName', 'Trial vectors');
    hold on;
    polarplot([mean_angle mean_angle], [0 mean_length], 'r-', 'LineWidth', 3, 'DisplayName', 'Mean vector');
    rlim([0 max(trial_vectors)*1.2]);
    thetaticks(-180:45:180);
    thetaticklabels({'-180°','-135°','-90°','-45°','0°','45°','90°','135°','180°'});
    rticks([0 0.5 1]);
    grid on;
    title(sprintf('Odor %s — Mean Vector Length = %.3f', event_labels{e}, mean_length), 'FontSize', 14, 'FontWeight', 'bold');
    legend('Location', 'bestoutside');
    set(gca, 'FontSize', 12);
    hold off;

    % Histogram (right)
    subplot(1,2,2);
    % Bin trial MVL values by their phase angles
    % Compute mean MVL per phase bin
    bin_centers = edges(1:end-1) + diff(edges)/2;
    mvl_binned = zeros(1, nbins);
    for b = 1:nbins
        idx = trial_angles >= edges(b) & trial_angles < edges(b+1);
        if any(idx)
            mvl_binned(b) = mean(trial_vectors(idx));
        else
            mvl_binned(b) = 0;
        end
    end

    bar(rad2deg(bin_centers), mvl_binned, 'FaceColor', [0 0.4470 0.7410]);
    xlabel('Phase (degrees)');
    ylabel('Mean MVL');
    title('Mean MVL vs Phase Bins');
    xlim([-180 180]);
    xticks(-180:45:180);
    grid on;
    set(gca, 'FontSize', 12);
end
