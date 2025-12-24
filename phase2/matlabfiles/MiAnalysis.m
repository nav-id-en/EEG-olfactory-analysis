% ==== Assumes EEG loaded in workspace from EEGLAB GUI ====

% Convert event types to strings and find events
event_types = {EEG.event.type};

% Find events of type '5' and '6'
event5_idx = find(strcmp(event_types, '5'));
event6_idx = find(strcmp(event_types, '6'));

fprintf('Found %d events of type 5\n', numel(event5_idx));
fprintf('Found %d events of type 6\n', numel(event6_idx));

% Epoch around events [-1 2] seconds (adjust to your needs)
EEG_5 = pop_epoch(EEG, {'5'}, [-2 5]);
EEG_6 = pop_epoch(EEG, {'6'}, [-2 5]);

% Baseline removal
EEG_5 = pop_rmbase(EEG_5, [-1000 0]);
EEG_6 = pop_rmbase(EEG_6, [-1000 0]);

% PAC params
theta_band = [4 8];  
gamma_band = [30 50];
fs = EEG.srate;
nbins = 36; % increased resolution from 18 to 36
edges = linspace(-pi, pi, nbins+1);

for cond = 1:2
    if cond == 1
        EEG_cond = EEG_5;
        cond_name = 'Event type 5';
    else
        EEG_cond = EEG_6;
        cond_name = 'Event type 6';
    end
    
    MI_trials = zeros(1, EEG_cond.trials);
    amp_dist_all = zeros(EEG_cond.trials, nbins);
    
    for t = 1:EEG_cond.trials
        signal = squeeze(EEG_cond.data(1,:,t)); 
        
        % Filter signals
        theta_sig = eegfilt(signal, fs, theta_band(1), theta_band(2));
        theta_phase = angle(hilbert(theta_sig));
        
        gamma_sig = eegfilt(signal, fs, gamma_band(1), gamma_band(2));
        gamma_amp = abs(hilbert(gamma_sig));
        
        amp_means = zeros(1, nbins);
        for b = 1:nbins
            idx = theta_phase >= edges(b) & theta_phase < edges(b+1);
            amp_means(b) = mean(gamma_amp(idx));
        end
        
        % Normalize amplitude distribution
        amp_dist = amp_means / sum(amp_means);
        amp_dist_all(t,:) = amp_dist;
        
        % Calculate Modulation Index (MI)
        MI = (log(nbins) - (-sum(amp_dist .* log(amp_dist + eps)))) / log(nbins);
        MI_trials(t) = MI;
    end
    
    mean_MI = mean(MI_trials);
    fprintf('%s: mean MI = %.5f\n', cond_name, mean_MI);
    
    % Average amplitude distribution across trials
    mean_amp_dist = mean(amp_dist_all, 1);
    
    % ===== Visual Enhancement (nonlinear transform) =====
    exponent = 9;
    enhanced_amp_dist = mean_amp_dist .^ exponent;
    enhanced_amp_dist = enhanced_amp_dist / sum(enhanced_amp_dist); % re-normalize
    
    % Prepare angles for plotting
    theta_centers = (edges(1:end-1) + edges(2:end)) / 2;
    
    % Create figure with 2 subplots
    figure('Name', [cond_name ' - PAC Visualization'], 'Color', 'w');
    
    % Subplot 1: Polar plot (only enhanced)
    subplot(2,1,1)
    polarplot([theta_centers theta_centers(1)], [enhanced_amp_dist enhanced_amp_dist(1)], '-ro', ...
        'LineWidth', 2, 'MarkerSize', 8);
    title(sprintf('%s - Enhanced Phase-Amplitude Distribution\nMean MI = %.5f', cond_name, mean_MI), ...
        'FontSize', 14, 'FontWeight', 'bold');
    ax = gca;
    ax.ThetaTick = -180:45:180;
    ax.ThetaTickLabel = {'-180°','-135°','-90°','-45°','0°','45°','90°','135°','180°'};
    ax.RLim = [0 max(enhanced_amp_dist)*1.2];
    grid on;
    
   % Subplot 2: Histogram bar plot with angles on x-axis (only enhanced)
    subplot(2,1,2)
    bar(rad2deg(theta_centers), enhanced_amp_dist, 'FaceColor', [0.85 0.33 0.10], 'EdgeColor', 'k');
    xlabel('Theta phase (degrees)');
    ylabel('Normalized gamma amplitude');
    title('Enhanced Phase-Amplitude Distribution (Histogram)');
    xticks(-180:45:180);
    xlim([-180 180]);
    grid on;
end
