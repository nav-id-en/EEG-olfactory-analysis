% ==== Assumes EEG loaded in workspace from EEGLAB GUI ====

% User selects two channels
ch_phase = 17;   % Channel for phase (theta)
ch_amp = 2;     % Channel for amplitude (gamma)

% Convert event types to strings and find events
event_types = {EEG.event.type};

% Find events of type '5' and '6'
event5_idx = find(strcmp(event_types, '5'));
event6_idx = find(strcmp(event_types, '6'));

fprintf('Found %d events of type 5\n', numel(event5_idx));
fprintf('Found %d events of type 6\n', numel(event6_idx));

% Epoch around events [-2 5] seconds
EEG_5 = pop_epoch(EEG, {'5'}, [-2 5]);
EEG_6 = pop_epoch(EEG, {'6'}, [-2 5]);

% Baseline removal
EEG_5 = pop_rmbase(EEG_5, [-1000 0]);
EEG_6 = pop_rmbase(EEG_6, [-1000 0]);

% PAC params
theta_band = [4 8];  
gamma_band = [30 50];
fs = EEG.srate;
nbins = 36; % resolution
edges = linspace(-pi, pi, nbins+1);

for cond = 1:2
    if cond == 1
        EEG_cond = EEG_5;
        cond_name = 'Event type 5';
    else
        EEG_cond = EEG_6;
        cond_name = 'Event type 6';
    end
    
    % Preallocate: for each trial get averaged phase and amplitude vectors
    phase_all_trials = [];
    amp_all_trials = [];
    
    for t = 1:EEG_cond.trials
        % Extract signals from selected channels
        phase_signal = squeeze(EEG_cond.data(ch_phase,:,t));
        amp_signal = squeeze(EEG_cond.data(ch_amp,:,t));
        
        % Filter phase channel in theta band and get phase
        theta_sig = eegfilt(phase_signal, fs, theta_band(1), theta_band(2));
        theta_phase = angle(hilbert(theta_sig));
        
        % Filter amplitude channel in gamma band and get amplitude envelope
        gamma_sig = eegfilt(amp_signal, fs, gamma_band(1), gamma_band(2));
        gamma_amp = abs(hilbert(gamma_sig));
        
        % For each bin, average gamma amplitude over theta phase bins
        amp_means = zeros(1, nbins);
        for b = 1:nbins
            idx = theta_phase >= edges(b) & theta_phase < edges(b+1);
            amp_means(b) = mean(gamma_amp(idx));
        end
        
        % Normalize amplitude distribution for this trial
        amp_dist = amp_means / sum(amp_means);
        
        % Store for averaging across trials
        amp_all_trials(t, :) = amp_dist;
    end
    
    % Average amplitude distribution across trials
    mean_amp_dist = mean(amp_all_trials, 1);
    
    % Calculate Modulation Index (MI)
    MI = (log(nbins) - (-sum(mean_amp_dist .* log(mean_amp_dist + eps)))) / log(nbins);
    fprintf('%s: mean MI = %.5f\n', cond_name, MI);
    
    % ===== Visual Enhancement (nonlinear transform with exp) =====
    % Apply exponential nonlinearity to enhance contrast
    exponent = 11;
    enhanced_amp_dist = mean_amp_dist.^exponent;
    enhanced_amp_dist = enhanced_amp_dist / sum(enhanced_amp_dist); % normalize
    
    % Prepare angles for plotting
    theta_centers = (edges(1:end-1) + edges(2:end)) / 2;
    
    % Plot polar histogram
    figure('Name', [cond_name ' - PAC Polar Histogram'], 'Color', 'w');
    polarhistogram('BinEdges', edges, 'BinCounts', enhanced_amp_dist * sum(enhanced_amp_dist)*nbins, ...
        'FaceColor', [0.85 0.33 0.10], 'EdgeColor', 'k');
    title(sprintf('%s - PAC Polar Histogram\nMean MI = %.5f', cond_name, MI), ...
        'FontSize', 14, 'FontWeight', 'bold');
    ax = gca;
    ax.ThetaTick = -180:45:180;
    ax.ThetaTickLabel = {'-180°','-135°','-90°','-45°','0°','45°','90°','135°','180°'};
    grid on;
end
