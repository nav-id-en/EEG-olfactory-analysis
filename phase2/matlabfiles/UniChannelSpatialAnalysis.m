% ==== Assumes EEG loaded in workspace from EEGLAB GUI ====

% Convert event types to strings
event_types = {EEG.event.type};

% Find events of type '5' and '6'
event5_idx = find(strcmp(event_types, '5'));
event6_idx = find(strcmp(event_types, '6'));

fprintf('Found %d events of type 5\n', numel(event5_idx));
fprintf('Found %d events of type 6\n', numel(event6_idx));

% Epoch and baseline correct
EEG_5 = pop_epoch(EEG, {'5'}, [-2 5]);
EEG_6 = pop_epoch(EEG, {'6'}, [-2 5]);
EEG_5 = pop_rmbase(EEG_5, [-1000 0]);
EEG_6 = pop_rmbase(EEG_6, [-1000 0]);

% PAC params
theta_band = [4 8];
gamma_band = [30 50];
fs = EEG.srate;
nbins = 36;
edges = linspace(-pi, pi, nbins+1);
theta_centers = (edges(1:end-1) + edges(2:end)) / 2; % radians

% Prepare storage
pref_angle_deg_cond5 = zeros(EEG.nbchan, 1);
pref_angle_deg_cond6 = zeros(EEG.nbchan, 1);
MI_cond5 = zeros(EEG.nbchan, 1);  % Added to store MI
MI_cond6 = zeros(EEG.nbchan, 1);

% Loop over channels
for ch = 1:EEG.nbchan
    
    % ---------- Condition 5 ----------
    amp_dist_all = zeros(EEG_5.trials, nbins);
    MI_trials = zeros(1, EEG_5.trials);
    for t = 1:EEG_5.trials
        signal = squeeze(EEG_5.data(ch,:,t));
        
        % Filter signals
        theta_sig = eegfilt(signal, fs, theta_band(1), theta_band(2));
        theta_phase = angle(hilbert(theta_sig));
        
        gamma_sig = eegfilt(signal, fs, gamma_band(1), gamma_band(2));
        gamma_amp = abs(hilbert(gamma_sig));
        
        % Bin amplitude by phase
        amp_means = zeros(1, nbins);
        for b = 1:nbins
            idx = theta_phase >= edges(b) & theta_phase < edges(b+1);
            amp_means(b) = mean(gamma_amp(idx));
        end
        amp_dist = amp_means / sum(amp_means);
        amp_dist_all(t,:) = amp_dist;
        
        % Calculate MI for this trial
        MI_trials(t) = (log(nbins) - (-sum(amp_dist .* log(amp_dist + eps)))) / log(nbins);
    end
    mean_amp_dist = mean(amp_dist_all, 1);
    [~, max_idx] = max(mean_amp_dist);
    pref_angle_deg_cond5(ch) = rad2deg(theta_centers(max_idx));
    MI_cond5(ch) = mean(MI_trials);  % Store mean MI for this channel
    
    % ---------- Condition 6 ----------
    amp_dist_all = zeros(EEG_6.trials, nbins);
    MI_trials = zeros(1, EEG_6.trials);
    for t = 1:EEG_6.trials
        signal = squeeze(EEG_6.data(ch,:,t));
        
        theta_sig = eegfilt(signal, fs, theta_band(1), theta_band(2));
        theta_phase = angle(hilbert(theta_sig));
        
        gamma_sig = eegfilt(signal, fs, gamma_band(1), gamma_band(2));
        gamma_amp = abs(hilbert(gamma_sig));
        
        amp_means = zeros(1, nbins);
        for b = 1:nbins
            idx = theta_phase >= edges(b) & theta_phase < edges(b+1);
            amp_means(b) = mean(gamma_amp(idx));
        end
        amp_dist = amp_means / sum(amp_means);
        amp_dist_all(t,:) = amp_dist;
        
        % Calculate MI for this trial
        MI_trials(t) = (log(nbins) - (-sum(amp_dist .* log(amp_dist + eps)))) / log(nbins);
    end
    mean_amp_dist = mean(amp_dist_all, 1);
    [~, max_idx] = max(mean_amp_dist);
    pref_angle_deg_cond6(ch) = rad2deg(theta_centers(max_idx));
    MI_cond6(ch) = mean(MI_trials);  % Store mean MI for this channel
end

% ----------- Plot -----------

figure('Color', 'w');

% Condition 5 subplot
subplot(2,1,1)
yyaxis left
plot(pref_angle_deg_cond5, '-o', 'LineWidth', 2);
ylabel('Preferred Angle (deg)');
ylim([-180 180]);
yyaxis right
plot(MI_cond5, '-s', 'LineWidth', 2, 'Color', [0 0.5 0]);
ylabel('Modulation Index (MI)');
ylim([0 max(MI_cond5)*1.2]);
xticks(1:EEG.nbchan);
xticklabels({EEG.chanlocs.labels});
xtickangle(45);
title('Chocolate odor (Condition 5)');
grid on;

% Condition 6 subplot
subplot(2,1,2)
yyaxis left
plot(pref_angle_deg_cond6, '-o', 'LineWidth', 2, 'Color', [0.85 0.33 0.10]);
ylabel('Preferred Angle (deg)');
ylim([-180 180]);
yyaxis right
plot(MI_cond6, '-s', 'LineWidth', 2, 'Color', [0 0.5 0]);
ylabel('Modulation Index (MI)');
ylim([0 max(MI_cond6)*1.2]);
xticks(1:EEG.nbchan);
xticklabels({EEG.chanlocs.labels});
xtickangle(45);
title('Rose odor (Condition 6)');
grid on;
