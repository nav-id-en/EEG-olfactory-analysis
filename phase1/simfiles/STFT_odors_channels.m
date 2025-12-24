
fs = EEG.srate;                 
data = EEG.data;               
nEpochs = EEG.trials;
nChan = size(data,1);

epochOdor = zeros(1, nEpochs);   
for i = 1:nEpochs
    events = EEG.epoch(i).eventtype;
    if iscell(events)
        tag = events{1};         
    else
        tag = events;
    end
    epochOdor(i) = str2double(tag);  
end

chocIdx = epochOdor == 5;
roseIdx = epochOdor == 6;

data_choc = data(:,:,chocIdx);
data_rose = data(:,:,roseIdx);

bands = struct('name', {'Theta', 'Gamma'}, ...
               'range', {[4 8], [30 50]});

chanIdx = 1; 

figure;
plotIdx = 1;

for b = 1:length(bands)
    freqRange = bands(b).range;

    [powerChoc, timeVec] = compute_band_power(data_choc, fs, chanIdx, freqRange, EEG.xmin);

    [powerRose, ~] = compute_band_power(data_rose, fs, chanIdx, freqRange, EEG.xmin);

    subplot(1, 2, b);
    plot(timeVec, powerChoc, 'b', 'LineWidth', 1.5, 'DisplayName', 'Chocolate');
    hold on;
    plot(timeVec, powerRose, 'r', 'LineWidth', 1.5, 'DisplayName', 'Rose');
    xlabel('Time (s)');
    ylabel(sprintf('%s Power', bands(b).name));
    title(sprintf('%s Band Power vs. Time', bands(b).name));
    legend;
    grid on;
end

sgtitle(sprintf('STFT-Based Power Curves (Channel %d)', chanIdx));

function [meanPower, timeVec] = compute_band_power(data, fs, chanIdx, freqRange, epochStart)
    window = hamming(128);      % Shorter window for better time resolution (~0.5s)
    noverlap = 120;             % Strong overlap for smoother curves
    nfft = 256;

    nEpochs = size(data, 3);
    for ep = 1:nEpochs
        signal = squeeze(data(chanIdx,:,ep));
        [S, F, T] = spectrogram(signal, window, noverlap, nfft, fs);
        P = abs(S).^2;  

        allPower(ep,:,:) = P;
    end

    bandIdx = F >= freqRange(1) & F <= freqRange(2);
    bandPower = squeeze(mean(allPower(:, bandIdx, :), 2));

    meanPower = mean(bandPower, 1);  

    timeVec = T + epochStart;
end
