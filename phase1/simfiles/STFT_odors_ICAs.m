

fs = EEG.srate;                  % Sampling rate (e.g., 250 Hz)
EEG.icaact = pagemtimes((EEG.icaweights * EEG.icasphere), EEG.data(EEG.icachansind, :, :));
icaData = EEG.icaact;            % ICA data (ICs x time x trials)
nEpochs = EEG.trials;
nICs = size(icaData,1);


usedICs = [1 2 3 4 5 6]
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

data_choc = icaData(usedICs,:,chocIdx);
data_rose = icaData(usedICs,:,roseIdx);

bands = struct('name', {'Theta', 'Gamma'}, ...
               'range', {[4 8], [30 50]});

for ic = 1:length(usedICs)
    icNum = usedICs(ic);
    figure;

    for b = 1:length(bands)
        freqRange = bands(b).range;

        [powerChoc, timeVec] = compute_band_power(data_choc, fs, ic, freqRange, EEG.xmin);

        [powerRose, ~] = compute_band_power(data_rose, fs, ic, freqRange, EEG.xmin);

        subplot(1, 2, b);
        plot(timeVec, powerChoc, 'b', 'LineWidth', 1.5, 'DisplayName', 'Chocolate');
        hold on;
        plot(timeVec, powerRose, 'r', 'LineWidth', 1.5, 'DisplayName', 'Rose');
        xlabel('Time (s)');
        ylabel(sprintf('%s Power', bands(b).name));
        title(sprintf('IC %d - %s Band', icNum, bands(b).name));
        legend;
        grid on;
    end

    sgtitle(sprintf('STFT-Based Power (IC %d)', icNum));
end

function [meanPower, timeVec] = compute_band_power(data, fs, compIdx, freqRange, epochStart)
    window = hamming(128);
    noverlap = 120;
    nfft = 256;

    nEpochs = size(data, 3);
    for ep = 1:nEpochs
        signal = squeeze(data(compIdx,:,ep));
        [S, F, T] = spectrogram(signal, window, noverlap, nfft, fs);
        P = abs(S).^2;

        allPower(ep,:,:) = P;
    end
    bandIdx = F >= freqRange(1) & F <= freqRange(2);
    bandPower = squeeze(mean(allPower(:, bandIdx, :), 2));
    meanPower = mean(bandPower, 1);  % Avg across epochs

    timeVec = T + epochStart;
end
