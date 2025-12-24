
datasetIdx = [10, 20, 37];  % Example: mildcontrol = ALLEEG(1), MCI control = ALLEEG(2), healthy control = ALLEEG(3)
groupNames = {'Mild Control', 'MCI Control', 'Healthy Control'};

usedICs = [1 2 3 4 5 6];

bands = struct('name', {'Theta', 'Gamma'}, 'range', {[4 8], [30 50]});

allDataChoc = cell(1, length(datasetIdx));
allDataRose = cell(1, length(datasetIdx));
fs_all = zeros(1, length(datasetIdx));
epochStart_all = zeros(1, length(datasetIdx));

for d = 1:length(datasetIdx)
    EEG = ALLEEG(datasetIdx(d));
    EEG = eeg_checkset(EEG);

    fs_all(d) = EEG.srate;
    epochStart_all(d) = EEG.xmin;

    if isempty(EEG.icaact)
        EEG.icaact = pagemtimes((EEG.icaweights * EEG.icasphere), EEG.data(EEG.icachansind,:,:));
    end
    icaData = EEG.icaact;

    nEpochs = EEG.trials;
    epochOdor = zeros(1, nEpochs);
    for iEp = 1:nEpochs
        events = EEG.epoch(iEp).eventtype;
        if iscell(events)
            tag = events{1};
        else
            tag = events;
        end
        epochOdor(iEp) = str2double(tag);
    end

    chocIdx = epochOdor == 5;
    roseIdx = epochOdor == 6;

    allDataChoc{d} = icaData(usedICs,:,chocIdx);
    allDataRose{d} = icaData(usedICs,:,roseIdx);
end

for ic = 1:length(usedICs)
    icNum = usedICs(ic);
    figure('Name', sprintf('IC %d - Chocolate STFT Comparison', icNum), 'NumberTitle', 'off');
    for b = 1:length(bands)
        freqRange = bands(b).range;

        subplot(2,2,b); 
        hold on;
        for d = 1:length(datasetIdx)
            [powerChoc, timeVec] = compute_band_power(allDataChoc{d}, fs_all(d), ic, freqRange, epochStart_all(d));
            plot(timeVec, powerChoc, 'LineWidth', 1.5, 'DisplayName', groupNames{d});
        end
        xlabel('Time (s)');
        ylabel(sprintf('%s Power', bands(b).name));
        title(sprintf('IC %d - %s Band - Chocolate', icNum, bands(b).name));
        legend('Location', 'best');
        grid on;
        hold off;
    end

  
    figure('Name', sprintf('IC %d - Rose STFT Comparison', icNum), 'NumberTitle', 'off');
    for b = 1:length(bands)
        freqRange = bands(b).range;

        subplot(2,2,b); % 2 rows, 2 cols, subplot index = b
        hold on;
        for d = 1:length(datasetIdx)
            [powerRose, timeVec] = compute_band_power(allDataRose{d}, fs_all(d), ic, freqRange, epochStart_all(d));
            plot(timeVec, powerRose, 'LineWidth', 1.5, 'DisplayName', groupNames{d});
        end
        xlabel('Time (s)');
        ylabel(sprintf('%s Power', bands(b).name));
        title(sprintf('IC %d - %s Band - Rose', icNum, bands(b).name));
        legend('Location', 'best');
        grid on;
        hold off;
    end
end


function [meanPower, timeVec] = compute_band_power(data, fs, compIdx, freqRange, epochStart)
    window = hamming(128);
    noverlap = 120;
    nfft = 256;

    nEpochs = size(data, 3);
    allPower = zeros(nEpochs, length(freqRange(1):freqRange(2)), 1); % prealloc (approximate)
    powerList = [];

    for ep = 1:nEpochs
        signal = squeeze(data(compIdx,:,ep));
        [S, F, T] = spectrogram(signal, window, noverlap, nfft, fs);
        P = abs(S).^2;

        bandIdx = F >= freqRange(1) & F <= freqRange(2);
        bandPower = mean(P(bandIdx, :), 1);
        powerList(ep,:) = bandPower;
    end

    meanPower = mean(powerList, 1);  
    timeVec = T + epochStart;
end