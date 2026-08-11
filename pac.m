%% ================= PAC ANALYSIS PIPELINE =================
clear; clc; close all;

%% -------- SETTINGS --------
patientID = "PD19";
baseDir = "/data/4_GAIT_DATA_allpatients/4_GAIT_DATA_allpatients/PD19";

%sessions = ["T3","T6","T8"];
%sessions = ["T2","T3","T11"];
%sessions = ["T5","T6","T7"];
sessions = ["T3","T4","T5"];

fs = 250;

phaseBand = [8 12];
ampBand = [20 30];

winLen = 2.0;
step = 0.25;
nBins = 18;

walkCode = 1;
turnCode = 2;
freezeCode = -3;

%% -------- STORAGE --------
pacRows = cell(0, 12);

%% ================= LOOP =================
for s = sessions
    fprintf("\n=== Processing %s ===\n", s);

    dataFile = fullfile(baseDir, patientID + "_" + s + "_dataFile.mat");
    stateFile = fullfile(baseDir, patientID + "_stateMvt_freezingKin_file" + extractAfter(s, "T") + ".mat");

    assert(isfile(dataFile), "Missing dataFile: %s", dataFile);
    assert(isfile(stateFile), "Missing state file: %s", stateFile);

    D = load(dataFile);
    F = load(stateFile);

    dName = fieldnames(D);
    fName = fieldnames(F);

    dataFileStruct = D.(dName{1});
    stateMvt = F.(fName{1});

    if ~isfield(dataFileStruct, "LFP") || ~isstruct(dataFileStruct.LFP)
        error("No LFP struct found in %s", dataFile);
    end

    [lfpRaw, sourceField] = getRawLfpMatrix(dataFileStruct.LFP);
    lfpRaw = orientLfpMatrix(lfpRaw, dataFileStruct.LFP);

    [lfp, selectedIdx, betaScores, selectedName] = selectBestLfpChannel(lfpRaw, fs, dataFileStruct.LFP, [13 20], [20 30]);
    lfp = lfp - mean(lfp, "omitnan");

    stateMvt = stateMvt(:);
    if numel(stateMvt) ~= numel(lfp)
        stateMvt = resampleStateVectorNearest(stateMvt, numel(lfp));
    end
    stateMvt = round(stateMvt(:));

    bouts = getLabeledBouts(stateMvt);

    bouts = labelTurnFreezeEpisodes(bouts, turnCode, freezeCode);

    pacTblSession = extractPacWindows(lfp, fs, bouts, patientID, s, phaseBand, ampBand, winLen, step, nBins);

    pacRows = [pacRows; table2cell(pacTblSession)]; %#ok<AGROW>
end

%% ================= TABLE =================
pacTable = cell2table(pacRows, ...
    'VariableNames', {'patient','session','episodeType','boutID','startIdx','endIdx','centerTime','phaseBand','ampBand','mi','selectedChannel','sourceField'});

writetable(pacTable, fullfile(baseDir, patientID + "_pac_table.csv"));

disp("DONE — exported PAC table.");

%% ================= FUNCTIONS =================

function [raw, sourceField] = getRawLfpMatrix(lfpStruct)
    preferred = ["data","LeftBC","RightBC","LeftAB","RightAB","LeftCD","RightCD"];
    raw = [];
    sourceField = "";
    for k = 1:numel(preferred)
        if isfield(lfpStruct, preferred(k)) && isnumeric(lfpStruct.(preferred(k))) && numel(lfpStruct.(preferred(k))) > 1
            raw = lfpStruct.(preferred(k));
            sourceField = preferred(k);
            return
        end
    end
    f = fieldnames(lfpStruct);
    for i = 1:numel(f)
        val = lfpStruct.(f{i});
        if isnumeric(val) && numel(val) > 1
            raw = val;
            sourceField = string(f{i});
            return
        end
    end
    error("No numeric LFP matrix/vector field found.");
end

function raw = orientLfpMatrix(raw, lfpStruct)
    if isvector(raw)
        raw = raw(:);
        return
    end
    raw = double(raw);
    if isfield(lfpStruct, "channel_names")
        chNames = lfpStruct.channel_names;
        nCh = numel(chNames);
        if size(raw,2) == nCh
            return
        elseif size(raw,1) == nCh && size(raw,2) ~= nCh
            raw = raw.';
            return
        end
    end
    if size(raw,1) < size(raw,2) && size(raw,1) <= 16
        raw = raw.';
    end
end

function [lfp, bestIdx, betaScores, bestName] = selectBestLfpChannel(raw, fs, lfpStruct, lowBeta, highBeta)
    if isvector(raw)
        lfp = raw(:);
        bestIdx = 1;
        betaScores = 1;
        bestName = "single_channel";
        return
    end
    nCh = size(raw,2);
    betaScores = nan(nCh,1);
    chNames = getChannelNames(lfpStruct, nCh);
    fprintf("Channel beta power proxy (13-30 Hz):\n");
    for ch = 1:nCh
        temp = bandpassFilterLocal(double(raw(:,ch)), fs, 13, 30);
        betaScores(ch) = mean(temp.^2, "omitnan");
        fprintf("  %d) %s : %.6f\n", ch, chNames(ch), betaScores(ch));
    end
    [~, bestIdx] = max(betaScores);
    lfp = double(raw(:, bestIdx));
    bestName = chNames(bestIdx);
end

function chNames = getChannelNames(lfpStruct, nCh)
    if isfield(lfpStruct, "channel_names") && ~isempty(lfpStruct.channel_names)
        names = lfpStruct.channel_names;
        chNames = string(names);
        if numel(chNames) ~= nCh
            chNames = compose("ch%d", (1:nCh)');
        else
            chNames = chNames(:);
        end
    else
        chNames = compose("ch%d", (1:nCh)');
    end
end

function xFilt = bandpassFilterLocal(x, fs, f1, f2)
    x = double(x(:));
    [b, a] = butter(4, [f1 f2] / (fs/2), "bandpass");
    xFilt = filtfilt(b, a, x);
end

function y = resampleStateVectorNearest(x, newLen)
    x = double(x(:));
    oldLen = numel(x);
    tOld = linspace(0, 1, oldLen);
    tNew = linspace(0, 1, newLen);
    y = interp1(tOld, x, tNew, "nearest", "extrap");
    y = round(y(:));
end

function bouts = getLabeledBouts(stateVec)
    x = stateVec(:);
    changeIdx = [1; find(diff(x) ~= 0) + 1; numel(x) + 1];
    starts = changeIdx(1:end-1);
    stops = changeIdx(2:end) - 1;
    codes = x(starts);
    bouts = table(codes, starts, stops, 'VariableNames', {'code','startIdx','endIdx'});
end

function bouts = labelTurnFreezeEpisodes(bouts, turnCode, freezeCode)
    bouts.episodeType = repmat("other", height(bouts), 1);
    tfFlag = ismember(bouts.code, [turnCode freezeCode]);
    tfCluster = nan(height(bouts),1);
    clusterID = 0;
    prevTF = false;
    for i = 1:height(bouts)
        if tfFlag(i) && ~prevTF
            clusterID = clusterID + 1;
        end
        if tfFlag(i)
            tfCluster(i) = clusterID;
        end
        prevTF = tfFlag(i);
    end
    bouts.tfCluster = tfCluster;

    uniqueClusters = unique(tfCluster(~isnan(tfCluster)));
    for c = uniqueClusters'
        idx = find(tfCluster == c);
        codes = bouts.code(idx);
        freezeIdx = idx(codes == freezeCode);
        turnIdx = idx(codes == turnCode);

        if isempty(freezeIdx)
            bouts.episodeType(turnIdx) = "stableTurn";
        else
            firstFreezeStart = bouts.startIdx(min(freezeIdx));
            bouts.episodeType(turnIdx(bouts.startIdx(turnIdx) < firstFreezeStart)) = "preFreezeTurn";
            bouts.episodeType(turnIdx(bouts.startIdx(turnIdx) >= firstFreezeStart)) = "postFreezeTurn";
            bouts.episodeType(freezeIdx) = "freeze";
        end
    end
end

function pacTbl = extractPacWindows(lfp, fs, bouts, patientID, sessionID, phaseBand, ampBand, winLen, step, nBins)
    halfW = round((winLen * fs) / 2);
    stepSamp = max(1, round(step * fs));
    phaseBandStr = sprintf("%d-%d", phaseBand(1), phaseBand(2));
    ampBandStr = sprintf("%d-%d", ampBand(1), ampBand(2));

    rows = cell(0, 12);

    keepTypes = ["preFreezeTurn","stableTurn","freeze"];

    for b = 1:height(bouts)
        if ~ismember(string(bouts.episodeType(b)), keepTypes)
            continue
        end

        sIdx = bouts.startIdx(b);
        eIdx = bouts.endIdx(b);

        if (eIdx - sIdx + 1) < round(winLen * fs)
            continue
        end

        centers = (sIdx + halfW):stepSamp:(eIdx - halfW);
        for ci = 1:numel(centers)
            center = centers(ci);
            wStart = center - halfW;
            wEnd = wStart + round(winLen * fs) - 1;

            if wStart < 1 || wEnd > numel(lfp)
                continue
            end

            x = lfp(wStart:wEnd);
            mi = tortPAC_MI(x, fs, phaseBand, ampBand, nBins);

            rows(end+1, :) = { ...
                patientID, ...
                sessionID, ...
                string(bouts.episodeType(b)), ...
                bouts.code(b), ...
                wStart, ...
                wEnd, ...
                center / fs, ...
                phaseBandStr, ...
                ampBandStr, ...
                mi, ...
                "selected_channel", ...
                "LFP" ...
            }; %#ok<AGROW>
        end
    end

    pacTbl = cell2table(rows, ...
        'VariableNames', {'patient','session','episodeType','boutID','startIdx','endIdx','centerTime','phaseBand','ampBand','mi','selectedChannel','sourceField'});
end

function mi = tortPAC_MI(x, fs, phaseBand, ampBand, nBins)
    xPhase = bandpassFilterLocal(x, fs, phaseBand(1), phaseBand(2));
    xAmp = bandpassFilterLocal(x, fs, ampBand(1), ampBand(2));
    phase = angle(hilbert(xPhase));
    amp = abs(hilbert(xAmp));

    edges = linspace(-pi, pi, nBins + 1);
    ampByBin = zeros(nBins,1);

    for b = 1:nBins
        if b < nBins
            idx = phase >= edges(b) & phase < edges(b+1);
        else
            idx = phase >= edges(b) & phase <= edges(b+1);
        end
        if any(idx)
            ampByBin(b) = mean(amp(idx), "omitnan");
        else
            ampByBin(b) = 0;
        end
    end

    p = ampByBin / sum(ampByBin);
    p = p + eps;
    p = p / sum(p);

    u = ones(nBins,1) / nBins;
    mi = sum(p .* log((p + eps) ./ u)) / log(nBins);
end
