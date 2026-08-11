%% ================= BATCH BURST + STATE EXPORT PIPELINE =================
clear; clc; close all;

%% -------- SETTINGS --------
patientID = "PD13";
baseDir = "/data/4_GAIT_DATA_allpatients/4_GAIT_DATA_allpatients/PD13";

%sessions = ["T3","T6","T8"];
%sessions = ["T2","T3","T11"];
sessions = ["T5","T6","T7"];
%sessions = ["T3","T4","T5"];

fs = 250;
lowBeta = [13 20];
highBeta = [20 30];
burstPercentile = 75;

stateCodes = [-3, -1, 0, 1, 2, 3, 4];
stateNames = ["FREEZE", "STAND_POST", "STAND_PRE", "WALK", "TURN", "TERM", "INIT"];

%% -------- STORAGE --------
burstRows = cell(0, 19);        % one row per burst
stateRows = cell(0, 14);        % one row per continuous state bout
freezeRows = cell(0, 8);        % one row per freeze bout (subset of state bouts)
channelRows = cell(0, 7);       % one row per session

%% ================= LOOP OVER SESSIONS =================
for s = sessions
    fprintf("=== Processing %s ===", s);

    %% ---- LOAD FILES ----
    dataFile = fullfile(baseDir, patientID + "_" + s + "_dataFile.mat");
    freezeFile = fullfile(baseDir, patientID + "_stateMvt_freezingKin_file" + extractAfter(s, "T") + ".mat");

    assert(isfile(dataFile), "Missing dataFile: %s", dataFile);
    assert(isfile(freezeFile), "Missing freezeFile: %s", freezeFile);

    D = load(dataFile);
    F = load(freezeFile);
    dName = fieldnames(D);
    fName = fieldnames(F);
    dataFileStruct = D.(dName{1});
    stateMvt = F.(fName{1});

    %% ---- RAW LFP FIELD SELECTION ----
    if ~isfield(dataFileStruct, "LFP") || ~isstruct(dataFileStruct.LFP)
        error("No LFP struct found in %s", dataFile);
    end

    [lfpRaw, sourceField] = getRawLfpMatrix(dataFileStruct.LFP);
    lfpRaw = orientLfpMatrix(lfpRaw, dataFileStruct.LFP);

    fprintf("Using raw LFP field: %s", sourceField);
    fprintf("Raw LFP size after orientation: %d x %d", size(lfpRaw,1), size(lfpRaw,2));

    [lfp, selectedIdx, betaScores, selectedName] = selectBestLfpChannel(lfpRaw, fs, dataFileStruct.LFP);
    fprintf("Selected channel: %s (index %d)", selectedName, selectedIdx);
    fprintf("Beta power proxy for selected channel: %.6f", betaScores(selectedIdx));

    channelRows(end+1, :) = {patientID, s, sourceField, size(lfpRaw,2), selectedIdx, selectedName, betaScores(selectedIdx)}; %#ok<AGROW>

    lfp = lfp - mean(lfp, "omitnan");

    %% ---- ALIGN STATE VECTOR IF NEEDED ----
    stateMvt = stateMvt(:);
    if numel(stateMvt) ~= numel(lfp)
        stateMvt = resampleStateVectorNearest(stateMvt, numel(lfp));
    end
    stateMvt = round(stateMvt(:));
    t = (0:numel(lfp)-1)' / fs;

    %% ---- STATE BOUT TABLE ----
    stateBouts = getLabeledBouts(stateMvt);
    for i = 1:height(stateBouts)
        code = double(stateBouts.code(i));
        idx1 = double(stateBouts.startIdx(i));
        idx2 = double(stateBouts.endIdx(i));
        if idx1 < 1 || idx2 < idx1 || idx2 > numel(t)
            continue
        end
        name = getStateName(code, stateCodes, stateNames);
        durSec = (idx2 - idx1 + 1) / fs;

        prevCode = NaN; prevName = "UNKNOWN";
        nextCode = NaN; nextName = "UNKNOWN";
        if idx1 > 1
            prevCode = stateMvt(idx1 - 1);
            prevName = getStateName(prevCode, stateCodes, stateNames);
        end
        if idx2 < numel(stateMvt)
            nextCode = stateMvt(idx2 + 1);
            nextName = getStateName(nextCode, stateCodes, stateNames);
        end

        stateRows(end+1, :) = {patientID, s, i, code, name, idx1, idx2, t(idx1), t(idx2), durSec, prevCode, prevName, nextCode, nextName}; %#ok<AGROW>

        if code == -3
            freezeRows(end+1, :) = {patientID, s, i, idx1, idx2, t(idx1), t(idx2), durSec}; %#ok<AGROW>
        end
    end

    freezeBouts = getBouts(stateMvt == -3);

    %% ---- FILTER + BURST DETECTION ----
    lfpLow = bandpassFilterLocal(lfp, fs, lowBeta(1), lowBeta(2));
    lfpHigh = bandpassFilterLocal(lfp, fs, highBeta(1), highBeta(2));
    envLow = abs(hilbert(lfpLow));
    envHigh = abs(hilbert(lfpHigh));

    lowThr = prctile(envLow, burstPercentile);
    highThr = prctile(envHigh, burstPercentile);
    minDurLow = 2 / lowBeta(1);
    minDurHigh = 2 / highBeta(1);

    lowBursts = detectBursts(envLow, fs, lowThr, minDurLow);
    highBursts = detectBursts(envHigh, fs, highThr, minDurHigh);

    fprintf("Detected low-beta bursts:  %d", size(lowBursts, 1));
    fprintf("Detected high-beta bursts: %d", size(highBursts, 1));

    %% ---- EXPORT BURST ROWS FOR THIS SESSION ----
    burstRows = [burstRows; exportBurstRows(patientID, s, "low", lowBursts, envLow, fs, t, stateMvt, freezeBouts, stateCodes, stateNames)]; %#ok<AGROW>
    burstRows = [burstRows; exportBurstRows(patientID, s, "high", highBursts, envHigh, fs, t, stateMvt, freezeBouts, stateCodes, stateNames)]; %#ok<AGROW>
end

%% ================= TABLES =================
burstTable = cell2table(burstRows, ...
    'VariableNames', {'patient','session','band','burst_id','burst_start_idx','burst_end_idx','burst_start_time','burst_end_time','burst_mid_time','burst_duration_sec','peak_amplitude','mean_amplitude','integrated_env','state_at_onset','state_at_mid','state_name_at_mid','freeze_episode_id','freeze_relative_time','freeze_onset_time'});

stateTable = cell2table(stateRows, ...
    'VariableNames', {'patient','session','bout_id','state_code','state_name','start_idx','end_idx','start_time','end_time','duration_sec','preceding_code','preceding_name','following_code','following_name'});

freezeEpisodeTable = cell2table(freezeRows, ...
    'VariableNames', {'patient','session','episode_id','start_idx','end_idx','start_time','end_time','duration_sec'});

channelTable = cell2table(channelRows, ...
    'VariableNames', {'patient','session','sourceField','nChannels','selectedIdx','selectedName','betaScore'});

%% ================= EXPORT =================
writetable(burstTable, fullfile(baseDir, patientID + "_burst_table.csv"));
writetable(stateTable, fullfile(baseDir, patientID + "_state_table.csv"));
writetable(freezeEpisodeTable, fullfile(baseDir, patientID + "_freeze_episode_table.csv"));
writetable(channelTable, fullfile(baseDir, patientID + "_channel_selection.csv"));

save(fullfile(baseDir, patientID + "_exports.mat"), "burstTable", "stateTable", "freezeEpisodeTable", "channelTable");

disp("DONE — exported burst_table.csv, state_table.csv, freeze_episode_table.csv, and channel_selection.csv");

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

function [lfp, bestIdx, betaScores, bestName] = selectBestLfpChannel(raw, fs, lfpStruct)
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
    fprintf("Channel beta power proxy (13-30 Hz):");
    for ch = 1:nCh
        temp = bandpassFilterLocal(double(raw(:,ch)), fs, 13, 30);
        betaScores(ch) = mean(temp.^2, "omitnan");
        fprintf("  %d) %s : %.6f", ch, chNames(ch), betaScores(ch));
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

function bursts = detectBursts(env, fs, thr, minDur)
    above = env > thr;
    bursts = zeros(0, 2);
    inBurst = false;
    s = NaN;
    for i = 1:numel(above)
        if above(i) && ~inBurst
            s = i;
            inBurst = true;
        elseif ~above(i) && inBurst
            e = i - 1;
            dur = (e - s + 1) / fs;
            if dur >= minDur
                bursts(end+1, :) = [s e]; %#ok<AGROW>
            end
            inBurst = false;
            s = NaN;
        end
    end
    if inBurst
        e = numel(above);
        dur = (e - s + 1) / fs;
        if dur >= minDur
            bursts(end+1, :) = [s e]; %#ok<AGROW>
        end
    end
end

function rows = exportBurstRows(patientID, sessionID, bandName, bursts, env, fs, t, stateMvt, freezeBouts, stateCodes, stateNames)
    rows = cell(0, 19);
    if isempty(bursts)
        return
    end
    for b = 1:size(bursts, 1)
        sIdx = bursts(b,1);
        eIdx = bursts(b,2);
        midIdx = round((sIdx + eIdx) / 2);
        burstStartTime = t(sIdx);
        burstEndTime = t(eIdx);
        burstMidTime = t(midIdx);
        burstDurSec = (eIdx - sIdx + 1) / fs;
        peakAmp = max(env(sIdx:eIdx));
        meanAmp = mean(env(sIdx:eIdx), "omitnan");
        intEnv = trapz(t(sIdx:eIdx), env(sIdx:eIdx));
        stateOnset = stateMvt(sIdx);
        stateMid = stateMvt(midIdx);
        stateNameMid = getStateName(stateMid, stateCodes, stateNames);
        [freezeEpisodeID, relTime, freezeOnsetTime] = assignFreezeEpisode(midIdx, freezeBouts, t);
        rows(end+1, :) = { ...
            patientID, sessionID, bandName, b, ...
            sIdx, eIdx, burstStartTime, burstEndTime, burstMidTime, ...
            burstDurSec, peakAmp, meanAmp, intEnv, ...
            stateOnset, stateMid, stateNameMid, ...
            freezeEpisodeID, relTime, freezeOnsetTime}; %#ok<AGROW>
    end
end

function [episodeID, relTime, onsetTime] = assignFreezeEpisode(midIdx, freezeBouts, t)
    episodeID = NaN;
    relTime = NaN;
    onsetTime = NaN;
    for k = 1:size(freezeBouts, 1)
        if midIdx >= freezeBouts(k,1) && midIdx <= freezeBouts(k,2)
            episodeID = k;
            onsetTime = t(freezeBouts(k,1));
            relTime = t(midIdx) - onsetTime;
            return
        end
    end
end

function bouts = getBouts(binaryVec)
    x = binaryVec(:) ~= 0;
    d = diff([false; x; false]);
    starts = find(d == 1);
    stops = find(d == -1) - 1;
    bouts = [starts stops];
end

function bouts = getLabeledBouts(stateVec)
    x = stateVec(:);
    if isempty(x)
        bouts = table([], [], [], 'VariableNames', {'code','startIdx','endIdx'});
        return
    end
    changeIdx = [1; find(diff(x) ~= 0) + 1; numel(x) + 1];
    starts = changeIdx(1:end-1);
    stops = changeIdx(2:end) - 1;
    codes = x(starts);
    bouts = table(codes, starts, stops, 'VariableNames', {'code','startIdx','endIdx'});
end

function name = getStateName(code, stateCodes, stateNames)
    idx = find(stateCodes == code, 1);
    if isempty(idx)
        name = "UNKNOWN";
    else
        name = stateNames(idx);
    end
end

function y = resampleStateVectorNearest(x, newLen)
    x = double(x(:));
    oldLen = numel(x);
    tOld = linspace(0, 1, oldLen);
    tNew = linspace(0, 1, newLen);
    y = interp1(tOld, x, tNew, "nearest", "extrap");
    y = round(y(:));
end
