function run_batch()
    % RUN_BATCH  Run main_wavelet for all signals in ./signals and parameter grid,
    %            then compute and export summary tables (CSV) for easier analysis.
    
    baseDir    = fileparts(mfilename('fullpath'));
    signalsDir = fullfile(baseDir, 'signals');
    resultsDir = fullfile(baseDir, 'results');
    addpath(fullfile(baseDir,'fun'));
    
    %% 1) CLEAN resultsDir
    if exist(resultsDir,'dir')
        fprintf('Removing old results directory: %s\n', resultsDir);
        rmdir(resultsDir,'s');
    end
    mkdir(resultsDir);
    fprintf('Created new results directory: %s\n', resultsDir);
    
    %% 2) FIND SIGNALS
    files_wav = dir(fullfile(signalsDir,'*.wav'));
    files_mat = dir(fullfile(signalsDir,'*.mat'));
    files = [files_wav; files_mat];
    
    if isempty(files)
        warning('No .wav or .mat files found in %s. Nothing to process.', signalsDir);
        return;
    end
    
    fprintf('Found %d signal(s) in %s\n', numel(files), signalsDir);
    
    %% 3) PARAMETER GRID
    % Adjust these lists as needed:
    targetSNRs       = [0, 10, 20];        % dB
    bw_fc_rel        = [0.1, 0.4];         % Hz
    bw_ords          = [4, 6];             % filter order
    level_prctiles   = [0.4, 0.7];         % fraction of max level
    waveletList      = {'db4','db8','sym4','sym8','coif5'};
    useLevelDepList  = [0, 1];             % 0 = jedan T, 1 = level-dependent T_j
    
    allSummaries = {};
    runIdx = 0;
    
    %% 4) LOOP OVER SIGNALS AND PARAMETER SETS
    for f = 1:numel(files)
        audioPath = fullfile(files(f).folder, files(f).name);
        [~, signalName, ~] = fileparts(audioPath);
    
        for sIdx = 1:numel(targetSNRs)
            for fcIdx = 1:numel(bw_fc_rel)
                for ordIdx = 1:numel(bw_ords)
                    for lvlIdx = 1:numel(level_prctiles)
                        for ldIdx = 1:numel(useLevelDepList)

                            target_SNR_dB    = targetSNRs(sIdx);
                            bw_fc            = bw_fc_rel(fcIdx);
                            bw_ord           = bw_ords(ordIdx);
                            level_prctile    = level_prctiles(lvlIdx);
                            useLevelDependent = useLevelDepList(ldIdx);

                            % Unique output directory for this (signal, paramSet)
                            outSubDirName = sprintf('SNR%02d_fc%04d_ord%d_lvl%02d_LD%d', ...
                                target_SNR_dB, round(1000*bw_fc), bw_ord, round(level_prctile*100), useLevelDependent);
                            outDir = fullfile(resultsDir, signalName, outSubDirName);
                            fprintf('\n=== RUN %d: %s | %s ===\n', ...
                                runIdx+1, signalName, outSubDirName);

                            % Call main_wavelet (one run)
                            summary = main_wavelet(audioPath, ...
                                target_SNR_dB, bw_fc, bw_ord, level_prctile, ...
                                waveletList, outDir, useLevelDependent);

                            runIdx = runIdx + 1;
                            allSummaries{runIdx,1} = summary;
                        end
                    end
                end
            end
        end
    end
    
    fprintf('\nTotal runs: %d\n', runIdx);
    
    %% 5) SAVE RAW SUMMARY
    summary_all = allSummaries;
    save(fullfile(resultsDir,'summary_all.mat'), 'summary_all');
    
    %% 6) BUILD ANALYSIS TABLES (FOR EXCEL)
    
    % Convert cell array of structs -> vector of structs
    S = [summary_all{:}];

    %% 6.1) ALL-METHOD table (one row = one method within one run)
    T_allMethods = table();
    
    for i = 1:numel(S)
        labels = S(i).allMethodLabels(:);  % Mx1 cell
        deltas = S(i).allMethodDelta(:);   % Mx1 double
        M = numel(labels);
    
        tmp = table( ...
            repmat(string(S(i).signalName), M, 1), ...
            repmat(S(i).target_SNR_dB,     M, 1), ...
            repmat(S(i).bw_fc_rel,         M, 1), ...
            repmat(S(i).bw_ord,            M, 1), ...
            repmat(S(i).level_prctile,     M, 1), ...
            repmat(S(i).useLevelDependent, M, 1), ...
            string(labels), ...
            deltas, ...
            'VariableNames', {'Signal','TargetSNR_dB','BW_fc_rel','BW_ord', ...
                              'Level_prctile','UseLevelDep','Method','DeltaSNR_dB'});
    
        T_allMethods = [T_allMethods; tmp]; %#ok<AGROW>
    end
    
    % Save for Excel
    writetable(T_allMethods, fullfile(resultsDir,'all_methods_all_runs.csv'));

    summary_signal_method_allruns = groupsummary(T_allMethods, {'Signal','Method'}, {'mean','std'}, 'DeltaSNR_dB');
    summary_signal_method_allruns.Properties.VariableNames{end-1} = 'MeanDeltaAllRuns';
    summary_signal_method_allruns.Properties.VariableNames{end}   = 'StdDeltaAllRuns';
    
    writetable(summary_signal_method_allruns, ...
        fullfile(resultsDir,'summary_signal_method_ALLRUNS.csv'));
    
    % Basic per-run table (one row = one run)
        T_runs = table( ...
        {S.audioFile}', ...
        {S.signalName}', ...
        [S.target_SNR_dB]', ...
        [S.bw_fc_rel]', ...
        [S.bw_ord]', ...
        [S.level_prctile]', ...
        [S.useLevelDependent]', ...
        [S.snr_in_dB]', ...
        [S.snr_filt_dB]', ...
        [S.delta_filt_dB]', ...
        {S.bestMethod}', ...
        [S.bestDeltaOverall]', ...
        [S.snr_best_dB]', ...
        [S.E_butter]', ...
        [S.E_best]', ...
        'VariableNames', {'AudioFile','Signal','TargetSNR_dB','BW_fc_rel','BW_ord', ...
                      'Level_prctile','UseLevelDep','SNR_in_dB','SNR_filt_dB', ...
                      'Delta_filt_dB','BestMethod','BestDeltaOverall', ...
                      'SNR_best_dB','E_butter','E_best'});
    
    % Save per-run overview (each line = one experiment)
    writetable(T_runs, fullfile(resultsDir,'summary_all_runs.csv'));
    
    % Table for grouping (best method results per run)
        Tbl = table( ...
        T_runs.Signal, ...
        T_runs.BestMethod, ...
        T_runs.BestDeltaOverall, ...
        T_runs.TargetSNR_dB, ...
        T_runs.Level_prctile, ...
        T_runs.UseLevelDep, ...
        'VariableNames', {'Signal','Method','BestDelta','TargetSNR_dB','Level_prctile','UseLevelDep'});
    
    % 6.1. For each SIGNAL and METHOD:
    %       - how many times this method was best (GroupCount)
    %       - mean / std of BestDelta
    summary_signal_method = groupsummary(Tbl, {'Signal','Method'}, ...
                                         {'mean','std'}, 'BestDelta');
    % Rename columns for clarity
    summary_signal_method.Properties.VariableNames{end-1} = 'MeanBestDelta';
    summary_signal_method.Properties.VariableNames{end}   = 'StdBestDelta';
    
    writetable(summary_signal_method, ...
        fullfile(resultsDir,'summary_signal_method.csv'));
    
    % 6.2. Overall (across all signals) per METHOD
    summary_method_overall = groupsummary(Tbl, 'Method', {'mean','std'}, 'BestDelta');
    summary_method_overall.Properties.VariableNames{end-1} = 'MeanBestDelta';
    summary_method_overall.Properties.VariableNames{end}   = 'StdBestDelta';
    
    writetable(summary_method_overall, ...
        fullfile(resultsDir,'summary_method_overall.csv'));
    
    % 6.3. Sensitivity to TargetSNR: per (Signal, TargetSNR_dB, Method)
    summary_signal_SNR_method = groupsummary(Tbl, {'Signal','TargetSNR_dB','Method'}, ...
                                             'mean', 'BestDelta');
    summary_signal_SNR_method.Properties.VariableNames{end} = 'MeanBestDelta';
    
    writetable(summary_signal_SNR_method, ...
        fullfile(resultsDir,'summary_signal_SNR_method.csv'));
    
    % 6.4. Sensitivity to Level_prctile: per (Signal, Level_prctile, Method)
    summary_signal_Level_method = groupsummary(Tbl, {'Signal','Level_prctile','Method'}, ...
                                               'mean', 'BestDelta');
    summary_signal_Level_method.Properties.VariableNames{end} = 'MeanBestDelta';
    
    writetable(summary_signal_Level_method, ...
        fullfile(resultsDir,'summary_signal_Level_method.csv'));
    
    fprintf('\nAnalysis CSV files written to: %s\n', resultsDir);
    fprintf('  - summary_all_runs.csv\n');
    fprintf('  - summary_signal_method.csv\n');
    fprintf('  - summary_method_overall.csv\n');
    fprintf('  - summary_signal_SNR_method.csv\n');
    fprintf('  - summary_signal_Level_method.csv\n');
    
    %% 7) SAŽETNI GRAFOVI (Graf D i Graf E)
    
    % Kreiraj posebne mape za sažetne figure
    summaryFigDir = fullfile(resultsDir,'summary_fig');
    summaryPngDir = fullfile(resultsDir,'summary_png');
    if ~exist(summaryFigDir,'dir'), mkdir(summaryFigDir); end
    if ~exist(summaryPngDir,'dir'), mkdir(summaryPngDir); end
    
    % Iz summary_signal_method tablice složimo matrice:
    %   - meanMat(sig, method)  = MeanBestDelta
    %   - countMat(sig, method) = GroupCount (broj pobjeda)
    
    G = summary_signal_method;
    sigNames  = unique(G.Signal,  'stable');
    methNames = unique(G.Method,  'stable');
    
    nSig  = numel(sigNames);
    nMeth = numel(methNames);
    
    meanMat  = nan(nSig, nMeth);
    countMat = zeros(nSig, nMeth);
    
    for i = 1:nSig
        for j = 1:nMeth
            idx = strcmp(G.Signal, sigNames{i}) & strcmp(G.Method, methNames{j});
            if any(idx)
                meanMat(i,j)  = G.MeanBestDelta(idx);
                countMat(i,j) = G.GroupCount(idx);
            end
        end
    end
    
    % Isključi prikaz prozora (kao i u main_wavelet)
    oldVisState = get(0,'DefaultFigureVisible');
    set(0,'DefaultFigureVisible','off');
    
    % --- Graf D: srednji najbolji ΔSNR po signalu i metodi (čitljivije) ---
    figD = figure('Name','Mean best \Delta SNR po signalu i metodi','Color','w');
    figD.Position(3) = 1100;   % širina u px (podesi)
    figD.Position(4) = 550;    % visina u px (podesi)
    
    ax = axes(figD);
    
    bar(ax, meanMat, 'grouped');
    ax.XTick = 1:nSig;
    ax.XTickLabel = sigNames;
    ax.XTickLabelRotation = 30;     % ili 45 ako su duga imena
    ax.TickLabelInterpreter = 'none';
    
    xlabel(ax, 'Signal');
    ylabel(ax, 'Srednji najbolji \Delta SNR [dB]');
    title(ax, 'Mean best \Delta SNR po signalu i metodi');
    
    grid(ax, 'on');
    ax.YGrid = 'on';
    ax.XGrid = 'off';               % X grid često samo stvara šum
    ax.GridAlpha = 0.25;
    ax.Layer = 'top';
    box(ax, 'on');
    
    % Jasne granice između grupa (signala)
    hold(ax, 'on');
    for i = 1:(nSig-1)
        xline(ax, i + 0.5, '-', 'Color', [0.7 0.7 0.7], 'LineWidth', 1);
    end
    hold(ax, 'off');
    
    legend(ax, methNames, 'Location','eastoutside');
    
    saveas(figD, fullfile(summaryPngDir, 'mean_best_delta_per_signal_method.png'));
    saveas(figD, fullfile(summaryFigDir, 'mean_best_delta_per_signal_method.fig'));
    close(figD);
    
    % --- Graf E: broj pobjeda (koliko puta je metoda bila BestMethod) - čitljivije ---
    figE = figure('Name','Broj pobjeda po signalu i metodi','Color','w');
    figE.Position(3) = 1100;   % širina u px
    figE.Position(4) = 550;    % visina u px
    
    ax = axes(figE);
    
    bar(ax, countMat, 'grouped');
    ax.XTick = 1:nSig;
    ax.XTickLabel = sigNames;
    ax.XTickLabelRotation = 30;        % ili 45 ako su duga imena
    ax.TickLabelInterpreter = 'none';
    
    xlabel(ax, 'Signal');
    ylabel(ax, 'Broj pobjeda (BestMethod)');
    title(ax, 'Broj pobjeda (BestMethod) po signalu i metodi');
    
    grid(ax, 'on');
    ax.YGrid = 'on';
    ax.XGrid = 'off';
    ax.GridAlpha = 0.25;
    ax.Layer = 'top';
    box(ax, 'on');
    
    % Jasne granice između grupa (signala)
    hold(ax, 'on');
    for i = 1:(nSig-1)
        xline(ax, i + 0.5, '-', 'Color', [0.7 0.7 0.7], 'LineWidth', 1);
    end
    hold(ax, 'off');
    
    legend(ax, methNames, 'Location','eastoutside');
    
    saveas(figE, fullfile(summaryPngDir, 'wins_per_signal_method.png'));
    saveas(figE, fullfile(summaryFigDir, 'wins_per_signal_method.fig'));
    close(figE);

    %% 7.X) GRAPH F: Mean ΔSNR per signal & method (ALL RUNS, not only winners)
% Requires: summary_signal_method_allruns table with columns:
%   Signal, Method, MeanDeltaAllRuns (and optionally StdDeltaAllRuns)

G_all = summary_signal_method_allruns;

% Keep stable ordering (as they appear)
sigNames_all  = unique(G_all.Signal, 'stable');
methNames_all = unique(G_all.Method, 'stable');

nSig_all  = numel(sigNames_all);
nMeth_all = numel(methNames_all);

% Build matrix meanMatAll(sig, method)
meanMatAll = nan(nSig_all, nMeth_all);

for i = 1:nSig_all
    for j = 1:nMeth_all
        idx = strcmp(G_all.Signal, sigNames_all{i}) & strcmp(G_all.Method, methNames_all{j});
        if any(idx)
            meanMatAll(i,j) = G_all.MeanDeltaAllRuns(idx);
        end
    end
end

    % Plot (readable grouped bars + clear group separators)
    figF = figure('Name','Mean \Delta SNR (ALL RUNS) po signalu i metodi','Color','w', 'Visible','off');
    figF.Position(3) = 1200;  % width px
    figF.Position(4) = 600;   % height px
    
    axF = axes(figF);
    b = bar(axF, meanMatAll, 'grouped'); %#ok<NASGU>
    
    axF.XTick = 1:nSig_all;
    axF.XTickLabel = sigNames_all;
    axF.XTickLabelRotation = 30;           % increase to 45 if needed
    axF.TickLabelInterpreter = 'none';
    
    xlabel(axF, 'Signal');
    ylabel(axF, 'Srednji \Delta SNR [dB] (ALL RUNS)');
    title(axF, 'Mean \Delta SNR po signalu i metodi (računato preko svih run-ova)');
    
    grid(axF, 'on');
    axF.YGrid = 'on';
    axF.XGrid = 'off';
    axF.GridAlpha = 0.25;
    axF.Layer = 'top';
    box(axF, 'on');
    
    % Reference line at 0 dB improvement
    yline(axF, 0, '-', 'Color', [0.3 0.3 0.3], 'LineWidth', 1);
    
    % Clear separators between signals (groups)
    hold(axF, 'on');
    for i = 1:(nSig_all-1)
        xline(axF, i + 0.5, '-', 'Color', [0.7 0.7 0.7], 'LineWidth', 1);
    end
    hold(axF, 'off');
    
    legend(axF, methNames_all, 'Location','eastoutside');
    
    saveas(figF, fullfile(summaryPngDir, 'mean_delta_allruns_per_signal_method.png'));
    saveas(figF, fullfile(summaryFigDir, 'mean_delta_allruns_per_signal_method.fig'));
    close(figF);
    
    
    % Vrati staro stanje vidljivosti
    set(0,'DefaultFigureVisible',oldVisState);
    
    fprintf('Sažetni grafovi spremljeni u:\n');
    fprintf('  PNG: %s\n', summaryPngDir);
    fprintf('  FIG: %s\n', summaryFigDir);

end