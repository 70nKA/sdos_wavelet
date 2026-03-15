function summary = main_wavelet(audioFile, target_SNR_dB, bw_fc_rel, bw_ord, ...
                                level_prctile, waveletList, outDir, useLevelDependent)
% MAIN_WAVELET  Usporedba Butterworth filtra i valićnog denoisinga (DWT + SWT)
% za jedan signal i jedan skup parametara. Sprema grafove + audio u outDir
% i vraća sažetak (summary).
%
% Ulazi:
%   audioFile      - puna putanja do datoteke sa signalom (wav/mat)
%   target_SNR_dB  - ciljani ulazni SNR u dB (za dodavanje šuma)
%   bw_fc_rel      - granična frekvencija Butterworth filtra (relativno na Nyquist, 0..1)
%   bw_ord         - red Butterworth filtra
%   level_prctile  - udio maksimalne razine valićne dekompozicije (0..1]
%   waveletList    - ćelijsko polje naziva valićnih baza {'db4',...}
%   outDir         - osnovni izlazni direktorij za ovo izvođenje
%
% Izlaz:
%   summary        - struktura s metrikama i postavkama

%% --- ZADANE VRIJEDNOSTI AKO ARGUMENTI NEDOSTAJU -------------------------
if nargin < 2 || isempty(target_SNR_dB), target_SNR_dB = 20; end
if nargin < 3 || isempty(bw_fc_rel),     bw_fc_rel     = 0.3; end
if nargin < 4 || isempty(bw_ord),        bw_ord        = 6;   end
if nargin < 5 || isempty(level_prctile), level_prctile = 0.7; end
if nargin < 8 || isempty(useLevelDependent), useLevelDependent = 0; end   % 0 = jedan T, 1 = level-dependent
useLevelDependent = logical(useLevelDependent);

% Ako lista valića nije zadana (ili je prazna), koristi unaprijed definiranu
if nargin < 6 || isempty(waveletList)
    waveletList = {'db4', 'db8', 'sym4', 'sym8', 'coif5'};
end

% Ako izlazni direktorij nije zadan, postavi zadani:
%   ./results/<imeAudioDatoteke>_default
if nargin < 7 || isempty(outDir)
    [~, f, ~] = fileparts(audioFile);                  % ime datoteke bez ekstenzije
    baseDir   = fileparts(mfilename('fullpath'));      % direktorij gdje je ova .m datoteka
    outDir    = fullfile(baseDir, 'results', [f '_default']);
end

numWav = numel(waveletList);

%% --- PUTANJE I DIREKTORIJI ZA REZULTATE ---------------------------------
figDir = fullfile(outDir, 'fig');   % MATLAB figure (.fig)
pngDir = fullfile(outDir, 'png');   % slike (.png)
audDir = fullfile(outDir, 'aud');   % audio (.wav)

if ~exist(outDir, 'dir'), mkdir(outDir); end
if ~exist(figDir, 'dir'), mkdir(figDir); end
if ~exist(pngDir, 'dir'), mkdir(pngDir); end
if ~exist(audDir, 'dir'), mkdir(audDir); end

%% 1) UČITAJ ČISTI SIGNAL
[s, fs, N, t] = signal_getParams(audioFile);
fprintf('Učitan signal: %s (fs = %d Hz)\n', audioFile, fs);

%% 2) DODAJ ŠUM
[x_noisy, snr_in_dB] = signal_addWNosie(s, target_SNR_dB);
fprintf('Stvarni ulazni SNR = %.2f dB\n', snr_in_dB);

% Spremi šumni signal kao audio samo ako je ulaz bio .wav
[~, inName, inExt] = fileparts(audioFile);
if strcmpi(inExt, '.wav')
    noisyFile = fullfile(audDir, sprintf('noise_%s_SNR%ddB.wav', inName, round(target_SNR_dB)));

    % Normalizacija na [-1,1] radi sigurnog zapisivanja u WAV
    maxAbsNoisy = max(abs(x_noisy));
    if maxAbsNoisy < eps
        x_noisy_out = x_noisy;
    else
        x_noisy_out = x_noisy / maxAbsNoisy;
    end

    audiowrite(noisyFile, x_noisy_out, fs);
    fprintf('Šumni audio spremljen u: %s\n', noisyFile);
end

%% 3) BUTTERWORTH FILTER
[x_filt, snr_filt_dB, delta_filt_dB] = filter_BW(fs, bw_fc_rel, bw_ord, x_noisy, s, snr_in_dB);
fprintf('\n=== Butterworth LPF ===\n');
fprintf('SNR_out (Butter) = %.2f dB\n', snr_filt_dB);
fprintf('Delta SNR        = %.2f dB\n', delta_filt_dB);

%% 4) WAVELET DENOISING (DWT + SWT)

% DWT denoising
[x_denoised_dwt, resultsDWT, levelDWT, maxLev_global_DWT] = ...
    wavelet_denoising(N, x_noisy, s, waveletList, level_prctile, snr_in_dB, useLevelDependent);

% SWT denoising
[x_denoised_swt, resultsSWT, levelSWT, maxLev_global_SWT] = ...
    wavelet_denoising_swt(N, x_noisy, s, waveletList, level_prctile, snr_in_dB, useLevelDependent);

%% 5) ODABIR "NAJBOLJIH" METODA (po ΔSNR)

delta_vals_dwt = [resultsDWT.snr_delta];
delta_vals_swt = [resultsSWT.snr_delta];

% Najbolji DWT wavelet
[bestDeltaDWT, bestIdxWaveDWT] = max(delta_vals_dwt);
bestWaveletDWT       = waveletList{bestIdxWaveDWT};
bestWaveletSignalDWT = x_denoised_dwt(:, bestIdxWaveDWT);

% Najbolji SWT wavelet
[bestDeltaSWT, bestIdxWaveSWT] = max(delta_vals_swt);
bestWaveletSWT        = waveletList{bestIdxWaveSWT};
bestWaveletSignalSWT  = x_denoised_swt(:, bestIdxWaveSWT);

% Najbolji wavelet općenito (DWT ili SWT) - bez Butter-a
wave_deltas  = [delta_vals_dwt, delta_vals_swt];
labels_dwt   = strcat(waveletList, '_DWT');
labels_swt   = strcat(waveletList, '_SWT');
wave_labels  = [labels_dwt, labels_swt];
wave_signals = [x_denoised_dwt, x_denoised_swt];

[bestDeltaWaveOnly, bestWaveAllIdx] = max(wave_deltas);
bestWaveAllLabel  = wave_labels{bestWaveAllIdx};       % npr. 'coif5_DWT'
bestWaveAllSignal = wave_signals(:, bestWaveAllIdx);

% Razdvoji ime waveleta i tip (DWT/SWT) za naslov
parts = strsplit(bestWaveAllLabel, '_');
bestWaveName = parts{1};
bestWaveType = parts{2};

% Svi ΔSNR-i i svi izlazni signali (Butter + svi DWT + svi SWT)
all_delta   = [delta_filt_dB, delta_vals_dwt, delta_vals_swt];
all_labels  = [{'Butter'}, labels_dwt, labels_swt];
all_signals = [x_filt, x_denoised_dwt, x_denoised_swt];

[bestDeltaOverall, bestIdxOverall] = max(all_delta);
bestMethod        = all_labels{bestIdxOverall};
bestOverallSignal = all_signals(:, bestIdxOverall);

fprintf('\nNajbolja metoda prema ΔSNR je: %s (ΔSNR = %.2f dB)\n', bestMethod, bestDeltaOverall);
fprintf('Najbolji DWT wavelet: %s (ΔSNR = %.2f dB)\n', bestWaveletDWT, bestDeltaDWT);
fprintf('Najbolji SWT wavelet: %s (ΔSNR = %.2f dB)\n', bestWaveletSWT, bestDeltaSWT);

% Analiza greške (ostatka) za Butterworth i najbolju metodu
r_butter = x_filt            - s;  % greška nakon Butter-a
r_best   = bestWaveAllSignal - s;  % greška nakon najbolje metode

E_butter    = sum(r_butter.^2);
E_best      = sum(r_best.^2);
snr_best_dB = snr_db(s, bestOverallSignal);

fprintf('Energija greške (Butter) = %.4f\n', E_butter);
fprintf('Energija greške (best)   = %.4f\n', E_best);
fprintf('SNR_out (best method)    = %.2f dB\n', snr_best_dB);

%% 6) JEDNA SLIKA: 5 SUBPLOTA + info box dolje (čisti / šumni / Butter / best DWT / best SWT)

figOverview = figure('Name','Pregled: čisti / šumni / Butter / best DWT / best SWT', ...
                     'Color','w', 'Visible','off');

% Povećaj visinu figure (pikseli) da ima mjesta dolje
pos = figOverview.Position;
figOverview.Position = [pos(1) pos(2) pos(3) 1100];

% Layout: 5 redaka, ostavi prostor dolje za annotation
tl = tiledlayout(figOverview, 5, 1, 'TileSpacing','compact', 'Padding','compact');
tl.OuterPosition = [0.05 0.18 0.92 0.80];

lwClean = 1.2;
lwOther = 1.0;

colClean  = [0 0 0];
colNoisy  = [0.85 0.20 0.20];
colButter = [0.20 0.30 0.95];
colDWT    = [0.10 0.65 0.25];
colSWT    = [0.60 0.30 0.10];

colCleanAlpha = [0 0 0 0.10];

% 1) ČISTI
ax1 = nexttile(tl, 1);
plot(ax1, t, s, 'Color', colClean, 'LineWidth', lwClean);
grid(ax1,'on'); title(ax1,'Čisti signal'); ylabel(ax1,'A');

% 2) ŠUMNI + ČISTI
ax2 = nexttile(tl, 2);
plot(ax2, t, x_noisy, 'Color', colNoisy, 'LineWidth', lwOther); hold(ax2,'on');
plot(ax2, t, s,       'Color', colCleanAlpha, 'LineWidth', lwClean);
grid(ax2,'on'); title(ax2,'Šumni signal + čisti (overlay)'); ylabel(ax2,'A');
legend(ax2, {'Šumni','Čisti'}, 'Location','best');

% 3) BUTTER + ČISTI
ax3 = nexttile(tl, 3);
plot(ax3, t, x_filt, 'Color', colButter, 'LineWidth', lwOther); hold(ax3,'on');
plot(ax3, t, s,      'Color', colCleanAlpha,  'LineWidth', lwClean);
grid(ax3,'on'); title(ax3,'Butterworth filtrirani + čisti (overlay)'); ylabel(ax3,'A');
legend(ax3, {'Butter','Čisti'}, 'Location','best');

% 4) Najbolji DWT + ČISTI
ax4 = nexttile(tl, 4);
plot(ax4, t, bestWaveletSignalDWT, 'Color', colDWT, 'LineWidth', lwOther); hold(ax4,'on');
plot(ax4, t, s,                    'Color', colCleanAlpha, 'LineWidth', lwClean);
grid(ax4,'on');
title(ax4, sprintf('Najbolji DWT wavelet: %s + čisti (overlay)', bestWaveletDWT));
ylabel(ax4,'A');
legend(ax4, {'Best DWT','Čisti'}, 'Location','best');

% 5) Najbolji SWT + ČISTI
ax5 = nexttile(tl, 5);
plot(ax5, t, bestWaveletSignalSWT, 'Color', colSWT, 'LineWidth', lwOther); hold(ax5,'on');
plot(ax5, t, s,                    'Color', colCleanAlpha, 'LineWidth', lwClean);
grid(ax5,'on');
title(ax5, sprintf('Najbolji SWT wavelet: %s + čisti (overlay)', bestWaveletSWT));
xlabel(ax5,'Vrijeme [s]'); ylabel(ax5,'A');
legend(ax5, {'Best SWT','Čisti'}, 'Location','best');

% Annotation dolje
fc_Hz = bw_fc_rel * (fs/2);
infoTxt = sprintf([ ...
    'Parametri run-a:\n' ...
    '  Target SNR = %.0f dB\n' ...
    '  Butter: fc_{rel} = %.3f  =>  fc = %.1f Hz,  red = %d\n' ...
    '  Wavelet: level_{prctile} = %.2f  (level-dependent T = %d)\n' ...
    '          DWT: level = %d (max = %d), best = %s (ΔSNR = %.2f dB)\n' ...
    '          SWT: level = %d (max = %d), best = %s (ΔSNR = %.2f dB)\n' ...
    '  fs = %d Hz,  N = %d uzoraka' ], ...
    target_SNR_dB, bw_fc_rel, fc_Hz, bw_ord, ...
    level_prctile, useLevelDependent, ...
    levelDWT, maxLev_global_DWT, bestWaveletDWT, bestDeltaDWT, ...
    levelSWT, maxLev_global_SWT, bestWaveletSWT, bestDeltaSWT, ...
    fs, N);

annotation(figOverview, 'textbox', [0.05 0.02 0.92 0.14], ...
    'String', infoTxt, ...
    'FitBoxToText', 'off', ...
    'BackgroundColor', 'white', ...
    'EdgeColor', [0.6 0.6 0.6], ...
    'FontName', 'Consolas', ...
    'FontSize', 10);

outPng = fullfile(pngDir, '00_overview_5subplots.png');
outFig = fullfile(figDir, '00_overview_5subplots.fig');

try
    exportgraphics(figOverview, outPng, 'Resolution', 200);
catch
    saveas(figOverview, outPng);
end

try
    savefig(figOverview, outFig);
catch
    saveas(figOverview, outFig);
end

close(figOverview);

%% Build annotation text once (reuse in Fig3, Fig4)
fc_Hz = bw_fc_rel * (fs/2);
infoTxt = sprintf([ ...
    'Parametri run-a:\n' ...
    '  Target SNR = %.0f dB\n' ...
    '  Butter: fc_{rel} = %.3f  =>  fc = %.1f Hz,  red = %d\n' ...
    '  Wavelet: level_{prctile} = %.2f  (level-dependent T = %d)\n' ...
    '          DWT: level = %d (max = %d), best = %s (ΔSNR = %.2f dB)\n' ...
    '          SWT: level = %d (max = %d), best = %s (ΔSNR = %.2f dB)\n' ...
    '  fs = %d Hz,  N = %d uzoraka' ], ...
    target_SNR_dB, bw_fc_rel, fc_Hz, bw_ord, ...
    level_prctile, useLevelDependent, ...
    levelDWT, maxLev_global_DWT, bestWaveletDWT, bestDeltaDWT, ...
    levelSWT, maxLev_global_SWT, bestWaveletSWT, bestDeltaSWT, ...
    fs, N);

annPos = [0.05 0.02 0.92 0.2];

%% 6.3 FIGURE 3 (ΔSNR bar) + annotation
fig3 = figure('Name','Poboljšanje SNR-a: Butter vs DWT i SWT waveleti', ...
              'Color','w', 'Visible','off');

fig3.Position(4) = 700;
ax3 = axes(fig3);
ax3.Position = [0.08 0.3 0.88 0.65];

bar(ax3, all_delta);
set(ax3,'XTick',1:numel(all_labels),'XTickLabel',all_labels);
ylabel(ax3,'\Delta SNR [dB]');
title(ax3,'Poboljšanje SNR-a: klasični filter vs DWT i SWT waveleti');
grid(ax3,'on');

annotation(fig3, 'textbox', annPos, ...
    'String', infoTxt, ...
    'FitBoxToText', 'off', ...
    'BackgroundColor', 'white', ...
    'EdgeColor', [0.6 0.6 0.6], ...
    'FontName', 'Consolas', ...
    'FontSize', 10);

saveas(fig3, fullfile(pngDir, '03_snr_improvement.png'));
saveas(fig3, fullfile(figDir, '03_snr_improvement.fig'));
close(fig3);

%% 6.4 FIGURE 4 - Spektar signala: čisti / šumni / Butter / best DWT / best SWT

% FFTs
Nfft = N;
K = 1:(floor(Nfft/2)+1);
f = (K-1) * (fs/Nfft);
fmax = min(5000, fs/2);

Xc = fft(s);
Xn = fft(x_noisy);
Xb = fft(x_filt);
Xd = fft(bestWaveletSignalDWT);
Xs = fft(bestWaveletSignalSWT);

Ac = abs(Xc)/Nfft;  An = abs(Xn)/Nfft;
Ab = abs(Xb)/Nfft;  Ad = abs(Xd)/Nfft;
As = abs(Xs)/Nfft;

Ac1 = Ac(K);  An1 = An(K);
Ab1 = Ab(K);  Ad1 = Ad(K);  As1 = As(K);

if Nfft > 1
    Ac1(2:end-1) = 2*Ac1(2:end-1);
    An1(2:end-1) = 2*An1(2:end-1);
    Ab1(2:end-1) = 2*Ab1(2:end-1);
    Ad1(2:end-1) = 2*Ad1(2:end-1);
    As1(2:end-1) = 2*As1(2:end-1);
end

figSpec4 = figure('Name','Spektar (linear): čisti / šumni / Butter / best DWT / best SWT', ...
                  'Color','w', 'Visible','off');

figSpec4.Position(4) = 900;

tl2 = tiledlayout(figSpec4, 5, 1, 'TileSpacing','compact', 'Padding','compact');
tl2.OuterPosition = [0.05 0.25 0.92 0.75];

% 1) Clean
ax1s = nexttile(tl2,1);
plot(ax1s, f, Ac1, 'Color', [0 0 0], 'LineWidth', 1.0);
grid(ax1s,'on');
title(ax1s,'Čisti signal - spektar (linear)');
ylabel(ax1s,'Amplituda');
xlim(ax1s,[0 fmax]);

% 2) Noisy
ax2s = nexttile(tl2,2);
plot(ax2s, f, An1, 'Color', [0.85 0.20 0.20], 'LineWidth', 1.0);
grid(ax2s,'on');
title(ax2s,'Šumni signal - spektar (linear)');
ylabel(ax2s,'Amplituda');
xlim(ax2s,[0 fmax]);

% 3) Butter
ax3s = nexttile(tl2,3);
plot(ax3s, f, Ab1, 'Color', [0.20 0.30 0.95], 'LineWidth', 1.0);
grid(ax3s,'on');
title(ax3s,'Butterworth izlaz - spektar (linear)');
ylabel(ax3s,'Amplituda');
xlim(ax3s,[0 fmax]);

% 4) Best DWT
ax4s = nexttile(tl2,4);
plot(ax4s, f, Ad1, 'Color', [0.10 0.65 0.25], 'LineWidth', 1.0);
grid(ax4s,'on');
title(ax4s, sprintf('Best DWT (%s) - spektar (linear)', bestWaveletDWT));
ylabel(ax4s,'Amplituda');
xlim(ax4s,[0 fmax]);

% 5) Best SWT
ax5s = nexttile(tl2,5);
plot(ax5s, f, As1, 'Color', [0.60 0.30 0.10], 'LineWidth', 1.0);
grid(ax5s,'on');
title(ax5s, sprintf('Best SWT (%s) - spektar (linear)', bestWaveletSWT));
xlabel(ax5s,'f [Hz]');
ylabel(ax5s,'Amplituda');
xlim(ax5s,[0 fmax]);

annotation(figSpec4, 'textbox', annPos, ...
    'String', infoTxt, ...
    'FitBoxToText', 'off', ...
    'BackgroundColor', 'white', ...
    'EdgeColor', [0.6 0.6 0.6], ...
    'FontName', 'Consolas', ...
    'FontSize', 10);

saveas(figSpec4, fullfile(pngDir, '04c_signal_spectrum_linear_5subplots.png'));
saveas(figSpec4, fullfile(figDir, '04c_signal_spectrum_linear_5subplots.fig'));
close(figSpec4);

%% 7) SPREMI AUDIO NAJBOLJE METODE

outAudioFile = fullfile(audDir, sprintf('denoised_%s.wav', bestMethod));

maxAbs = max(abs(bestOverallSignal));
if maxAbs < eps
    y_out = bestOverallSignal; % sve nule (ili ekstremno mali signal)
else
    y_out = bestOverallSignal / maxAbs; % normalizacija na [-1,1]
end

audiowrite(outAudioFile, y_out, fs);
fprintf('Denoised audio (najbolja metoda: %s) spremljen u: %s\n', bestMethod, outAudioFile);

%% 8) SAŽETAK (SUMMARY)
[~, signalName, signalExt] = fileparts(audioFile);

summary = struct();
summary.audioFile            = audioFile;
summary.signalName           = signalName;
summary.signalExt            = signalExt;
summary.fs                   = fs;

summary.target_SNR_dB        = target_SNR_dB;
summary.snr_in_dB            = snr_in_dB;

summary.bw_fc_rel            = bw_fc_rel;
summary.bw_ord               = bw_ord;
summary.snr_filt_dB          = snr_filt_dB;
summary.delta_filt_dB        = delta_filt_dB;

summary.level_prctile        = level_prctile;
summary.waveletList          = waveletList;

summary.waveletResultsDWT    = resultsDWT;
summary.waveletResultsSWT    = resultsSWT;

summary.level_used_DWT       = levelDWT;
summary.level_used_SWT       = levelSWT;
summary.maxLev_global_DWT    = maxLev_global_DWT;
summary.maxLev_global_SWT    = maxLev_global_SWT;

summary.bestMethod           = bestMethod;
summary.bestDeltaOverall     = bestDeltaOverall;

summary.bestWaveletDWT       = bestWaveletDWT;
summary.bestWaveletSWT       = bestWaveletSWT;
summary.bestWaveletLabel     = bestWaveAllLabel;
summary.bestWaveletName      = bestWaveName;
summary.bestWaveletType      = bestWaveType;
summary.bestDeltaWaveOnly    = bestDeltaWaveOnly;
summary.bestDeltaDWT         = bestDeltaDWT;
summary.bestDeltaSWT         = bestDeltaSWT;

summary.level_prctile     = level_prctile;
summary.useLevelDependent = useLevelDependent;

summary.snr_best_dB          = snr_best_dB;
summary.E_butter             = E_butter;
summary.E_best               = E_best;

summary.outDir               = outDir;
summary.outAudioFile         = outAudioFile;

summary.allMethodLabels      = all_labels;   % 1 x M cell array (Butter, db4_DWT, ..., coif5_SWT)
summary.allMethodDelta       = all_delta;    % 1 x M numeric array (ΔSNR for each method)

% Spremi summary
save(fullfile(outDir,'summary.mat'), 'summary');

end