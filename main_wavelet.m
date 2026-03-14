function summary = main_wavelet(audioFile, target_SNR_dB, bw_fc_rel, bw_ord, level_prctile, waveletList, outDir)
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

% Plot cijelog čistog signala (vizualna kontrola)
% figClean = figure('Name','Čisti signal (cijeli)','Color','w');
% plot(t, s, 'b', 'LineWidth', 1);
% grid on;
% xlabel('Vrijeme [s]');
% ylabel('Amplituda (normalizirano)');
% title('Čisti signal (cijeli)');
% xlim([t(1) t(end)]);

% saveas(figClean, fullfile(pngDir, '00_clean_full.png'));
% saveas(figClean, fullfile(figDir, '00_clean_full.fig'));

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
    wavelet_denoising(N, x_noisy, s, waveletList, level_prctile, snr_in_dB);

% SWT denoising
[x_denoised_swt, resultsSWT, levelSWT, maxLev_global_SWT] = ...
    wavelet_denoising_swt(N, x_noisy, s, waveletList, level_prctile, snr_in_dB);

%% 5) ODABIR "NAJBOLJIH" METODA (po ΔSNR)
delta_vals_dwt = [resultsDWT.snr_delta];
delta_vals_swt = [resultsSWT.snr_delta];

% Najbolji DWT wavelet
[~, bestIdxWaveDWT] = max(delta_vals_dwt);
bestWaveletDWT    = waveletList{bestIdxWaveDWT};
bestWaveletSignal = x_denoised_dwt(:, bestIdxWaveDWT);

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

% Analiza greške (ostatka) za Butterworth i najbolju metodu
r_butter = x_filt            - s;  % greška nakon Butter-a
r_best   = bestWaveAllSignal - s;  % greška nakon najbolje metode

E_butter    = sum(r_butter.^2);
E_best      = sum(r_best.^2);
snr_best_dB = snr_db(s, bestOverallSignal);

fprintf('Energija greške (Butter) = %.4f\n', E_butter);
fprintf('Energija greške (best)   = %.4f\n', E_best);
fprintf('SNR_out (best method)    = %.2f dB\n', snr_best_dB);

% --- VAŽNO: komentiraj/ukloni sve one zasebne figure koje si radio ranije:
% figClean za čisti, šumni, butter i wavelet (00_clean_full.png, 01_clean_full.png, ...)
% Jer sada radimo JEDNU sliku s 4 subplota.

%% 6) JEDNA SLIKA: 4 SUBPLOTA + info box dolje (bez prekrivanja)

figOverview = figure('Name','Pregled: čisti / šumni / Butter / best wavelet', ...
                     'Color','w', 'Visible','off');

% Povećaj visinu figure (pikseli) da ima mjesta dolje
pos = figOverview.Position;
figOverview.Position = [pos(1) pos(2) pos(3) 900];  % npr. 900 px visina (podesi po želji)

% Layout: ostavi malo više prostora dolje
tl = tiledlayout(figOverview, 4, 1, 'TileSpacing','compact', 'Padding','compact');

% Ručno "stisni" layout prema gore da ostane donja margina za annotation
tl.OuterPosition = [0.05 0.18 0.92 0.80];  % [left bottom width height] (bottom veći => više mjesta dolje)

lwClean = 1.2;
lwOther = 1.0;

colClean  = [0 0 0];
colNoisy  = [0.85 0.20 0.20];
colButter = [0.20 0.30 0.95];
colWav    = [0.10 0.65 0.25];

% ako koristiš 4-komponentnu boju (alpha) za clean u overlay subplotovima:
colCleanAlpha = [0 0 0 0.10];

% --- 1) ČISTI ---
ax1 = nexttile(tl, 1);
plot(ax1, t, s, 'Color', colClean, 'LineWidth', lwClean);
grid(ax1,'on'); title(ax1,'Čisti signal'); ylabel(ax1,'A');

% --- 2) ŠUMNI + ČISTI ---
ax2 = nexttile(tl, 2);
plot(ax2, t, x_noisy, 'Color', colNoisy, 'LineWidth', lwOther); hold(ax2,'on');
plot(ax2, t, s,       'Color', colCleanAlpha, 'LineWidth', lwClean);
grid(ax2,'on'); title(ax2,'Šumni signal + čisti (overlay)'); ylabel(ax2,'A');
legend(ax2, {'Šumni','Čisti'}, 'Location','best');

% --- 3) BUTTER + ČISTI ---
ax3 = nexttile(tl, 3);
plot(ax3, t, x_filt, 'Color', colButter, 'LineWidth', lwOther); hold(ax3,'on');
plot(ax3, t, s,      'Color', colCleanAlpha,  'LineWidth', lwClean);
grid(ax3,'on'); title(ax3,'Butterworth filtrirani + čisti (overlay)'); ylabel(ax3,'A');
legend(ax3, {'Butter','Čisti'}, 'Location','best');

% --- 4) WAVELET + ČISTI ---
ax4 = nexttile(tl, 4);
plot(ax4, t, bestWaveAllSignal, 'Color', colWav, 'LineWidth', lwOther); hold(ax4,'on');
plot(ax4, t, s,                 'Color', colCleanAlpha, 'LineWidth', lwClean);
grid(ax4,'on');
title(ax4, sprintf('Najbolji wavelet: %s (%s) + čisti (overlay)', bestWaveName, bestWaveType));
xlabel(ax4,'Vrijeme [s]'); ylabel(ax4,'A');
legend(ax4, {'Best wavelet','Čisti'}, 'Location','best');

% --- Annotation dolje (u slobodnom prostoru) ---
fc_Hz = bw_fc_rel * (fs/2);
infoTxt = sprintf([ ...
    'Parametri run-a:\n' ...
    '  Target SNR = %.0f dB\n' ...
    '  Butter: fc_{rel} = %.3f  =>  fc = %.1f Hz,  red = %d\n' ...
    '  Wavelet: level_{prctile} = %.2f\n' ...
    '          DWT: level = %d (max = %d)\n' ...
    '          SWT: level = %d (max = %d)\n' ...
    '  fs = %d Hz,  N = %d uzoraka' ], ...
    target_SNR_dB, bw_fc_rel, fc_Hz, bw_ord, ...
    level_prctile, levelDWT, maxLev_global_DWT, levelSWT, maxLev_global_SWT, ...
    fs, N);

annotation(figOverview, 'textbox', [0.05 0.02 0.92 0.14], ...
    'String', infoTxt, ...
    'FitBoxToText', 'off', ...
    'BackgroundColor', 'white', ...
    'EdgeColor', [0.6 0.6 0.6], ...
    'FontName', 'Consolas', ...
    'FontSize', 10);

% Spremanje
outPng = fullfile(pngDir, '00_overview_4subplots.png');
outFig = fullfile(figDir, '00_overview_4subplots.fig');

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

%% 6.2 FIGURE 2
%% Segment za prikaz (da ne upadne u tišinu)
% t_win = 0.10;                         % sekundi
% N_win = min(round(t_win*fs), N);
% thr   = 0.01;
% 
% i0 = find(abs(s) > thr, 1, 'first');
% if isempty(i0)
%     [~, i0] = max(abs(s));
%     i0 = max(1, i0 - floor(N_win/2));
% end
% 
% i1  = min(N, i0 + N_win - 1);
% idx = i0:i1;
% 
% tt = (0:numel(idx)-1)/fs;            % vrijeme segmenta od 0
% 
% fig2 = figure('Name','Denoised signal za različite wavelete (DWT, segment)', ...
%               'Color','w', 'Visible','off');
% 
% subplot(3,1,1);
% plot(tt, s(idx), 'k'); title('Čisti signal (segment)'); ylabel('A'); grid on;
% 
% subplot(3,1,2);
% plot(tt, x_noisy(idx), 'r'); title('Šumni signal (segment)'); ylabel('A'); grid on;
% 
% subplot(3,1,3); hold on;
% cols = lines(numWav);
% plot(tt, s(idx), 'Color', 'b', 'DisplayName', 'Čisti');
% for k = 1:numWav
%     plot(tt, x_denoised_dwt(idx,k), 'Color', cols(k,:), 'DisplayName', waveletList{k});
%     plot(tt, x_denoised_swt(idx,k), 'Color', cols(k,:), 'DisplayName', waveletList{k});
% end
% title('Wavelet denoising DWT (različiti waveleti) - segment');
% xlabel('t [s]'); ylabel('A');
% legend('Location','best'); grid on;
% 
% saveas(fig2, fullfile(pngDir, '02_wavelet_denoised.png'));
% saveas(fig2, fullfile(figDir, '02_wavelet_denoised.fig'));
% close(fig2);

%% Build annotation text once (reuse in Fig3, Fig4a, Fig4b)
fc_Hz = bw_fc_rel * (fs/2);
infoTxt = sprintf([ ...
    'Parametri run-a:\n' ...
    '  Target SNR = %.0f dB\n' ...
    '  Butter: fc_{rel} = %.3f  =>  fc = %.1f Hz,  red = %d\n' ...
    '  Wavelet: level_{prctile} = %.2f\n' ...
    '          DWT: level = %d (max = %d)\n' ...
    '          SWT: level = %d (max = %d)\n' ...
    '  fs = %d Hz,  N = %d uzoraka' ], ...
    target_SNR_dB, bw_fc_rel, fc_Hz, bw_ord, ...
    level_prctile, levelDWT, maxLev_global_DWT, levelSWT, maxLev_global_SWT, ...
    fs, N);

% Common placement for annotation (bottom area)
annPos = [0.05 0.02 0.92 0.2];

%% 6.3 FIGURE 3 (ΔSNR bar) + annotation
fig3 = figure('Name','Poboljšanje SNR-a: Butter vs DWT i SWT waveleti', ...
              'Color','w', 'Visible','off');

% Make room at the bottom for the annotation box
fig3.Position(4) = 700; % increase height
ax3 = axes(fig3);
ax3.Position = [0.08 0.3 0.88 0.65]; % [left bottom width height] leave bottom margin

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

%% 6.4 FIGURE 4a/4b - Spectra of signals: clean vs Butter vs best wavelet

% FFTs
Xc = fft(s);
Xb = fft(x_filt);
Xw = fft(bestWaveAllSignal);

% Single-sided amplitude spectrum (normalized by N)
Nfft = N;
K = 1:(floor(Nfft/2)+1);
f = (K-1) * (fs/Nfft);

Ac = abs(Xc)/Nfft;
Ab = abs(Xb)/Nfft;
Aw = abs(Xw)/Nfft;

Ac1 = Ac(K); Ab1 = Ab(K); Aw1 = Aw(K);

% Double all bins except DC and (if exists) Nyquist
if Nfft > 1
    Ac1(2:end-1) = 2*Ac1(2:end-1);
    Ab1(2:end-1) = 2*Ab1(2:end-1);
    Aw1(2:end-1) = 2*Aw1(2:end-1);
end

%% Spectra prep (single-sided amplitude): clean, noisy, butter, best wavelet
Xc = fft(s);
Xn = fft(x_noisy);
Xb = fft(x_filt);
Xw = fft(bestWaveAllSignal);

Nfft = N;
K = 1:(floor(Nfft/2)+1);
f = (K-1) * (fs/Nfft);
fmax = 5000;

Ac = abs(Xc)/Nfft;
An = abs(Xn)/Nfft;
Ab = abs(Xb)/Nfft;
Aw = abs(Xw)/Nfft;

Ac1 = Ac(K);  An1 = An(K);  Ab1 = Ab(K);  Aw1 = Aw(K);

% Double all bins except DC and Nyquist (single-sided correction)
if Nfft > 1
    Ac1(2:end-1) = 2*Ac1(2:end-1);
    An1(2:end-1) = 2*An1(2:end-1);
    Ab1(2:end-1) = 2*Ab1(2:end-1);
    Aw1(2:end-1) = 2*Aw1(2:end-1);
end

%% Spectra (linear) - 4 subplots: clean / noisy / butter / wavelet

% --- FFT -> single-sided amplitude spectrum ---
Nfft = N;
K = 1:(floor(Nfft/2)+1);
f = (K-1) * (fs/Nfft);

Xc = fft(s);
Xn = fft(x_noisy);
Xb = fft(x_filt);
Xw = fft(bestWaveAllSignal);

Ac = abs(Xc)/Nfft;  Ac1 = Ac(K);
An = abs(Xn)/Nfft;  An1 = An(K);
Ab = abs(Xb)/Nfft;  Ab1 = Ab(K);
Aw = abs(Xw)/Nfft;  Aw1 = Aw(K);

% Single-sided correction (double except DC and Nyquist)
if Nfft > 1
    Ac1(2:end-1) = 2*Ac1(2:end-1);
    An1(2:end-1) = 2*An1(2:end-1);
    Ab1(2:end-1) = 2*Ab1(2:end-1);
    Aw1(2:end-1) = 2*Aw1(2:end-1);
end

% Optional frequency limit for readability
fmax = min(5000, fs/2);

%% --- Figure with 4 subplots ---
figSpec4 = figure('Name','Spektar (linear): čisti / šumni / Butter / wavelet', ...
                  'Color','w', 'Visible','off');

% Make room at the bottom for the annotation box (same idea as Fig3)
figSpec4.Position(4) = 750;  % a bit taller to fit annotation nicely

tl = tiledlayout(figSpec4, 4, 1, 'TileSpacing','compact', 'Padding','compact');

% Push tiled layout up to leave space for annotation at the bottom
% (adjust bottom/height if you change annPos height)
tl.OuterPosition = [0.05 0.25 0.92 0.75]; % [left bottom width height]

% 1) Clean
ax1 = nexttile(tl,1);
plot(ax1, f, Ac1, 'Color', [0 0 0], 'LineWidth', 1.0);
grid(ax1,'on');
title(ax1,'Čisti signal - spektar (linear)');
ylabel(ax1,'Amplituda');
xlim(ax1,[0 fmax]);

% 2) Noisy
ax2 = nexttile(tl,2);
plot(ax2, f, An1, 'Color', [0.85 0.20 0.20], 'LineWidth', 1.0);
grid(ax2,'on');
title(ax2,'Šumni signal - spektar (linear)');
ylabel(ax2,'Amplituda');
xlim(ax2,[0 fmax]);

% 3) Butter
ax3 = nexttile(tl,3);
plot(ax3, f, Ab1, 'Color', [0.20 0.30 0.95], 'LineWidth', 1.0);
grid(ax3,'on');
title(ax3,'Butterworth izlaz - spektar (linear)');
ylabel(ax3,'Amplituda');
xlim(ax3,[0 fmax]);

% 4) Best wavelet
ax4 = nexttile(tl,4);
plot(ax4, f, Aw1, 'Color', [0.10 0.65 0.25], 'LineWidth', 1.0);
grid(ax4,'on');
title(ax4, sprintf('Best wavelet (%s) - spektar (linear)', bestWaveAllLabel));
xlabel(ax4,'f [Hz]');
ylabel(ax4,'Amplituda');
xlim(ax4,[0 fmax]);

% --- Add the same annotation box (uses annPos + infoTxt you already built) ---
annotation(figSpec4, 'textbox', annPos, ...
    'String', infoTxt, ...
    'FitBoxToText', 'off', ...
    'BackgroundColor', 'white', ...
    'EdgeColor', [0.6 0.6 0.6], ...
    'FontName', 'Consolas', ...
    'FontSize', 10);

% Save
saveas(figSpec4, fullfile(pngDir, '04c_signal_spectrum_linear_4subplots.png'));
saveas(figSpec4, fullfile(figDir, '04c_signal_spectrum_linear_4subplots.fig'));
close(figSpec4);


%% 7) SPREMI AUDIO NAJBOLJE METODE
%% 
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
summary.bestWaveletLabel     = bestWaveAllLabel;
summary.bestWaveletName      = bestWaveName;
summary.bestWaveletType      = bestWaveType;
summary.bestDeltaWaveOnly    = bestDeltaWaveOnly;

summary.snr_best_dB          = snr_best_dB;
summary.E_butter             = E_butter;
summary.E_best               = E_best;

summary.outDir               = outDir;
summary.outAudioFile         = outAudioFile;

summary.allMethodLabels = all_labels;   % 1 x M cell array (Butter, db4_DWT, ..., coif5_SWT)
summary.allMethodDelta  = all_delta;    % 1 x M numeric array (ΔSNR for each method)

% Spremi summary
save(fullfile(outDir,'summary.mat'), 'summary');

end
