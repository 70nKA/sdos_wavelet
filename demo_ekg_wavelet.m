function demo_ekg_wavelet()
% DEMO_ECG_WAVELET
%   Ilustrativni demo: Butterworth vs DWT vs SWT denoising za jedan signal
%   koristeći iste funkcije i ISTI način računanja spektra kao main_wavelet.
%   Filtrira se ŠUMNI signal x_noisy, baš kao u main_waveletu.

    %% 0) Putanje i pomoćne funkcije
    baseDir    = fileparts(mfilename('fullpath'));
    signalsDir = fullfile(baseDir, 'signals');
    addpath(fullfile(baseDir,'fun'));      % isto kao u run_batch i main_wavelet

    %% 1) Odaberi signal i parametre (isti kao u onom run-u)
    audioFile        = fullfile(signalsDir,'ekg_01.wav');
    target_SNR_dB    = 0;        % kao u slici
    bw_fc_rel        = 0.1;      % fc_rel = 0.100
    bw_ord           = 4;        % red = 4
    level_prctile    = 0.4;      % level_prctile = 0.40
    useLevelDependent = 0;       % level-dependent T = 0
    waveletList      = {'db4','db8','sym4','sym8','coif5'};

    %% 2) Učitaj čisti signal (s) – isto kao main_wavelet
    [s, fs, N, t] = signal_getParams(audioFile); %#ok<NASGU>
    fprintf('Učitan signal: %s (fs = %d Hz, N = %d)\n', audioFile, fs, N);
    fprintf('Clean: min = %g, max = %g\n', min(s), max(s));

    %% 3) Dodaj šum -> x_noisy (ISTO kao main_wavelet)
    [x_noisy, snr_in_dB] = signal_addWNosie(s, target_SNR_dB);
    fprintf('Stvarni ulazni SNR = %.2f dB\n', snr_in_dB);

    %% 4) BUTTERWORTH – filtrira x_noisy (funkcija filter_BW to radi iznutra)
    [x_filt, snr_butt_dB, delta_butt_dB] = ...
        filter_BW(fs, bw_fc_rel, bw_ord, x_noisy, s, snr_in_dB);
    fprintf('Butterworth: SNR_out = %.2f dB, ΔSNR = %.2f dB\n', ...
            snr_butt_dB, delta_butt_dB);

    %% 5) DWT denoising – filtrira x_noisy (kao u main_wavelet)
    [x_denoised_dwt, resultsDWT, levelDWT, maxLev_global_DWT] = ...
        wavelet_denoising(N, x_noisy, s, waveletList, ...
                          level_prctile, snr_in_dB, useLevelDependent);

    delta_vals_dwt = [resultsDWT.snr_delta];
    [bestDeltaDWT, bestIdxWaveDWT] = max(delta_vals_dwt);
    bestWaveletDWT       = waveletList{bestIdxWaveDWT};
    bestWaveletSignalDWT = x_denoised_dwt(:, bestIdxWaveDWT);   % filtrirani x_noisy
    snr_dwt_dB           = resultsDWT(bestIdxWaveDWT).snr_out;
    fprintf('Best DWT: %s, SNR_out = %.2f dB, ΔSNR = %.2f dB\n', ...
            bestWaveletDWT, snr_dwt_dB, bestDeltaDWT);

    %% 6) SWT denoising – isto, filtrira x_noisy
    [x_denoised_swt, resultsSWT, levelSWT, maxLev_global_SWT] = ...
        wavelet_denoising_swt(N, x_noisy, s, waveletList, ...
                              level_prctile, snr_in_dB, useLevelDependent);

    delta_vals_swt = [resultsSWT.snr_delta];
    [bestDeltaSWT, bestIdxWaveSWT] = max(delta_vals_swt);
    bestWaveletSWT        = waveletList{bestIdxWaveSWT};
    bestWaveletSignalSWT  = x_denoised_swt(:, bestIdxWaveSWT);  % filtrirani x_noisy
    snr_swt_dB            = resultsSWT(bestIdxWaveSWT).snr_out;
    fprintf('Best SWT: %s, SNR_out = %.2f dB, ΔSNR = %.2f dB\n', ...
            bestWaveletSWT, snr_swt_dB, bestDeltaSWT);

    %% 7) SPEKTRI – ISTI KOD kao 6.4 u main_wavelet (čisti + šumni + filtrirani)
    Nfft = N;
    K    = 1:(floor(Nfft/2)+1);
    f    = (K-1) * (fs/Nfft);
    fmax = min(12000, fs/2);

    % važno: FFT se radi baš na s, x_noisy, x_filt, bestWaveletSignal*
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

    %% 8) 3x2 FIGURA – gornji red: koncepti, donji: spektar (čisti + filtrirani x_noisy)
    figure('Name','Butterworth vs DWT vs SWT – demo','Color','w', ...
           'Position',[100 100 1200 550]);

    % --- Gornji red -----------------------------------------------------
    subplot(2,3,1);
    [Hb,wb] = freqz(butter(bw_ord, bw_fc_rel,'low'), 1, 1024, fs);
    plot(wb, abs(Hb),'LineWidth',1.8,'Color',[0 0.45 0.74]);
    xlabel('frequency [Hz]'); ylabel('magnitude');
    title('Butterworth LPF');
    grid on; xlim([0 fs/2]);

    subplot(2,3,2);
    f_norm = linspace(0,1,400);
    hold on;
    for k = 1:5
        c  = (k-1)/4;
        bw = 0.25;
        g  = exp(-((f_norm-c).^2)/(2*bw^2));
        plot(f_norm*(fs/2), g, 'Color',[0 0.45 0.74], 'LineWidth',1.5);
    end
    hold off; grid on;
    xlabel('frequency [Hz]'); ylabel('magnitude');
    title(sprintf('Wavelet DWT (%s), level %d/%d', ...
          bestWaveletDWT, levelDWT, maxLev_global_DWT));
    xlim([0 fs/2]);

    subplot(2,3,3);
    hold on;
    colors = [0 0.45 0.74; 0.13 0.7 0.17; 0.85 0.33 0.1];
    for k = 1:6
        c  = (k-1)/5;
        bw = 0.25;
        g  = exp(-((f_norm-c).^2)/(2*bw^2));
        col = colors(1 + mod(k-1,size(colors,1)),:);
        plot(f_norm*(fs/2), g, 'Color',col,'LineWidth',1.5);
    end
    hold off; grid on;
    xlabel('frequency [Hz]'); ylabel('magnitude');
    title(sprintf('Wavelet SWT (%s), level %d/%d', ...
           bestWaveletSWT, levelSWT, maxLev_global_SWT));
    xlim([0 fs/2]);

    % --- Donji red: Spektar (čisti vs filtrirani x_noisy) ---------------
    % 1) Butterworth
    subplot(2,3,4);
    hold on;
    plot(f, Ac1, 'k', 'LineWidth',1.0);                 % čisti
    plot(f, Ab1, 'Color',[0.85 0 0], 'LineWidth',1.0);  % Butterworth(x_noisy)
    hold off;
    grid on;
    xlabel('frequency [Hz]'); ylabel('Amplituda');
    title(sprintf('Butterworth: ΔSNR = %.2f dB', delta_butt_dB));
    xlim([0 fmax]);

    % 2) Best DWT
    subplot(2,3,5);
    hold on;
    plot(f, Ac1, 'k', 'LineWidth',1.0);                 % čisti
    plot(f, Ad1, 'Color',[0.10 0.65 0.25], 'LineWidth',1.0);
    hold off;
    grid on;
    xlabel('frequency [Hz]'); ylabel('Amplituda');
    title(sprintf('Best DWT (%s): ΔSNR = %.2f dB', bestWaveletDWT, bestDeltaDWT));
    xlim([0 fmax]);

    % 3) Best SWT
    subplot(2,3,6);
    hold on;
    plot(f, Ac1, 'k', 'LineWidth',1.0);                 % čisti
    plot(f, As1, 'Color',[0.60 0.30 0.10], 'LineWidth',1.0);
    hold off;
    grid on;
    xlabel('frequency [Hz]'); ylabel('Amplituda');
    title(sprintf('Best SWT (%s): ΔSNR = %.2f dB', bestWaveletSWT, bestDeltaSWT));
    xlim([0 fmax]);

    sgtitle(sprintf('Butterworth vs DWT vs SWT – %s, target SNR = %d dB', ...
                    getFileShortName(audioFile), target_SNR_dB));
end

function name = getFileShortName(pathStr)
    [~,name,ext] = fileparts(pathStr);
    name = [name ext];
end