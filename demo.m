function demo_multitone_dwt()
% DEMO_MULTITONE_DWT
%   Multi-tone signal (500, 1000, 1500 Hz) + šum -> DWT denoising.
%   Prikazuje spektre: prije, poslije i spektar razlike (x_dwt - s).

    clear; close all; clc;

    %% 1) Parametri signala
    fs   = 24000;      % Hz
    T    = 2.0;        % trajanje u sekundama
    N    = round(T*fs);
    t    = (0:N-1)'/fs;

    freqs = [500 1000 1500];   % Hz
    amps  = [1.0 1.0 1.0];     % iste amplitude radi jednostavnosti

    % Čisti multi-tone signal
    s = zeros(N,1);
    for k = 1:numel(freqs)
        s = s + amps(k)*sin(2*pi*freqs(k)*t);
    end

    %% 2) Dodaj bijeli šum za ciljani SNR
    targetSNR_dB = 0;   % promijeni na 10, 20 dB ako želiš
    Ps   = mean(s.^2);
    Pn   = Ps / (10^(targetSNR_dB/10));
    rng(1);             % radi ponovljivosti
    x_noisy = s + sqrt(Pn)*randn(size(s));

    % Stvarni ulazni SNR
    snr_in_dB = 10*log10(mean(s.^2)/mean((x_noisy - s).^2));

    %% 3) Jednostavan DWT denoising (sym8, globalni Donoho prag)
    wname     = 'sym8';
    level_max = wmaxlev(N, wname);
    level     = min(5, level_max);

    [C,L] = wavedec(x_noisy, level, wname);

    % Procjena sigma iz D1
    D1    = detcoef(C,L,1);
    sigma = median(abs(D1))/0.6745;
    T     = sigma*sqrt(2*log(N));    % Donoho threshold

    C_thr = C;
    L_cfs = L(1:end-1);
    nBl   = numel(L_cfs);
    idx_s = zeros(nBl,1);
    idx_e = zeros(nBl,1);
    idx   = 0;
    for i = 1:nBl
        idx_s(i) = idx+1;
        idx_e(i) = idx+L_cfs(i);
        idx      = idx+L_cfs(i);
    end

    for j = 1:level
        kL = 2 + (level-j);     % D_j
        Dj = C(idx_s(kL):idx_e(kL));
        Dj_soft = wthresh(Dj,'s',T);
        C_thr(idx_s(kL):idx_e(kL)) = Dj_soft;
    end

    x_dwt = waverec(C_thr,L,wname);

    % SNR nakon DWT
    snr_dwt_dB = 10*log10(mean(s.^2)/mean((x_dwt - s).^2));

    %% 4) Spektri (jednostrani) + spektar razlike
    Nfft = N;
    K    = 1:(floor(Nfft/2)+1);
    f    = (K-1)*(fs/Nfft);
    fmax = 4000;   % da se fokusiraš na ove tonove

    Xs = fft(s);
    Xn = fft(x_noisy);
    Xd = fft(x_dwt);

    As = abs(Xs)/Nfft;
    An = abs(Xn)/Nfft;
    Ad = abs(Xd)/Nfft;

    As1 = As(K);
    An1 = An(K);
    Ad1 = Ad(K);

    if Nfft > 1
        As1(2:end-1) = 2*As1(2:end-1);
        An1(2:end-1) = 2*An1(2:end-1);
        Ad1(2:end-1) = 2*Ad1(2:end-1);
    end

    % Spektar razlike r = x_dwt - s
    r  = x_dwt - s;
    R  = fft(r);
    Ar = abs(R)/Nfft;
    Ar1 = Ar(K);
    if Nfft > 1
        Ar1(2:end-1) = 2*Ar1(2:end-1);
    end

    %% 5) Crtanje
    figure('Color','w','Position',[100 100 1200 600]);

    % 1) Čisti i šumni spektar
    subplot(2,2,1);
    hold on;
    plot(f, As1, 'k','LineWidth',1.2);
    plot(f, An1, 'r','LineWidth',1.0);
    hold off; grid on;
    xlabel('f [Hz]'); ylabel('Amplitude');
    title(sprintf('Clean (black) vs noisy (red), SNR_{in} = %.2f dB', snr_in_dB));
    xlim([0 fmax]);

    % 2) Čisti vs DWT
    subplot(2,2,2);
    hold on;
    plot(f, As1, 'k','LineWidth',1.2);
    plot(f, Ad1, 'g','LineWidth',1.0);
    hold off; grid on;
    xlabel('f [Hz]'); ylabel('Amplitude');
    title(sprintf('Clean (black) vs DWT output (green), SNR_{out} = %.2f dB', snr_dwt_dB));
    xlim([0 fmax]);

    % 3) Samo DWT spektar – zoom da se bolje vide vrhovi
    subplot(2,2,3);
    plot(f, Ad1, 'g','LineWidth',1.0);
    grid on;
    xlabel('f [Hz]'); ylabel('Amplitude');
    title('DWT output spectrum (zoom)');
    xlim([0 fmax]);

    % 4) Spektar razlike r = x_dwt - s
    subplot(2,2,4);
    plot(f, Ar1, 'm','LineWidth',1.0);
    grid on;
    xlabel('f [Hz]'); ylabel('Amplitude');
    title('Spectrum of residual r = x\_dwt - s');
    xlim([0 fmax]);

    sgtitle(sprintf('DWT denoising demo: 3-tone signal, target SNR = %d dB', targetSNR_dB));
end