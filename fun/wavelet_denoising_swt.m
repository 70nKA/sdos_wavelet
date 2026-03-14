function [x_denoised_all_swt, resultsSWT, levelSWT, maxLev_global_SWT] = ...
    wavelet_denoising_swt(N, x_noisy, s, waveletList, level_prctile, snr_in_dB)
% WAVELET_DENOISING_SWT  Stationary wavelet denoising (SWT) za vise waveleta.
%
% Ulaz:
%   N             - duljina signala
%   x_noisy       - šumni signal
%   s             - čisti signal (za SNR)
%   waveletList   - {'db4','db8',...}
%   level_prctile - relativna razina (0..1] u odnosu na max broj razina
%   snr_in_dB     - ulazni SNR (za Delta SNR)
%
% Izlaz:
%   x_denoised_all_swt - [N x numWav] matrica denoised signala za svaki wavelet
%   resultsSWT         - struct array sa poljima wavelet, snr_in, snr_out, snr_delta
%   levelSWT           - stvarni broj razina korišten u SWT
%   maxLev_global_SWT  - max broj razina (najmanji preko svih waveleta)

    numWav = numel(waveletList);

    % Maksimalan broj razina po waveletu (analogno DWT-u)
    maxLev_all = zeros(numWav,1);
    for k = 1:numWav
        maxLev_all(k) = wmaxlev(N, waveletList{k});
    end
    maxLev_global_SWT = min(maxLev_all);

    % Osnovni prijedlog razine prema level_prctile
    levelSWT = round(maxLev_global_SWT * level_prctile);
    if levelSWT < 1
        levelSWT = 1;
    end

    % DODATNO OGRAniČENJE ZA SWT:
    % 2^levelSWT mora dijeliti N, inace smanji level dok ne bude zadovoljeno
    maxLevelByLength = floor(log2(N));          % gornja granica zbog duljine
    levelSWT = min(levelSWT, maxLevelByLength); % osiguraj da nije previsok

    while levelSWT > 0 && mod(N, 2^levelSWT) ~= 0
        levelSWT = levelSWT - 1;
    end

    if levelSWT < 1
        error('wavelet_denoising_swt:NoValidLevel', ...
              'Ne postoji SWT razina > 0 koja zadovoljava 2^level | N (N = %d).', N);
    end

    fprintf('\n[SWT] Korišteni broj razina dekompozicije = %d (max = %d)\n', ...
            levelSWT, maxLev_global_SWT);

    fprintf('\n[SWT] Korišteni broj razina dekompozicije = %d (max = %d)\n', ...
            levelSWT, maxLev_global_SWT);

    x_denoised_all_swt = zeros(N, numWav);
    resultsSWT = struct('wavelet',[],'snr_in',[],'snr_out',[],'snr_delta',[]);

    for k = 1:numWav
        wname = waveletList{k};
        fprintf('\n=== SWT Wavelet: %s ===\n', wname);

        % 1) SWT dekompozicija
        % cA, cD su matrice [levelSWT x N]
        [cA, cD] = swt(x_noisy, levelSWT, wname);

        % 2) Procjena sigma iz najfinije detaljne razine (pretpostavimo redak 1)
        D1 = cD(1,:);   % najfinija razina detalja
        sigma = median(abs(D1)) / 0.6745;
        T = sigma * sqrt(2*log(N));  % univerzalni prag

        fprintf('[SWT] Procjena sigma = %.4f, T = %.4f\n', sigma, T);

        % 3) Soft threshold svih detaljnih razina
        cD_thresh = cD;
        for j = 1:levelSWT
            cD_thresh(j,:) = wthresh(cD(j,:), 's', T);
        end

        % 4) Rekonstrukcija inverznom SWT
        x_denoised = iswt(cA, cD_thresh, wname);
        x_denoised = x_denoised(:);

        % 5) Uskladi duljinu (sigurnosti radi)
        if length(x_denoised) > N
            x_denoised = x_denoised(1:N);
        elseif length(x_denoised) < N
            x_denoised = [x_denoised; zeros(N-length(x_denoised),1)];
        end

        x_denoised_all_swt(:,k) = x_denoised;

        % 6) SNR i Delta SNR
        snr_out_dB   = snr_db(s, x_denoised);
        snr_delta_dB = snr_out_dB - snr_in_dB;

        fprintf('[SWT] SNR_out   = %.2f dB\n', snr_out_dB);
        fprintf('[SWT] Delta SNR = %.2f dB\n', snr_delta_dB);

        resultsSWT(k).wavelet   = wname;      % osnovni naziv (db4, ...)
        resultsSWT(k).snr_in    = snr_in_dB;
        resultsSWT(k).snr_out   = snr_out_dB;
        resultsSWT(k).snr_delta = snr_delta_dB;
    end
end