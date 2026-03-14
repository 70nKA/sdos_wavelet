function [x_denoised_all, results, numWav, level, maxLev_global] = wavelet_denoising(N, x_noisy, s, waveletList, level_prctile, snr_in_dB)
    %WAVELET_DENOISIONG Summary of this function goes here
    
    %PARAMETRI WAVELET DENOISINGA
    numWav = numel(waveletList);
    maxLev_all = zeros(numWav,1);
    for k = 1:numWav
        maxLev_all(k) = wmaxlev(N, waveletList{k});
    end

    maxLev_global = min(maxLev_all);   % sigurno vrijedi za sve wavelete
    level = round(maxLev_global*level_prctile);     % npr. max 6, ali ne preko dopuštenog
    
    fprintf('\nKorišteni broj razina dekompozicije = %d (max = %d)\n', level, maxLev_global);
    
    results = struct('wavelet', [], 'snr_in', [], 'snr_out', [], 'snr_delta', []);
    x_denoised_all = zeros(N, numWav);

    %% 5. WAVELET DENOISING ZA SVAKI WAVELET

    for k = 1:numWav
        wname = waveletList{k};
        fprintf('\n=== Wavelet: %s ===\n', wname);
    
        % 5.1. DWT dekompozicija
        [C, L] = wavedec(x_noisy, level, wname);
        % L = [lenA_level, lenD_level, ..., lenD1, N_original]
    
        % 5.2. Procjena sigma iz najfinije detaljne razine (D1)
        D1 = detcoef(C, L, 1);
        sigma = median(abs(D1)) / 0.6745;
        T = sigma * sqrt(2*log(N));  % univerzalni threshold
    
        fprintf('Procjena sigma = %.4f, T = %.4f\n', sigma, T);
    
        % 5.3. Soft thresholding svih detaljnih koeficijenata
        C_thresh = C;
    
        L_cfs   = L(1:end-1);      % samo oni koji ulaze u C
        nBlocks = length(L_cfs);   % = level + 1
    
        idx_start = zeros(nBlocks,1);
        idx_end   = zeros(nBlocks,1);
    
        idx = 0;
        for i = 1:nBlocks
            idx_start(i) = idx + 1;
            idx_end(i)   = idx + L_cfs(i);
            idx = idx + L_cfs(i);
        end
    
        % L_cfs = [A_level, D_level, D_{level-1}, ..., D1]
        for j = 1:level
            kL = 2 + (level - j);    % pozicija D_j u L_cfs / C
            Dj = C(idx_start(kL):idx_end(kL));
            Dj_soft = wthresh(Dj, 's', T);   % soft threshold
            C_thresh(idx_start(kL):idx_end(kL)) = Dj_soft;
        end
    
        % 5.4. Rekonstrukcija
        x_denoised = waverec(C_thresh, L, wname);
        x_denoised = x_denoised(:);
    
        if length(x_denoised) > N
            x_denoised = x_denoised(1:N);
        elseif length(x_denoised) < N
            x_denoised = [x_denoised; zeros(N-length(x_denoised),1)];
        end
    
        x_denoised_all(:,k) = x_denoised;
    
        % 5.5. SNR za ovaj wavelet
        snr_out_dB   = snr_db(s, x_denoised);
        snr_delta_dB = snr_out_dB - snr_in_dB;
    
        fprintf('SNR_out   = %.2f dB\n', snr_out_dB);
        fprintf('Delta SNR = %.2f dB\n', snr_delta_dB);
    
        results(k).wavelet   = wname;
        results(k).snr_in    = snr_in_dB;
        results(k).snr_out   = snr_out_dB;
        results(k).snr_delta = snr_delta_dB;
    end
end
