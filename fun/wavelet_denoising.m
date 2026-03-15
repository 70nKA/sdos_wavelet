function [x_denoised_all, results, numWav, level, maxLev_global] = ...
    wavelet_denoising(N, x_noisy, s, waveletList, level_prctile, snr_in_dB, useLevelDependent)
    %WAVELET_DENOISIONG Summary of this function goes here
    if nargin < 7 || isempty(useLevelDependent)
        useLevelDependent = false;
    end
    useLevelDependent = logical(useLevelDependent);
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
    
       % Priprema indeksa blokova u C (A_level, D_level, ..., D1)
        C_thresh = C;
        
        L_cfs   = L(1:end-1);      % [lenA_level, lenD_level, ..., lenD1]
        nBlocks = length(L_cfs);   % = level + 1
        
        idx_start = zeros(nBlocks,1);
        idx_end   = zeros(nBlocks,1);
        
        idx = 0;
        for iL = 1:nBlocks
            idx_start(iL) = idx + 1;
            idx_end(iL)   = idx + L_cfs(iL);
            idx = idx + L_cfs(iL);
        end
        
        if ~useLevelDependent
            % --- STARI NAČIN: jedan T za sve razine (Donoho iz D1) ---
            D1 = detcoef(C, L, 1);
            sigma = median(abs(D1)) / 0.6745;
            T = sigma * sqrt(2*log(N));  % univerzalni threshold
        
            fprintf('Globalni prag: sigma = %.4f, T = %.4f\n', sigma, T);
        
            % Soft thresholding svih detaljnih koeficijenata s istim T
            for j = 1:level
                kL = 2 + (level - j);    % pozicija D_j u L_cfs / C
                Dj = C(idx_start(kL):idx_end(kL));
                Dj_soft = wthresh(Dj, 's', T);
                C_thresh(idx_start(kL):idx_end(kL)) = Dj_soft;
            end
        
        else
            % --- NOVI NAČIN: level-dependent pragovi T_j ---
            T_levels = zeros(level,1);
            alpha    = 0.7;   % < 1 -> slabiji prag na grubim razinama, podešljivo
        
            for j = 1:level
                kL = 2 + (level - j);   % indeks u L_cfs/C koji odgovara D_j
                Dj = C(idx_start(kL):idx_end(kL));
        
                sigma_j = median(abs(Dj)) / 0.6745;
                Nj      = numel(Dj);
                Tj_base = sigma_j * sqrt(2*log(Nj));
        
                scale_j = alpha^(j-1);  % j=1 -> 1, j=2 -> alpha, j=3 -> alpha^2, ...
                Tj      = Tj_base * scale_j;
        
                T_levels(j) = Tj;
        
                Dj_soft = wthresh(Dj, 's', Tj);
                C_thresh(idx_start(kL):idx_end(kL)) = Dj_soft;
            end
        
            fprintf('Level-dependent pragovi T_j (alpha = %.2f):\n', alpha);
            for j = 1:level
                fprintf('  razina %d: T = %.4f\n', j, T_levels(j));
            end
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
