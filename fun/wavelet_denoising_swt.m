function [x_denoised_all, results, level, maxLev_global] = ...
    wavelet_denoising_swt(N, x_noisy, s, waveletList, level_prctile, snr_in_dB, useLevelDependent)
%WAVELET_DENOISING_SWT  Denoising pomoću SWT (stationary wavelet transform)
%   s opcijskim level-dependent pragovima.
%
% Ulazi:
%   N               - duljina signala
%   x_noisy         - šumni signal (Nx1)
%   s               - čisti signal (Nx1), za računanje SNR-a
%   waveletList     - cell-array s imenima waveleta {'db4','sym4',...}
%   level_prctile   - udio maksimalne razine dekompozicije (0..1]
%   snr_in_dB       - ulazni SNR (dB)
%   useLevelDependent - logički 0/1
%                       0 -> jedan globalni prag T (klasični univerzalni)
%                       1 -> level-dependent pragovi T_j
%
% Izlazi:
%   x_denoised_all  - matrica NxK, svaki stupac = denoisani signal za jedan wavelet
%   results         - strukt polje s SNR rezultatima po waveletu
%   level           - korišteni broj razina SWT dekompozicije
%   maxLev_global   - maksimalni broj razina koji je siguran za sve wavelete

if nargin < 7 || isempty(useLevelDependent)
    useLevelDependent = false;
end
useLevelDependent = logical(useLevelDependent);

numWav = numel(waveletList);

%% Maksimalna dopuštena razina za svaki wavelet (SWT ograničenje)
maxLev_all = zeros(numWav,1);
for k = 1:numWav
    maxLev_all(k) = swtmaxlev(N, waveletList{k});  % pomoćna funkcija ili vlastita implementacija
end

maxLev_global = min(maxLev_all);
level = max(1, round(maxLev_global * level_prctile));   % barem 1 razina

fprintf('\n[SWT] Korišteni broj razina dekompozicije = %d (max = %d)\n', ...
    level, maxLev_global);

results = struct('wavelet', [], 'snr_in', [], 'snr_out', [], 'snr_delta', []);
results = repmat(results, numWav, 1);

x_denoised_all = zeros(N, numWav);

%% 5. WAVELET DENOISING (SWT) ZA SVAKI WAVELET
for k = 1:numWav
    wname = waveletList{k};
    fprintf('\n=== SWT wavelet: %s ===\n', wname);

    % 5.1. SWT dekompozicija: aproksimacije A_j i detalji D_j, j=1..level
    % swt vraća matricu W (level x N) detalja i jedan vektor aproksimacije A
    [Ws, A] = swt(x_noisy(:).', level, wname);   % Ws: level x N (svaki red = detalji D_j)
    % Napomena: MATLAB swt vraća Ws(size=[level, N]), A(size=[1,N])

    % 5.2. Thresholding
    Ws_thresh = Ws;

    if ~useLevelDependent
        % --- Jedan globalni prag T, procijenjen iz najfinije razine (j=1) ---
        D1 = Ws(1, :);   % SWT: najfiniji detalji su na razini 1
        sigma = median(abs(D1)) / 0.6745;
        T = sigma * sqrt(2*log(N));

        fprintf('[SWT] Globalni prag: sigma = %.4f, T = %.4f\n', sigma, T);

        for j = 1:level
            Dj = Ws(j, :);
            Dj_soft = wthresh(Dj, 's', T);
            Ws_thresh(j, :) = Dj_soft;
        end
    else
        % --- Level-dependent pragovi T_j ---
        alpha = 0.7;              % <1 -> slabiji prag na grubim razinama
        T_levels = zeros(level,1);

        % SWT je organiziran tako da je j=1 najfinija razina, j=level najgrublja
        for j = 1:level
            Dj = Ws(j, :);        % red j

            sigma_j = median(abs(Dj)) / 0.6745;
            Nj      = numel(Dj);
            Tj_base = sigma_j * sqrt(2*log(Nj));

            % j=1 -> scale=1; j=2 -> alpha; j=3 -> alpha^2; ...
            scale_j = alpha^(j-1);
            Tj      = Tj_base * scale_j;

            T_levels(j) = Tj;

            Dj_soft = wthresh(Dj, 's', Tj);
            Ws_thresh(j, :) = Dj_soft;
        end

        fprintf('[SWT] Level-dependent pragovi T_j (alpha = %.2f):\n', alpha);
        for j = 1:level
            fprintf('  razina %d: T = %.4f\n', j, T_levels(j));
        end
    end

    % 5.3. Rekonstrukcija iz thresholdanih koeficijenata
    x_denoised = iswt(Ws_thresh, A, wname).';  % vrati Nx1 vektor

    if length(x_denoised) > N
        x_denoised = x_denoised(1:N);
    elseif length(x_denoised) < N
        x_denoised = [x_denoised; zeros(N-length(x_denoised),1)];
    end

    x_denoised_all(:,k) = x_denoised;

    % 5.4. SNR za ovaj wavelet
    snr_out_dB   = snr_db(s, x_denoised);
    snr_delta_dB = snr_out_dB - snr_in_dB;

    fprintf('[SWT] SNR_out   = %.2f dB\n', snr_out_dB);
    fprintf('[SWT] Delta SNR = %.2f dB\n', snr_delta_dB);

    results(k).wavelet   = wname;
    results(k).snr_in    = snr_in_dB;
    results(k).snr_out   = snr_out_dB;
    results(k).snr_delta = snr_delta_dB;
end
end

% -------------------------------------------------------------------------
function maxLev = swtmaxlev(N, wname)
%SWTMAXLEV  Pomoćna funkcija: maksimalan broj SWT razina za duljinu N
%   Ograničenje za SWT je da N mora biti djeljiv s 2^level.
%   Dakle, maxLev = floor(log2(N)), ali ponekad se uzima i dodatno
%   ograničenje na temelju duljine wavelet filtra. Ovdje uzimamo
%   konzervativno:
%
%       maxLev = min( wmaxlev(N, wname), floor(log2(N)) );
%
%   tako da bude konzistentno s DWT ograničenjem i SWT zahtjevom.

maxLev_dwt = wmaxlev(N, wname);
maxLev_N   = floor(log2(N));
maxLev     = min(maxLev_dwt, maxLev_N);
if maxLev < 1
    maxLev = 1;
end
end