function [x_filt, snr_filt_dB, delta_filt_dB, fc_Hz] = ...
         filter_BW(fs, bw_fc_rel, bw_ord, x_noisy, s, snr_in_dB)
% KLASIČNO FILTRIRANJE (Butterworth niskopropusni) s cutoffom kao
% postotkom Nyquista.
%
% bw_fc_rel  - relativni cutoff: 0 < bw_fc_rel < 1
%              npr. 0.3 znači fc = 0.3 * (fs/2)
%
% fc_Hz      - stvarni cutoff u Hz (za zapis u summary)

    ord = bw_ord;

    % Relativna frekvencija za butter:
    Wn = bw_fc_rel;   % već u (0,1) ako je dobro zadano

    if Wn <= 0 || Wn >= 1
        error('filter_BW:InvalidCutoff', ...
              'Invalid relative cutoff bw_fc_rel = %.3f. Must be in (0,1).', Wn);
    end

    % Stvarni cutoff u Hz (ako ti treba za zapis / analizu)
    fc_Hz = Wn * (fs/2);

    [b,a] = butter(ord, Wn, 'low');
    x_filt = filtfilt(b, a, x_noisy);

    snr_filt_dB   = snr_db(s, x_filt);
    delta_filt_dB = snr_filt_dB - snr_in_dB;
end
