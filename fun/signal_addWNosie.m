function [x_noisy, snr_in_dB] = signal_addWNosie(s, target_SNR_dB)
    % Dodavanje bijelog Gaussovog šuma sa zadanim (ciljanim) SNR-om
    
    targetSNR_in_dB = target_SNR_dB;  % ciljani SNR u dB
    
    rng(0);  % postavi seed radi ponovljivosti rezultata (isti šum pri svakom pokretanju)
    
    % Procjena snage signala
    signalPower = mean(s.^2);
    
    % Iz ciljanog SNR-a izračunaj potrebnu snagu šuma
    noisePower  = signalPower / (10^(targetSNR_in_dB/10));
    
    % Generiranje bijelog Gaussovog šuma odgovarajuće snage
    noise = sqrt(noisePower) * randn(size(s));
    
    % Šumni signal
    x_noisy = s + noise;
    
    % Stvarni (postignuti) ulazni SNR
    snr_in_dB = snr_db(s, x_noisy);
end