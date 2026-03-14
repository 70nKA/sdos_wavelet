function [snr_in_db] = snr_db(clean, test)
    % SNR_DB  Izračun SNR-a (u dB) između čistog signala i testnog signala.
    %
    % Ulazi:
    %   clean - čisti (referentni) signal
    %   test  - testni signal (npr. clean + šum ili denoizirani signal)
    %
    % Izlaz:
    %   snr_in_db - omjer signal/šum u dB, definiran kao:
    %              10*log10( sum(clean.^2) / sum((test-clean).^2) )
    
    snr_in_db = 10*log10( sum(clean.^2) / sum((test - clean).^2) );
end
