function [s, fs, N, t] = signal_getParams(filePath)
    % Učitava signal (audio ili biomedicinski) i vraća: s, fs, N, t
    
    [~,~,ext] = fileparts(filePath);  % izdvajanje ekstenzije datoteke
    
    switch lower(ext)
        case '.wav'
            % Učitaj WAV audio datoteku
            [s, fs] = audioread(filePath);
    
            % Ako je signal višekanalni (npr. stereo), pretvori u mono
            if size(s,2) > 1
                s = mean(s, 2);
            end
    
        case '.mat'
            % Učitaj MAT datoteku (očekuje varijable 'sig' i 'fs')
            data = load(filePath);
            
            if isfield(data,'sig')
                s = data.sig;
            else
                error('MAT datoteka %s mora sadržavati varijablu "sig".', filePath);
            end
            
            if isfield(data,'fs')
                fs = data.fs;
            else
                error('MAT datoteka %s mora sadržavati varijablu "fs".', filePath);
            end
    
        otherwise
            % Nepodržan tip datoteke
            error('Nepodržan tip datoteke: %s', ext);
    end
    
    % Normalizacija na raspon [-1,1]
    % (za EEG/EMG je često OK jer se radi relativna analiza)
    s = s(:);                 % osiguraj stupčani vektor
    s = s / max(abs(s));      % skaliranje na max apsolutnu vrijednost
    
    N = length(s);            % broj uzoraka
    t = (0:N-1)/fs;           % vremenska os (sekunde)
end