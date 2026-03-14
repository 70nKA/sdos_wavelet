function convert_emg_csv_to_mat(csvFile, fs, outDir)
% CONVERT_EMG_CSV_TO_MAT  Read EMG CSV and save ONLY diaphragm channel as .mat (sig, fs).
%
%   convert_emg_csv_to_mat('signals/emg_data.csv', 2000);
%
%   csvFile - path to CSV file
%   fs      - sampling frequency in Hz (ovdje 2000 prema README)
%   outDir  - (optional) output folder, default: ../signals

    if nargin < 3 || isempty(outDir)
        outDir = fullfile(fileparts(mfilename('fullpath')), '..', 'signals');
    end
    if ~exist(outDir, 'dir')
        mkdir(outDir);
    end

    % Učitaj CSV sa originalnim imenima stupaca
    T = readtable(csvFile, 'VariableNamingRule','preserve');

    % Provjeri kako se zove stupac u tvom CSV-u
    disp('Stupci u CSV-u:');
    disp(T.Properties.VariableNames);

    % UZMI SAMO EMG-diaphragm [mV]
    sig_dia = T.("EMG-diaphragm [mV]");
    sig_dia = sig_dia(:);      % stupčasti vektor

    % Spremi kao sig, fs
    sig = sig_dia;
    save(fullfile(outDir,'emg_diaphragm.mat'), 'sig', 'fs');

    fprintf('Spremljen EMG dijafragma signal u %s (fs = %d Hz)\n', outDir, fs);
end