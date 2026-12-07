%EXPORT_CHIRP_CURVES  Выгрузка кривых Δφ(f) и параметров записей в текст для превью-рисунков.
% Запуск из папки matlab. Пишет ../testdata_chirp/curves_chirp.txt:
% строки "file fd fc f_MHz dphi_deg" (по три канала на запись подряд) и
% params_chirp.csv: file, fd, C, tau, dphiStd, corrTau по каналам.
td = fullfile(fileparts(mfilename('fullpath')), '..', 'testdata_chirp');
R = analyze_chirp_phase_diffs(struct('DataDir', td, 'MakeFigures', false));
fid = fopen(fullfile(td, 'curves_chirp.txt'), 'w');
for i = 1:numel(R)
    if ~strcmp(R(i).type, 'chirp') || isempty(R(i).curveF), continue; end
    for k = 2:size(R(i).curvePhi, 2)
        for n = 1:numel(R(i).curveF)
            fprintf(fid, '%s\t%g\t%g\t%g\t%d\t%.4f\n', R(i).file, R(i).fdMHz, ...
                    R(i).fcMHz, R(i).curveF(n), k-1, R(i).curvePhi(n, k));
        end
    end
end
fclose(fid);
disp('curves exported');
