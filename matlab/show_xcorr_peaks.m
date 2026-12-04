function show_xcorr_peaks(overrides)
% VIEW_PHASE_DIFFS  Позиция пика кросс-корреляции ch0 с ch1/ch2/ch3.
%
% Для каждого файла data_<t>_<f>_<fd>.bin:
%   - читает IQ-кадр (PELENGATOR IQ CAPTURE V1);
%   - считает кросс-корреляцию xcorr(x0, xk), k=1..3 (с DC removal);
%   - находит позицию пика |cc| → переводит в нс;
%   - строит график peak_ns(f+fd), цвет/маркер по fc;
%   - сохраняет CSV + MAT (с полными векторами cc в окне поиска).
%
% ВАЖНО: для чистого тона |cc| плоский, "пик" будет случайным (~0).
% Смотри колонку "sharpness": <1.5 → пик фиктивный (шум/тон),
% >2 → реальный пик (есть огибающая).
%
% Запуск:  view_phase_diffs
% Опц.:    view_phase_diffs(struct('DataDir','...','MakeFigures',false))

if nargin < 1, overrides = struct(); end

%% ------------------------- НАСТРОЙКИ -----------------------------------
DataDir     = '261126';
FileMask    = 'data_*_*.bin';
MaxDelayNs  = 2000;     % окно поиска пика ±MaxDelayNs, нс
MakeFigures = true;
SaveCsv     = true;
SaveMat     = true;
SavePng     = true;

ovFields = fieldnames(overrides);
for iv = 1:numel(ovFields)
    if isfield(overrides, ovFields{iv})
        eval([ovFields{iv}, ' = overrides.', ovFields{iv}, ';']);
    end
end
%% -----------------------------------------------------------------------

thisDir = fileparts(mfilename('fullpath'));
if isempty(thisDir), thisDir = pwd; end
if ~exist(DataDir, 'dir')
    for c = {fullfile(thisDir, DataDir), fullfile(thisDir, '..', DataDir)}
        if exist(c{1}, 'dir'), DataDir = c{1}; break; end
    end
end
if ~exist(DataDir, 'dir')
    error('Папка с данными не найдена: %s', DataDir);
end

files = dir(fullfile(DataDir, FileMask));
if isempty(files), error('Нет файлов по %s', FileMask); end
files = sort({files.name});
nFiles = numel(files);
fprintf('Найдено файлов: %d в %s\n', nFiles, DataDir);

%% --- разбор имён --------------------------------------------------------
fcAll = nan(nFiles,1);  fdAll = nan(nFiles,1);  validI = true(nFiles,1);
for i = 1:nFiles
    tok = regexp(files{i}, '^data_(\d+)_([+-]?\d+)_([+-]?\d+)\.bin$', ...
                 'tokens', 'once');
    if isempty(tok)
        fprintf('  пропуск (имя не разобрано): %s\n', files{i});
        validI(i) = false; continue;
    end
    fcAll(i) = str2double(tok{2});
    fdAll(i) = str2double(tok{3});
end
fcList = unique(fcAll(validI));
nFc    = numel(fcList);
nValid = sum(validI);
fprintf('Несущих f: %d (%s)\n', nFc, mat2str(fcList'));

[iq0,hdr0] = read_iq_capture(fullfile(DataDir, files{find(validI,1)}));
nCh = size(iq0,1);  fs0 = hdr0.fs;  clear iq0 hdr0;
fprintf('Каналов: %d, fs = %g МГц (1 отсчёт = %.1f нс)\n', ...
        nCh, fs0/1e6, 1e9/fs0);

%% --- результаты --------------------------------------------------------
R = struct();
R.file      = files(validI);
R.fcMHz     = fcAll(validI);
R.fdMHz     = fdAll(validI);
R.freqTotal = R.fcMHz + R.fdMHz;
R.lagSamp   = nan(nValid, nCh);   % позиция пика в отсчётах (ch0 = 0)
R.lagNs     = nan(nValid, nCh);   % то же в нс
R.sharp     = nan(nValid, nCh);   % max/median |cc|
R.magPk     = nan(nValid, nCh);   % |cc| в пике
R.peakIdx   = nan(nValid, nCh);   % индекс пика в CC.lagsSamp

% Хранилище полных cc в окне поиска
CC = struct();
CC.data     = cell(nValid, nCh-1);   % {j, k-1} = ccUse (комплексный)
CC.lagsSamp = [];                     % общая сетка лагов, отсчёты
CC.lagsNs   = [];                     % общая сетка лагов, нс
CC.fsHz     = nan(nValid, 1);
CC.fcMHz    = R.fcMHz;
CC.fdMHz    = R.fdMHz;
CC.files    = R.file;

j = 0;
for i = 1:nFiles
    if ~validI(i), continue; end
    j = j + 1;
    [iq, hdr] = read_iq_capture(fullfile(DataDir, files{i}));
    fs = hdr.fs;
    CC.fsHz(j) = fs;

    R.lagSamp(j,1) = 0;
    R.lagNs(j,1)   = 0;
    R.sharp(j,1)   = Inf;
    R.magPk(j,1)   = NaN;

    x0 = iq(1,:).';
    peakStr = {'ch0: 0'};
    for k = 2:nCh
        [lag, ns, sharp, magPk, ccUse, lagsUse, iMax] = ...
            xcorr_peak(x0, iq(k,:).', fs, MaxDelayNs);
        R.lagSamp(j,k) = lag;
        R.lagNs(j,k)   = ns;
        R.sharp(j,k)   = sharp;
        R.magPk(j,k)   = magPk;
        R.peakIdx(j,k) = iMax;
        CC.data{j,k-1} = ccUse(:);
        if isempty(CC.lagsSamp)
            CC.lagsSamp = lagsUse;
            CC.lagsNs   = lagsUse / fs * 1e9;
        elseif numel(lagsUse) ~= numel(CC.lagsSamp)
            warning('fs/maxDelayNs отличается в %s — общая сетка лагов неоднородна', files{i});
        end
        peakStr{end+1} = sprintf('ch%d: %+d (%+.1f нс, sharp=%.2f)', ...
                                  k-1, lag, ns, sharp);
    end

    fprintf('[%3d/%3d] %-28s fc=%4g fd=%+3g  %s\n', ...
        j, nValid, files{i}, fcAll(i), fdAll(i), strjoin(peakStr, ' | '));
end

%% --- ГРАФИК: peak_ns(f+fd), цвет/маркер по fc --------------------------
fig = [];
if MakeFigures
    fig = figure('Name','Положение пика кросс-корреляции', ...
                 'Color','w','Position',[60 60 1500 900]);
    nSub = nCh-1;  ncols = 2;  nrows = ceil(nSub / ncols);

    if nFc <= 7
        colors = lines(nFc);
    elseif exist('turbo')
        colors = turbo(nFc);
    else
        colors = hsv(nFc + 1);  colors = colors(1:nFc, :);
    end
    baseMk = {'o','s','^','d','v','>','<','p','h','*','+','x','.'};
    markers = cell(1, nFc);
    for jf = 1:nFc
        markers{jf} = baseMk{mod(jf-1, numel(baseMk)) + 1};
    end

    for k = 2:nCh
        subplot(nrows, ncols, k-1);
        hold on;
        h_fc = gobjects(nFc, 1);
        for jf = 1:nFc
            fc  = fcList(jf);
            idx = find(R.fcMHz == fc & ~isnan(R.lagNs(:, k)));
            if isempty(idx), continue; end
            x = R.freqTotal(idx);
            y = R.lagNs(idx, k);
            [xs, si] = sort(x);  ys = y(si);
            plot(xs, ys, '-', 'Color', colors(jf,:), 'LineWidth', 0.6);
            h_fc(jf) = plot(x, y, markers{jf}, 'Color', colors(jf,:), ...
                            'MarkerFaceColor', colors(jf,:), ...
                            'MarkerSize', 8, 'MarkerEdgeColor', 'k', ...
                            'LineStyle', 'none');
        end
        grid on; box on;
        xlabel('f + fd, МГц');
        ylabel(sprintf('peak ch%d - ch0, нс', k-1));
        title(sprintf('ch%d - ch0: положение пика', k-1));
        hv = isgraphics(h_fc);
        if any(hv)
            legend(h_fc(hv), ...
                   arrayfun(@(f) sprintf('f=%g', f), fcList(hv), ...
                            'UniformOutput', false), ...
                   'Location', 'best', 'FontSize', 7);
        end
        hold off;
    end
    if exist('sgtitle', 'file') || exist('sgtitle', 'builtin')
        sgtitle('Положение пика кросс-корреляции vs f+fd (цвет/маркер = f)');
    end
    if SavePng
        pngf = fullfile(DataDir, 'xcorr_peaks.png');
        saveas(fig, pngf);
        fprintf('PNG: %s\n', pngf);
    end
end

%% --- CSV ---------------------------------------------------------------
if SaveCsv
    f = fullfile(DataDir, 'xcorr_peaks.csv');
    fid = fopen(f, 'w');
    fprintf(fid, 'file,fc_MHz,fd_MHz,f_plus_fd_MHz');
    for k = 2:nCh
        fprintf(fid, [',peak_sample_ch%d_ch0,peak_ns_ch%d_ch0,' ...
                      'sharpness_ch%d_ch0,mag_pk_ch%d_ch0'], ...
                k-1, k-1, k-1, k-1);
    end
    fprintf(fid, '\n');
    for r = 1:nValid
        fprintf(fid, '%s,%g,%g,%g', ...
                R.file{r}, R.fcMHz(r), R.fdMHz(r), R.freqTotal(r));
        for k = 2:nCh
            fprintf(fid, ',%d,%.2f,%.4f,%.4g', ...
                    R.lagSamp(r,k), R.lagNs(r,k), ...
                    R.sharp(r,k), R.magPk(r,k));
        end
        fprintf(fid, '\n');
    end
    fclose(fid);
    fprintf('CSV: %s\n', f);
end

%% --- MAT: полные cc ----------------------------------------------------
if SaveMat
    mf = fullfile(DataDir, 'xcorr_peaks.mat');
    save(mf, 'R', 'CC', 'fcList', 'nCh', 'MaxDelayNs', 'DataDir');
    fprintf('MAT: %s\n', mf);
    fprintf('  R      — таблица пиков (поля: lagSamp, lagNs, sharp, magPk, peakIdx)\n');
    fprintf('  CC     — полные кросс-корреляции:\n');
    fprintf('           CC.data{j,k}   — cc для файла j, канала k+1 (комплексный)\n');
    fprintf('           CC.lagsSamp    — общая сетка лагов (отсчёты)\n');
    fprintf('           CC.lagsNs      — общая сетка лагов (нс)\n');
    fprintf('           CC.fcMHz/fdMHz — соответствие файлов\n');
end
end % view_phase_diffs

%% ===================== вспомогательная функция =========================
function [lagSamp, lagNs, sharpness, magPk, ccUse, lagsUse, iMax] = ...
        xcorr_peak(x, y, fs, maxDelayNs)
% XCORR_PEAK  Позиция пика кросс-корреляции y относительно x.
%
%   lagSamp   — позиция пика в отсчётах (+ = y запаздывает);
%   lagNs     — то же в наносекундах;
%   sharpness — max(|cc|)/median(|cc|): ≈1 = плоский пик (чистый тон),
%               >2 = острый пик (есть огибающая);
%   magPk     — |cc| в пике;
%   ccUse     — cc в окне поиска (комплексный вектор);
%   lagsUse   — лаги окна (отсчёты);
%   iMax      — индекс пика в ccUse / lagsUse.

    x = x(:) - mean(x(:));           % ← DC removal, обязательно
    y = y(:) - mean(y(:));           % ←

    N = numel(x);
    nfft = 2^nextpow2(2*N);
    X = fft(x, nfft);
    Y = fft(y, nfft);
    cc = fftshift(ifft(X .* conj(Y)));
    lags = (-nfft/2):(nfft/2-1);

    maxSamp = min(N-1, round(maxDelayNs * 1e-9 * fs));
    use     = abs(lags) <= maxSamp;
    lagsUse = lags(use);
    ccUse   = cc(use);
    magUse  = abs(ccUse);

    [magPk, iMax] = max(magUse);
    lagPkCc = lagsUse(iMax);
    lagSamp = -lagPkCc;              % знак: + = y запаздывает

    % суб-дискретная параболическая интерполяция
    if iMax > 1 && iMax < numel(magUse)
        ym1 = magUse(iMax-1);  y0 = magUse(iMax);  yp1 = magUse(iMax+1);
        den = ym1 - 2*y0 + yp1;
        if abs(den) > eps
            delta   = 0.5 * (ym1 - yp1) / den;
            lagSamp = -(lagPkCc + delta);
        end
    end
    lagNs = lagSamp / fs * 1e9;

    medMag = median(magUse);
    if medMag > eps
        sharpness = magPk / medMag;
    else
        sharpness = Inf;
    end
end