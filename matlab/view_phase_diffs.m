function view_channel_delays(overrides)
% VIEW_CHANNEL_DELAYS  Межканальные задержки по всем data_<t>_<f>_<fd>.bin
%
% Для каждого файла:
%   - читает IQ-кадр (read_iq_capture, PELENGATOR IQ CAPTURE V1);
%   - оценивает задержку ch_k относительно ch0 ЧЕРЕЗ КРОСС-КОРРЕЛЯЦИЮ
%     (пик |R_{0,k}|, суб-дискретная параболическая интерполяция);
%   - задержка НЕ зависит от частоты тона fd — определяется по форме
%     сигнала;
%   - строит графики Δτ_k(f+fd) и агрегат Δτ_k(fc), сохраняет CSV/MAT.
%
% ВНИМАНИЕ: кросс-корреляция требует вариации огибающей. Для чистого
% тона пик |R| плоский и задержка неоднозначна — такие точки помечаются
% (S.ambiguous=true) и отбрасываются.
%
% Запуск:  view_phase_diffs        (или view_channel_delays)
% Опц.:    view_phase_diffs(struct('DataDir','...','MakeFigures',false))

if nargin < 1, overrides = struct(); end

%% ------------------------- НАСТРОЙКИ -----------------------------------
DataDir      = '261126';
FileMask     = 'data_*_*.bin';
SNRMin       = -20;     % дБ: ниже — файл помечается «тон не обнаружен»
RhoMin       = 0.5;     % порог нормированного пика |R| (0..1)
PeakRatioMin = 1.02;     % пик должен быть выше любого другого в 1.3 раза
MaxDelayNs   = 2000;    % окно поиска задержки ±MaxDelayNs, нс
MakeFigures  = true;
SaveCsv      = true;
SaveMat      = true;
SavePng      = true;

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
    cand = {fullfile(thisDir, DataDir), ...
            fullfile(thisDir, '..', DataDir)};
    for i = 1:numel(cand)
        if exist(cand{i}, 'dir'), DataDir = cand{i}; break; end
    end
end
if ~exist(DataDir, 'dir')
    error('Папка с данными не найдена: %s', DataDir);
end

files = dir(fullfile(DataDir, FileMask));
if isempty(files)
    error('В %s нет файлов по маске %s', DataDir, FileMask);
end
files = sort({files.name});
nFiles = numel(files);
fprintf('Найдено файлов: %d в %s\n', nFiles, DataDir);

%% --- разбор имён --------------------------------------------------------
fcAll   = nan(nFiles, 1);
fdAll   = nan(nFiles, 1);
validI  = true(nFiles, 1);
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

%% --- число каналов -----------------------------------------------------
[iq0, hdr0] = read_iq_capture(fullfile(DataDir, files{find(validI,1)}));
nCh = size(iq0, 1);
fs0 = hdr0.fs;
clear iq0 hdr0;
fprintf('Число каналов: %d, fs = %g МГц (1 отсчёт = %.2f нс)\n', ...
        nCh, fs0/1e6, 1e9/fs0);

%% --- расчёт по файлам --------------------------------------------------
S = struct();
S.ambiguityNs = nan(nValid, 1);
S.file        = files(validI);
S.fcMHz       = fcAll(validI);
S.fdMHz       = fdAll(validI);
S.freqTotal   = S.fcMHz + S.fdMHz;
S.delayNs     = nan(nValid, nCh);      % Δτ ch_k относительно ch0, нс (ch0 = 0)
S.delayMeanNs = nan(nValid, nCh);      % Δτ относительно среднего по каналам
S.snrDb       = nan(nValid, 1);
S.tone        = false(nValid, 1);
S.rhoPeak     = nan(nValid, nCh);      % нормированный пик |R| (0..1)
S.peakRatio   = nan(nValid, nCh);      % резкость пика (больше = лучше)
S.ambiguous   = false(nValid, nCh);    % true = пик неоднозначен
S.fsHz        = nan(nValid, 1);

j = 0;
for i = 1:nFiles
    if ~validI(i), continue; end
    j = j + 1;
    fname = files{i};
    fcMHz = fcAll(i);
    fdMHz = fdAll(i);
    [iq, hdr] = read_iq_capture(fullfile(DataDir, fname));
    fs = hdr.fs;
    S.fsHz(j) = fs;

    snrDb = estimate_tone_snr(iq, fs, fdMHz * 1e6);
    S.snrDb(j) = snrDb;
    S.tone(j)  = snrDb >= SNRMin;
    if fdMHz ~= 0
        S.ambiguityNs(j) = 1000 / abs(fdMHz);   % нс
    else
        S.ambiguityNs(j) = Inf;
    end

    % канал 1 (ch0) — опорный
    S.delayNs(j, 1)     = 0;
    S.delayMeanNs(j, 1) = 0;
    S.rhoPeak(j, 1)     = 1;
    S.peakRatio(j, 1)   = Inf;

    x0 = iq(1, :).';
    for k = 2:nCh
        xk = iq(k, :).';
        [~, dNs, rho, pr] = estimate_xcorr_delay(x0, xk, fs, MaxDelayNs);
        S.delayNs(j, k)   = dNs;
        S.rhoPeak(j, k)   = rho;
        S.peakRatio(j, k) = pr;
        if pr < PeakRatioMin || rho < RhoMin
            S.ambiguous(j, k) = true;
        end
    end

    dRow = S.delayNs(j, :);
    m = mean(dRow(~isnan(dRow)));
    S.delayMeanNs(j, :) = dRow - m;

    delayStrs = arrayfun(@(v) num2str(v, '%.2f'), S.delayNs(j, 2:end), ...
                         'UniformOutput', false);
    rhoStrs = arrayfun(@(v) num2str(v, '%.3f'), S.rhoPeak(j, 2:end), ...
                       'UniformOutput', false);
    flag = '';
    if any(S.ambiguous(j, 2:end)), flag = ' [AMB]'; end

    fprintf(['[%2d/%2d] %-28s fc=%5g fd=%+4g  SNR=%6.1f дБ  ' ...
             'Δτ(k−0)=[%s] нс  ρ=[%s]%s\n'], ...
        j, nValid, fname, fcMHz, fdMHz, snrDb, ...
        strjoin(delayStrs, ' '), strjoin(rhoStrs, ' '), flag);
end

%% --- единый фильтр валидности ------------------------------------------
S.valid = false(nValid, nCh);
for j = 1:nValid
    if S.tone(j)
        S.valid(j, :) = (S.rhoPeak(j, :)     >= RhoMin) & ...
                        (S.peakRatio(j, :)   >= PeakRatioMin);
    end
end
S.valid(:, 1) = S.tone;

tmpA = S.ambiguous(:, 2:end);
tmpR = S.rhoPeak(:, 2:end);
tmpP = S.peakRatio(:, 2:end);
nAmbig  = sum(tmpA(:));
nValidPts = sum(S.valid(:, 2:end));   % в одну строку — без )( : из Octave
fprintf('Точек с неоднозначным пиком: %d из %d\n', nAmbig, nValid*(nCh-1));
fprintf('Валидных точек (rho>=%.2f и ratio>=%.2f): %d\n', ...
        RhoMin, PeakRatioMin, nValidPts);
        
% ---- предупреждение о неоднозначности чистого тона ---------------------
tmpV = S.valid(:, 2:end);
nPureTone = sum(tmpV(:));
if nPureTone > 0
    fdUniq = unique(abs(S.fdMHz(S.fdMHz ~= 0)));
    fdUniq = sort(fdUniq);
    fdStr = strjoin(arrayfun(@(f) sprintf('%.0f', f), fdUniq, ...
                    'UniformOutput', false), ', ');
    fprintf(['\nВНИМАНИЕ: %d валидных точек — чистый тон, задержка ' ...
             'определена ПО МОДУЛЮ 1/|fd|.\n' ...
             '  Использованные |fd|: [%s] МГц\n' ...
             '  Соответствующие периоды неоднозначности (нс):\n'], ...
            nPureTone, fdStr);
    for f = fdUniq
        fprintf('    |fd| = %3.0f МГц  →  Δτ определена по модулю %.1f нс\n', ...
                f, 1000/f);
    end
    fprintf(['  Для абсолютной задержки нужен либо сигнал С ОГИБАЮЩЕЙ ' ...
             '(импульс/LFM/шум), либо совместный фит по fd\n' ...
             '  (analyze_phase_diffs → phase_diff_calibration.csv).\n\n']);
end
%% --- ГРАФИКИ -----------------------------------------------------------
if MakeFigures
    fig = figure('Name', 'Межканальные задержки (кросс-корреляция)', ...
                 'Color', 'w', 'Position', [60 60 1600 1000]);
    nSub  = nCh;
    ncols = 2;
    nrows = ceil(nSub / ncols);

    if nFc <= 7
        colors = lines(nFc);
    elseif exist('turbo')
        colors = turbo(nFc);
    else
        colors = hsv(nFc + 1);
        colors = colors(1:nFc, :);
    end

    baseMarkers = {'o','s','^','d','v','>','<','p','h','*','+','x','.'};
    markers = cell(1, nFc);
    for jf = 1:nFc
        markers{jf} = baseMarkers{mod(jf-1, numel(baseMarkers)) + 1};
    end

    % ===================== индивидуальные ===============================
    for k = 2:nCh
        subplot(nrows, ncols, k-1);
        hold on;
        h_fc = gobjects(nFc, 1);
        for jf = 1:nFc
            fc     = fcList(jf);
            idxAll = find(S.fcMHz == fc);
            if isempty(idxAll), continue; end

            good = idxAll(S.valid(idxAll, k));
            bad  = idxAll(~S.valid(idxAll, k) & ~isnan(S.delayNs(idxAll, k)));

            if ~isempty(bad)
                plot(S.freqTotal(bad), S.delayNs(bad, k), 'x', ...
                     'Color', [0.78 0.78 0.78], 'MarkerSize', 5, ...
                     'LineWidth', 0.7);
            end
            if isempty(good), continue; end
            x = S.freqTotal(good);
            y = S.delayNs(good, k);
            g = ~isnan(y);  x = x(g);  y = y(g);
            if isempty(x), continue; end

            mk  = markers{jf};
            col = colors(jf, :);
            [xs, si] = sort(x);  ys = y(si);
            plot(xs, ys, '-', 'Color', col, 'LineWidth', 1.0);
            h_fc(jf) = plot(x, y, mk, 'Color', col, 'MarkerFaceColor', col, ...
                            'MarkerSize', 9, 'MarkerEdgeColor', 0.15*[1 1 1], ...
                            'LineStyle', 'none');
        end
        grid on; box on;
        xlabel('f + fd, МГц');
        ylabel(sprintf('\\Delta\\tau (ch%d - ch0), нс', k-1));
        title(sprintf('ch%d - ch0 (кросс-корреляция)', k-1));
        hv = isgraphics(h_fc);
        if any(hv)
            legend(h_fc(hv), ...
                   arrayfun(@(f) sprintf('f=%g', f), fcList(hv), ...
                            'UniformOutput', false), ...
                   'Location', 'best', 'FontSize', 7);
        else
            text(0.5, 0.5, 'нет валидных данных', 'Units', 'normalized', ...
                 'HorizontalAlignment', 'center', 'Color', [0.6 0.6 0.6]);
        end
        hold off;
    end

    % ============================ сводный ===============================
    subplot(nrows, ncols, nSub);
    hold on;
    lineStyles = {'-','--',':','-.'};
    h_fc_all = gobjects(nFc, 1);
    for k = 2:nCh
        ls = lineStyles{mod(k-2, numel(lineStyles)) + 1};
        for jf = 1:nFc
            fc     = fcList(jf);
            idxAll = find(S.fcMHz == fc);
            idx    = idxAll(S.valid(idxAll, k));
            if isempty(idx), continue; end
            x = S.freqTotal(idx);
            y = S.delayNs(idx, k);
            g = ~isnan(y);  x = x(g);  y = y(g);
            if isempty(x), continue; end
            mk  = markers{jf};
            col = colors(jf, :);
            [xs, si] = sort(x);  ys = y(si);
            plot(xs, ys, ls, 'Color', col, 'LineWidth', 0.8);
            h_this = plot(x, y, mk, 'Color', col, 'MarkerFaceColor', col, ...
                          'MarkerSize', 8, 'MarkerEdgeColor', 'k', ...
                          'LineStyle', 'none');
            if ~isgraphics(h_fc_all(jf))
                h_fc_all(jf) = h_this;
            end
        end
    end
    grid on; box on;
    xlabel('f + fd, МГц'); ylabel('\Delta\tau, нс');
    title('Все каналы (цвет/маркер = f, стиль = ch)');
    hold off;
    hv = isgraphics(h_fc_all);
    if any(hv)
        legend(h_fc_all(hv), ...
               arrayfun(@(f) sprintf('f=%g', f), fcList(hv), ...
                        'UniformOutput', false), ...
               'Location', 'bestoutside', 'FontSize', 8);
    end
    if exist('sgtitle', 'file') || exist('sgtitle', 'builtin')
        sgtitle('Межканальные задержки из кросс-корреляции vs f+fd');
    end
    if SavePng
        saveas(fig, fullfile(DataDir, 'channel_delays.png'));
        fprintf('PNG: %s\n', fullfile(DataDir, 'channel_delays.png'));
    end

    % ---- АГРЕГИРОВАННЫЙ ВИД: Δτ(fc) = mean±std по fd внутри fc ---------
    fig2 = figure('Name', 'Δτ по несущим fc', 'Color', 'w', ...
                  'Position', [120 120 1500 500]);
    for k = 2:nCh
        subplot(1, nCh-1, k-1);
        hold on;
        fcs_have = []; means = []; stds = []; cnts = [];
        for jf = 1:nFc
            fc  = fcList(jf);
            idx = find(S.fcMHz == fc);
            idx = idx(S.valid(idx, k));
            if isempty(idx), continue; end
            vals = S.delayNs(idx, k);
            vals = vals(~isnan(vals));
            if isempty(vals), continue; end
            fcs_have(end+1) = fc;                  %#ok<AGROW>
            means(end+1)    = mean(vals);          %#ok<AGROW>
            if numel(vals) > 1
                stds(end+1) = std(vals);           %#ok<AGROW>
            else
                stds(end+1) = 0;                   %#ok<AGROW>
            end
            cnts(end+1)     = numel(vals);         %#ok<AGROW>
        end
        if isempty(fcs_have)
            title(sprintf('ch%d-ch0: нет данных', k-1)); hold off; continue;
        end
        errorbar(fcs_have, means, stds, 'o-', 'Color', colors(1,:), ...
                 'MarkerFaceColor', colors(1,:), 'MarkerSize', 8, ...
                 'LineWidth', 1.3, 'CapSize', 8);
        for m = 1:numel(fcs_have)
            text(fcs_have(m), means(m) + stds(m) + 3, sprintf('n=%d', cnts(m)), ...
                 'HorizontalAlignment', 'center', 'FontSize', 8, ...
                 'Color', [0.4 0.4 0.4]);
        end
        grid on; box on;
        xlabel('fc, МГц');
        ylabel(sprintf('\\Delta\\tau (ch%d - ch0), нс', k-1));
        title(sprintf('ch%d-ch0: среднее \\pm СКО по fd', k-1));
        hold off;
    end
    if exist('sgtitle', 'file') || exist('sgtitle', 'builtin')
        sgtitle('Агрегат: задержка vs несущая');
    end
    if SavePng
        saveas(fig2, fullfile(DataDir, 'channel_delays_by_fc.png'));
        fprintf('PNG: %s\n', fullfile(DataDir, 'channel_delays_by_fc.png'));
    end
end

%% --- ТАБЛИЦА (CSV) -----------------------------------------------------
if SaveCsv
    csvFile = fullfile(DataDir, 'channel_delays.csv');
    fid = fopen(csvFile, 'w');
    if fid < 0, error('Не могу открыть %s', csvFile); end

    % --- заголовок -------------------------------------------------------
    fprintf(fid, 'file,fc_MHz,fd_MHz,f_plus_fd_MHz,snr_dB,tone_detected');
    fprintf(fid, ',ambiguity_ns');                            % ← (4) в заголовок
    for k = 2:nCh, fprintf(fid, ',delay_ch%d_ch0_ns',   k-1); end
    for k = 2:nCh, fprintf(fid, ',delay_ch%d_mean_ns',  k-1); end
    for k = 2:nCh, fprintf(fid, ',rho_ch%d_ch0',        k-1); end
    for k = 2:nCh, fprintf(fid, ',peak_ratio_ch%d_ch0', k-1); end
    for k = 2:nCh, fprintf(fid, ',ambiguous_ch%d_ch0',  k-1); end
    fprintf(fid, '\n');

    % --- данные ---------------------------------------------------------
    for r = 1:nValid
        fprintf(fid, '%s,%g,%g,%g,%.2f,%d', ...
            S.file{r}, S.fcMHz(r), S.fdMHz(r), S.freqTotal(r), ...
            S.snrDb(r), S.tone(r));
        fprintf(fid, ',%.2f', S.ambiguityNs(r));              % ← (4) в строку ДАННЫХ
        for k = 2:nCh
            v = S.delayNs(r, k);
            if isnan(v), fprintf(fid, ','); else, fprintf(fid, ',%.4f', v); end
        end
        for k = 2:nCh
            v = S.delayMeanNs(r, k);
            if isnan(v), fprintf(fid, ','); else, fprintf(fid, ',%.4f', v); end
        end
        for k = 2:nCh
            v = S.rhoPeak(r, k);
            if isnan(v), fprintf(fid, ','); else, fprintf(fid, ',%.4f', v); end
        end
        for k = 2:nCh
            v = S.peakRatio(r, k);
            if isnan(v), fprintf(fid, ',');
            elseif isinf(v), fprintf(fid, ',Inf');
            else, fprintf(fid, ',%.3f', v); end
        end
        for k = 2:nCh
            fprintf(fid, ',%d', S.ambiguous(r, k));
        end
        fprintf(fid, '\n');
    end
    fclose(fid);
    fprintf('CSV: %s\n', csvFile);
end

if SaveMat
    matFile = fullfile(DataDir, 'channel_delays.mat');
    save(matFile, 'S', 'fcList', 'nCh', 'DataDir', 'SNRMin', ...
         'RhoMin', 'PeakRatioMin', 'MaxDelayNs');
    fprintf('MAT: %s\n', matFile);
end
end % view_channel_delays

%% ===================== локальные функции ================================

function snrDb = estimate_tone_snr(iq, fs, f0)
% ESTIMATE_TONE_SNR  Медианный SNR тона на частоте f0 (после вычета DC).
    [nCh, N] = size(iq);
    n = (0:N-1)';
    ref = exp(-1j*2*pi*f0*n/fs);
    snrV = zeros(nCh, 1);
    for k = 1:nCh
        x = iq(k, :).';
        x = x - mean(x);                        % убираем DC (важно!)
        z = (x.' * ref) / N;
        toneSig  = z * ref;
        resid    = x - toneSig;
        tonePow  = mean(abs(toneSig).^2);
        noisePow = mean(abs(resid).^2);
        if noisePow > 0
            snrV(k) = 10*log10(tonePow / noisePow);
        else
            snrV(k) = 100;
        end
    end
    snrDb = median(snrV);
end

function [dSamples, dNs, rhoPeak, peakRatio] = ...
        estimate_xcorr_delay(x, y, fs, maxDelayNs)
% ESTIMATE_XCORR_DELAY  Задержка y относительно x по кросс-корреляции.
%
%   cc[m] = ifft(fft(x) .* conj(fft(y)))  (с zero-padding до 2N)
%   Даёт cc[m] = sum_n x[n]·conj(y[n-m]), т.е. пик |cc| при m = -d, где
%   d — задержка y относительно x (положительное = y запаздывает).
%
%   Возвращает:
%     dSamples — задержка в отсчётах (положительное = y запаздывает);
%     dNs      — та же задержка в нс;
%     rhoPeak  — |cc_peak| / sqrt(Ex·Ey)  (0..1);
%     peakRatio— |cc_peak| / max(|cc| вне ±5 отсчётов), 1..∞.

    x = x(:);  y = y(:);
    x = x - mean(x);           % ← DC removal, критично
    y = y - mean(y);           % ←

    N = numel(x);
    nfft = 2^nextpow2(2*N);

    X = fft(x, nfft);
    Y = fft(y, nfft);
    cc = ifft(X .* conj(Y));
    cc = fftshift(cc);
    lags = (-nfft/2):(nfft/2-1);

    maxSamp = min(N-1, round(maxDelayNs * 1e-9 * fs));
    use = abs(lags) <= maxSamp;
    lagsUse = lags(use);
    ccUse   = cc(use);

    [~, iMax] = max(abs(ccUse));
    lagPkCc   = lagsUse(iMax);
    dSamples  = -lagPkCc;

    if iMax > 1 && iMax < numel(ccUse)
        ym1 = abs(ccUse(iMax-1));
        y0  = abs(ccUse(iMax));
        yp1 = abs(ccUse(iMax+1));
        denom = ym1 - 2*y0 + yp1;
        if abs(denom) > eps
            delta = 0.5 * (ym1 - yp1) / denom;
            dSamples = -(lagPkCc + delta);
        end
    end
    dNs = dSamples / fs * 1e9;

    Ex = sum(abs(x).^2);
    Ey = sum(abs(y).^2);
    rhoPeak = abs(ccUse(iMax)) / sqrt(Ex * Ey + eps);

    mask = abs(lagsUse - lagPkCc) > 5;
    if any(mask)
        secondPeak = max(abs(ccUse(mask)));
    else
        secondPeak = 0;
    end
    if secondPeak > eps
        peakRatio = abs(ccUse(iMax)) / secondPeak;
    else
        peakRatio = Inf;
    end
end