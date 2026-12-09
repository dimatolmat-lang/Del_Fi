%% ANALYZE_CHIRP_PHASE_DIFFS  Анализ разности фаз каналов по ЛЧМ-записям.
%
% Скрипт для НОВОГО сигнала: ЛЧМ, формируемая штатными средствами прибора
% (ЧМ пилообразным напряжением Pos Ramp), период пилы 0,16 мс, девиация
% 19 или 9,5 МГц: авто-выбор по fc (порог 1000), затем уточнение по
% измеренной скорости rate*0,16 мс (сеанс 071226: на fc=980 фактическая
% девиация 19 МГц). Частота дискретизации — из заголовка записи (серии 0712:
% 50 МГц, 8192 отсчёта = 163,84 мкс > период пилы — сброс в каждой записи).
% Имена файлов — нейминг v3/v4: data_<DDMMHH>_<f>_<fd>[_v<N>].bin,
% fd может быть отрицательным и ДРОБНЫМ (десятичный разделитель —
% подчёркивание: 12_5 = +12,5 МГц, -3_5 = −3,5 МГц). Хвост _v<N> —
% номер повторной записи, когда у нового файла совпали fc и fd с
% предыдущим (data_071225_1000_12_5_v2.bin — вторая такая запись);
% без хвоста версия считается равной 1.
%
% МЕТОД (против тонального analyze_phase_diffs): ЛЧМ занимает сразу всю
% полосу девиации (±9,5 МГц при 19 МГц), поэтому фаза кросс-спектра пары каналов
%   Δφ_k(f) = arg[X_k(f)·conj(X_0(f))] = C_k − 0.36·f[МГц]·τ_k[нс]
% измеряется ОДНОЙ записью по всей полосе: пересечение прямой с f=0 —
% офсет C_k на несущей fc, наклон — задержка τ_k. Тон давал одну точку
% Δφ(fd) на запись и спутывал C и τ (поэтому нужны были фиты M2/M3 по
% сетке записей); ЛЧМ разделяет их напрямую.
%
% Что делает скрипт:
%   - читает все data_*.bin, разбирает имена (дробный fd, хвост _v<N>);
%   - оценивает полосу, скорость перестройки (STFT-гребень), сброс пилы;
%   - для каждой записи: C_k, τ_k, СКО невязки прямой, стабильность
%     по сегментам, «корреляторную» задержку (пик кросс-корреляции);
%   - проверяет LTI-гипотезу: у одной fc офсет C_k не должен зависеть
%     от fd (если зависит — тракт нелинеен/зависит от настроек, как
%     было на тональных данных 26.11);
%   - сопоставляет оценку по наклону с «обычным коррелятором»: пик
%     корреляции видит только задержку и НЕ видит офсет — если
%     коррелятор «ничего не нашёл», а наклон есть, значит каналы
%     расходятся офсетом, а не временем;
%   - выгружает CSV/MAT и рисунки.
%
% ВЫВОД (в папку данных):
%   phase_diff_results_chirp.csv   — по строке на файл;
%   phase_diff_calibration_chirp.csv — по строке на (fc, канал);
%   phase_diff_results_chirp.mat   — всё, включая кривые Δφ(f);
%   chirp_*.png                    — рисунки (если MakeFigures).
%
% Запуск: analyze_chirp_phase_diffs
%   или analyze_chirp_phase_diffs(struct('DataDir','D:\meas', 'SNRMin', 15))
% Совместимо с MATLAB (R2016b+) и GNU Octave (без тулбоксов).

function [R, G] = analyze_chirp_phase_diffs(overrides)

if nargin < 1, overrides = struct(); end

%% ------------------------- НАСТРОЙКИ -----------------------------------
DataDir    = '091226'; % папка с файлами data_<time>_<f>_<fd>.bin
FileMask   = 'data_*_*.bin';   % маска файлов анализа
SNRMin     = 20;               % мин. SNR полосы на бин, дБ
StdMax     = 1.0;              % макс. СКО фазы по сегментам, град (брак)
DevMHz     = [];               % номинал девиации, МГц: [] = авто по fc
                             % (19 при fc >= 1000, иначе 9,5); можно задать числом
RampMs     = 0.16;             % номинальный период пилы, мс
MakeFigures= true;             % false -> расчёт без графиков (headless)
SaveCsv    = true;
SaveMat    = true;
SavePng    = true;

ovFields = fieldnames(overrides);
for iv = 1:numel(ovFields)
    if isfield(overrides, ovFields{iv})
        eval([ovFields{iv}, ' = overrides.', ovFields{iv}, ';']);
    end
end
%% ------------------------------------------------------------------------
devIsAuto = isempty(DevMHz);   % авто: девиация по fc (19/9,5 МГц)
nomRate = NaN;                 % номинальная скорость (только при явном DevMHz)
if ~devIsAuto, nomRate = DevMHz / RampMs; end

thisDir = fileparts(mfilename('fullpath'));
if isempty(thisDir), thisDir = pwd; end
addpath(thisDir);

if ~exist(DataDir, 'dir')
    cand = {fullfile(thisDir, DataDir), fullfile(thisDir, '..', DataDir)};
    ok = '';
    for i = 1:numel(cand)
        if exist(cand{i}, 'dir'), ok = cand{i}; break; end
    end
    if isempty(ok)
        error('Папка с данными не найдена: %s. Укажите путь в DataDir.', DataDir);
    end
    DataDir = ok;
end
d = dir(fullfile(DataDir, FileMask));
files = natural_sort_files({d.name});   % хвост _v<N> — по числовому порядку версии
if isempty(files)
    error('В папке %s нет файлов по маске %s.', DataDir, FileMask);
end
fprintf('Найдено файлов: %d в %s\n', numel(files), DataDir);
devRecAll  = nan(1, numel(files));  % девиация по записи (авто по fc)
recUsAll   = nan(1, numel(files));  % длина записи, мкс (fs из заголовка)
fsMHzAll   = nan(1, numel(files));  % fs из заголовка, МГц

%% --- проход по файлам --------------------------------------------------------
R = struct('file', {}, 'fcMHz', {}, 'fdMHz', {}, 'version', {}, 'type', {}, 'snrDb', {}, ...
           'bandMinMHz', {}, 'bandMaxMHz', {}, 'bandCenterMHz', {}, ...
           'rateMHzPerMs', {}, 'hasReset', {}, 'resetFrac', {}, ...
           'Cdeg', {}, 'tauNs', {}, 'residStdDeg', {}, ...
           'dphiCenterDeg', {}, 'dphiStdDeg', {}, 'corrTauNs', {}, ...
           'nCh', {}, 'curveF', {}, 'curvePhi', {});

for i = 1:numel(files)
    fname = files{i};
    nm = parse_capture_name(fname);
    ver = nm.version;             % номер повторной записи _v<N> (1, если хвоста нет)
    [iq, hdr] = read_iq_capture(fullfile(DataDir, fname));
    nCh = size(iq, 1);
    if nm.ok
        fcMHz = nm.fcMHz; fdMHz = nm.fdMHz;
        if abs(hdr.fc - fcMHz*1e6) > 1
            fprintf('[%2d/%2d] %s: ВНИМАНИЕ fc в имени (%g) != заголовку (%g)\n', ...
                    i, numel(files), fname, fcMHz, hdr.fc/1e6);
        end
    else
        fcMHz = hdr.fc / 1e6; fdMHz = NaN;
        fprintf('[%2d/%2d] %s: имя не разобрано (fc=%g МГц из заголовка)\n', ...
                i, numel(files), fname, fcMHz);
    end

    % номинал девиации записи: авто по fc (19/9,5 МГц) или явный
    devRec = DevMHz;
    if devIsAuto
        if fcMHz >= 1000, devRec = 19; else, devRec = 9.5; end
    end
    devRecAll(i) = devRec;   % первоначальное предположение (по fc)
    recUsAll(i)  = size(iq, 2) / hdr.fs * 1e6;
    fsMHzAll(i)  = hdr.fs / 1e6;

    % порог детекции сброса — по меньшему номиналу: ловит скачки и 9,5, и 19 МГц
    devThr = devRec;
    if devIsAuto, devThr = 9.5; end
    est = estimate_chirp_phase(iq, hdr.fs, 'SNRMin', SNRMin, 'NSeg', 8, ...
                               'DevMHz', devThr);

    % фактическая девиация — по измеренной скорости (не зависит от порога по fc):
    % сеанс 071226 показал, что на fc=980 правило "fc<1000 -> 9,5" не выполнялось
    if ~strcmp(est.signalType, 'tone') && isfinite(est.rateMHzPerMs) ...
            && abs(est.rateMHzPerMs) > 1
        devMeas = abs(est.rateMHzPerMs) * RampMs;   % МГц за период пилы
        devNoms = [19, 9.5];
        [~, ix] = min(abs(devNoms - devMeas));
        if abs(devNoms(ix) - devMeas) / devNoms(ix) < 0.2
            devRec = devNoms(ix);                   % совпало с номиналом
        else
            devRec = devRecAll(i);  % скорость не совпала ни с одним номиналом:
        end                         % оставить по fc, сверка пометит запись
        if abs(devRec - devRecAll(i)) > 0.25
            fprintf(['  %s: фактическая девиация %.1f МГц (авто по fc ожидало ', ...
                     '%.1f) -- использую фактическую для сверок\n'], ...
                    fname, devRec, devRecAll(i));
        end
        devRecAll(i) = devRec;
    end
    if strcmp(est.signalType, 'tone')
        % старый тональный файл в ЛЧМ-папке: посчитать тон для совместимости
        estT = estimate_tone_phase(iq, hdr.fs, 'FreqHint', [], 'SNRMin', SNRMin);
        if isnan(fdMHz), fdMHz = estT.freqUsed / 1e6; end
        R(i) = struct('file', fname, 'fcMHz', fcMHz, 'fdMHz', fdMHz, ...
            'version', ver, 'type', 'tone', 'snrDb', estT.snrDb, 'bandMinMHz', NaN, ...
            'bandMaxMHz', NaN, 'bandCenterMHz', fdMHz, 'rateMHzPerMs', NaN, ...
            'hasReset', false, 'resetFrac', NaN, ...
            'Cdeg', nan(nCh,1), 'tauNs', nan(nCh,1), ...
            'residStdDeg', nan(nCh,1), 'dphiCenterDeg', estT.dphiDeg, ...
            'dphiStdDeg', estT.dphiStdDeg, 'corrTauNs', nan(nCh,1), ...
            'nCh', nCh, 'curveF', [], 'curvePhi', []);
        fprintf(['[%2d/%2d] %s: ТОН, не ЛЧМ (fc=%g, fd=%g) — для тональных ', ...
                 'серий используйте analyze_phase_diffs\n'], ...
                i, numel(files), fname, fcMHz, fdMHz);
        continue;
    end
    if strcmp(est.signalType, 'none')
        R(i) = struct('file', fname, 'fcMHz', fcMHz, 'fdMHz', fdMHz, ...
            'version', ver, 'type', 'none', 'snrDb', est.snrDb, 'bandMinMHz', NaN, ...
            'bandMaxMHz', NaN, 'bandCenterMHz', NaN, 'rateMHzPerMs', NaN, ...
            'hasReset', false, 'resetFrac', NaN, ...
            'Cdeg', nan(nCh,1), 'tauNs', nan(nCh,1), ...
            'residStdDeg', nan(nCh,1), 'dphiCenterDeg', nan(nCh,1), ...
            'dphiStdDeg', nan(nCh,1), 'corrTauNs', nan(nCh,1), ...
            'nCh', nCh, 'curveF', [], 'curvePhi', []);
        fprintf('[%2d/%2d] %s: СИГНАЛ НЕ ОБНАРУЖЕН (SNR=%.1f дБ)\n', ...
                i, numel(files), fname, est.snrDb);
        continue;
    end

    % кривые Δφ(f) (для рисунка) и сводка по каналам
    bad = ~est.detected;
    if bad
        extra = sprintf('  [SNR %.1f < %d]', est.snrDb, SNRMin);
    else
        extra = '';
    end
    R(i) = struct('file', fname, 'fcMHz', fcMHz, 'fdMHz', fdMHz, ...
        'version', ver, 'type', 'chirp', 'snrDb', est.snrDb, ...
        'bandMinMHz', est.bandMinMHz, 'bandMaxMHz', est.bandMaxMHz, ...
        'bandCenterMHz', est.bandCenterMHz, 'rateMHzPerMs', est.rateMHzPerMs, ...
        'hasReset', est.hasReset, 'resetFrac', est.resetFrac, ...
        'Cdeg', est.Cdeg, 'tauNs', est.tauNs, 'residStdDeg', est.residStdDeg, ...
        'dphiCenterDeg', est.dphiCenterDeg, 'dphiStdDeg', est.dphiStdDeg, ...
        'corrTauNs', est.corrTauNs, 'nCh', nCh, ...
        'curveF', est.curveF, 'curvePhi', est.curvePhi);

    fprintf(['[%2d/%2d] %s: fc=%g, fd=%+g МГц, fs=%g МГц (заголовок), ' ...
             'полоса %+g…%+g МГц, SNR=%.1f дБ, dV/dt=%.0f МГц/мс%s\n'], ...
            i, numel(files), fname, fcMHz, fdMHz, hdr.fs/1e6, ...
            est.bandMinMHz, est.bandMaxMHz, est.snrDb, ...
            est.rateMHzPerMs, extra);
    for k = 2:nCh
        brak = '';
        if ~est.detected
            brak = '  [SNR]';
        elseif isfinite(est.dphiStdDeg(k)) && est.dphiStdDeg(k) > StdMax
            brak = sprintf('  [СКО %.2f° > %g]', est.dphiStdDeg(k), StdMax);
            bad = true;
        end
        fprintf(['     ch%d−ch0: C=%+8.2f°, τ=%+7.3f нс, невязка %.3f°, ' ...
                'стаб. %.3f°, коррелятор %+7.2f нс%s\n'], k-1, est.Cdeg(k), ...
                est.tauNs(k), est.residStdDeg(k), est.dphiStdDeg(k), ...
                est.corrTauNs(k), brak);
    end
    R(i).nCh = nCh;
end

nFiles = numel(files);
nChMax = max([R.nCh]);
CHn = arrayfun(@(k) sprintf('ch%d', k-1), 2:nChMax, 'UniformOutput', false);

%% --- сверки с номиналами ------------------------------------------------------
fprintf('\n=== Сверки ===\n');
okRate = 0; nRate = 0; inSweep = 0; nSweep = 0; wMed = [];
nDev19 = 0; nDev95 = 0; devUnknown = '';
n19r = 19 / RampMs; n95r = 9.5 / RampMs;
for i = 1:nFiles
    if strcmp(R(i).type, 'chirp') && isfinite(R(i).rateMHzPerMs)
        nRate = nRate + 1;
        rMeas = abs(R(i).rateMHzPerMs);
        if abs(rMeas - n19r) / n19r < 0.15
            okRate = okRate + 1; nDev19 = nDev19 + 1;
        elseif abs(rMeas - n95r) / n95r < 0.15
            okRate = okRate + 1; nDev95 = nDev95 + 1;
        else
            devUnknown = [devUnknown ' ' R(i).file]; %#ok<AGROW>
        end
    end
    if strcmp(R(i).type, 'chirp') && isfinite(R(i).bandMinMHz) ...
            && isfinite(R(i).fdMHz) && isfinite(devRecAll(i))
        nSweep = nSweep + 1;
        bw = R(i).bandMaxMHz - R(i).bandMinMHz;
        if isfinite(bw), wMed(end+1) = bw; end, %#ok<AGROW>
        lo = R(i).fdMHz - devRecAll(i)/2 - 2;
        hi = R(i).fdMHz + devRecAll(i)/2 + 2;
        if R(i).bandMinMHz >= lo && R(i).bandMaxMHz <= hi
            inSweep = inSweep + 1;
        end
    end
end
if isempty(devUnknown), tail = ''; else, tail = sprintf(', не совпали:%s', devUnknown); end
fprintf(['Скорость перестройки: %d из %d записей в ±15%% от номинала. ', ...
         'Фактическая девиация по измеренной скорости: 19 МГц -- %d записей, ', ...
         '9,5 МГц -- %d записей%s.\n'], okRate, nRate, nDev19, nDev95, tail);
medUs = median(recUsAll(isfinite(recUsAll)));
fprintf(['Полоса записи — длиннейший кусок гребня между сбросами пилы — ', ...
         'внутри [fd−dev/2−2, fd+dev/2+2] МГц: %d из %d. Медианная длина ', ...
         'записи %.1f мкс (fs из заголовка) при периоде пилы %.0f мкс: ', ...
         'перекрытие %.0f%%; какой кусок полосы попал в запись, зависит ', ...
         'от положения сброса (захват с пилой не синхронизирован).\n'], ...
        inSweep, nSweep, medUs, RampMs * 1e3, 100 * medUs / (RampMs * 1e3));

%% --- предупреждения: Найквист и узкая полоса ---------------------------------
nNyq = 0; filesNyq = '';
nNarrow = 0; filesNarrow = '';
for i = 1:nFiles
    if ~strcmp(R(i).type, 'chirp') || ~isfinite(devRecAll(i)), continue; end
    if isfinite(R(i).fdMHz) && isfinite(fsMHzAll(i)) ...
            && abs(R(i).fdMHz) + devRecAll(i)/2 > fsMHzAll(i)/2
        nNyq = nNyq + 1;
        if nNyq <= 3, filesNyq = [filesNyq ' ' R(i).file]; end %#ok<AGROW>
    end
    bwRec = R(i).bandMaxMHz - R(i).bandMinMHz;
    if isfinite(bwRec) && bwRec > 0 && bwRec < 0.5 * devRecAll(i)
        nNarrow = nNarrow + 1;
        if nNarrow <= 3, filesNarrow = [filesNarrow ' ' R(i).file]; end %#ok<AGROW>
    end
end
if nNyq > 0
    fsMed = median(fsMHzAll(isfinite(fsMHzAll)));
    devMed = median(devRecAll(isfinite(devRecAll)));
    fprintf(['ПРЕДУПРЕЖДЕНИЕ (Найквист): %d записей — полоса пилы |fd|+dev/2 шире fs/2 ', ...
             '(%s ...): часть энергии зеркалится, скорость перестройки на них недостоверна. ', ...
             'Ограничьте |fd| <= fs/2 - dev/2 = %.1f МГц (fs=%g, dev=%g).\n'], ...
            nNyq, filesNyq, fsMed/2 - devMed/2, fsMed, devMed);
end
if nNarrow > 0
    fprintf(['ПРЕДУПРЕЖДЕНИЕ (узкая полоса): %d записей — полоса меньше половины девиации ', ...
             '(%s ...): похоже, ЧМ-пила не включена; наклон и скорость к ним неприменимы, ', ...
             'офсет C использовать можно.\n'], nNarrow, filesNarrow);
end
if ~isempty(wMed)
    fprintf('Медианная ширина полосы записи: %.2f МГц (максимум %.2f).\n', ...
            median(wMed), max(wMed));
end

%% --- агрегация по (fc, канал): LTI-тест и калибровка ---------------------------
fprintf(['\n=== Агрегация по несущим: LTI-тест (офсет C_k не должен зависеть ', ...
         'от fd) ===\n']);
fcList = unique(cell2mat(arrayfun(@(r) r.fcMHz, R, 'UniformOutput', false)));
nFc = numel(fcList);
G = struct('fcMHz', {}, 'ch', {}, 'Cdeg', {}, 'CscatterDeg', {}, ...
           'tauNs', {}, 'tauScatterNs', {}, 'noiseMedDeg', {}, ...
           'nRec', {}, 'nFd', {}, 'Cstable', {}, 'corrTauNs', {});
for jf = 1:nFc
    for k = 2:nChMax
        sel = find([R.fcMHz] == fcList(jf) & strcmp({R.type}, 'chirp') ...
                   & cellfun(@(c) isfinite(c(k)), {R.dphiStdDeg}) ...
                   & cellfun(@(c) c(k) <= StdMax, {R.dphiStdDeg}));
        sel = sel(arrayfun(@(s) R(s).snrDb >= SNRMin, sel));
        if isempty(sel), continue; end
        Cs = cell2mat({R(sel).Cdeg});           % nCh x nSel
        Cs = Cs(k, :);
        ts = cell2mat({R(sel).tauNs});
        ts = ts(k, :);
        ns = cell2mat({R(sel).residStdDeg});
        ns = ns(k, :);
        crs = cell2mat({R(sel).corrTauNs});
        crs = crs(k, :);
        v = exp(1i * Cs * pi/180);
        Cmean = angle(sum(v)) * 180/pi;
        Rlen = abs(sum(v)) / numel(v);
        Cscat = circStdDeg_local(Cs);
        noiseMed = median(ns);
        Cstable = numel(sel) >= 2 && Cscat <= max(3*noiseMed, 0.05);
        G(end+1) = struct('fcMHz', fcList(jf), 'ch', k-1, ...
            'Cdeg', Cmean, 'CscatterDeg', Cscat, 'tauNs', mean(ts), ...
            'tauScatterNs', std(ts), 'noiseMedDeg', noiseMed, ...
            'nRec', numel(sel), 'nFd', numel(unique([R(sel).fdMHz])), ...
            'Cstable', Cstable, 'corrTauNs', mean(crs)); %#ok<AGROW>
        stabStr = 'стабилен';
        if ~Cstable
            stabStr = sprintf('ЗАВИСИТ ОТ fd (%.2f° при шуме %.3f°)', ...
                              Cscat, noiseMed);
        end
        fprintf(['fc=%g, ch%d−ch0: C=%+7.2f° ± %.3f, τ=%+6.3f ± %.3f нс, ' ...
                'коррелятор %+.2f нс, записей %d (fd: %d) — C %s\n'], ...
                fcList(jf), k-1, Cmean, Cscat, mean(ts), std(ts), ...
                mean(crs), numel(sel), numel(unique([R(sel).fdMHz])), stabStr);
    end
end
fprintf(['Вывод по коррелятору: пик кросс-корреляции даёт только задержку; ', ...
         'офсет на положение пика не влияет. Если τ(коррелятор) ≈ 0, а ', ...
         'наклон Δφ(f) отличен от нуля, каналы расходятся ФАЗОЙ, а не ', ...
         'временем — «коррелятор не нашёл смещения» ожидаемо.\n']);

%% --- выгрузка ---------------------------------------------------------------
if SaveCsv
    csvFile = fullfile(DataDir, 'phase_diff_results_chirp.csv');
    fid = fopen(csvFile, 'w');
    fprintf(fid, ['file,fc_MHz,fd_MHz,version,type,snr_dB,band_min_MHz,band_max_MHz,' ...
                  'band_center_MHz,rate_MHz_per_ms,has_reset,reset_frac']);
    for k = 2:nChMax
        fprintf(fid, [',C_ch%d_ch0_deg,tau_ch%d_ch0_ns,resid_std_ch%d_ch0_deg,' ...
                      'dphi_center_ch%d_ch0_deg,dphi_std_ch%d_ch0_deg,' ...
                      'corr_tau_ch%d_ch0_ns'], k-1, k-1, k-1, k-1, k-1, k-1);
    end
    fprintf(fid, '\n');
    for i = 1:nFiles
        fprintf(fid, '%s,%g,%g,%d,%s,%.2f,%s,%s,%s,%s,%d,%s', R(i).file, ...
                R(i).fcMHz, R(i).fdMHz, R(i).version, R(i).type, R(i).snrDb, ...
                numOrEmpty(R(i).bandMinMHz), numOrEmpty(R(i).bandMaxMHz), ...
                numOrEmpty(R(i).bandCenterMHz), numOrEmpty(R(i).rateMHzPerMs), ...
                R(i).hasReset, numOrEmpty(R(i).resetFrac));
        for k = 2:nChMax
            if k <= numel(R(i).Cdeg) && strcmp(R(i).type, 'chirp')
                fprintf(fid, ',%.4f,%.4f,%.4f,%.4f,%.4f,%.4f', ...
                        R(i).Cdeg(k), R(i).tauNs(k), R(i).residStdDeg(k), ...
                        R(i).dphiCenterDeg(k), R(i).dphiStdDeg(k), ...
                        R(i).corrTauNs(k));
            else
                fprintf(fid, ',,,,,,');
            end
        end
        fprintf(fid, '\n');
    end
    fclose(fid);
    fprintf('CSV записей сохранён: %s\n', csvFile);
    % калибровочная таблица: по строке на (fc, канал)
    calFile = fullfile(DataDir, 'phase_diff_calibration_chirp.csv');
    fid = fopen(calFile, 'w');
    fprintf(fid, ['fc_MHz,ch,C_deg,C_scatter_deg,tau_ns,tau_scatter_ns,' ...
                  'noise_median_deg,n_records,n_fd,C_stable,corr_tau_ns\n']);
    for jg = 1:numel(G)
        fprintf(fid, '%g,%d,%.3f,%.3f,%.4f,%.4f,%.4f,%d,%d,%d,%.3f\n', ...
                G(jg).fcMHz, G(jg).ch, G(jg).Cdeg, G(jg).CscatterDeg, ...
                G(jg).tauNs, G(jg).tauScatterNs, G(jg).noiseMedDeg, ...
                G(jg).nRec, G(jg).nFd, G(jg).Cstable, G(jg).corrTauNs);
    end
    fclose(fid);
    fprintf('CSV калибровки сохранён: %s\n', calFile);
end

if SaveMat
    matFile = fullfile(DataDir, 'phase_diff_results_chirp.mat');
    save(matFile, 'R', 'G', 'fcList', 'nChMax', 'DataDir', 'SNRMin', ...
         'StdMax', 'DevMHz', 'RampMs', 'nomRate', 'devRecAll', 'recUsAll', ...
         'fsMHzAll');
    fprintf('MAT сохранён: %s\n', matFile);
end

%% --- рисунки -----------------------------------------------------------------
if MakeFigures
    try
        make_figures_local(R, G, nChMax, DataDir, SavePng, StdMax);
    catch err
        fprintf('Рисунки не построены (окружение без графики?): %s\n', err.message);
    end
end
end % function analyze_chirp_phase_diffs

%% ======================= локальные функции =================================
function s = numOrEmpty(x)
    %NUMOREMPTY  Число для CSV или пустая ячейка (NaN/логические).
    if isfinite(x)
        s = sprintf('%.6g', x);
    else
        s = '';
    end
end

function make_figures_local(R, G, nChMax, DataDir, SavePng, StdMax)
    %MAKE_FIGURES_LOCAL  Три окна: Δφ(f) и сверки; C по файлам; спектрограмма.
    fig1 = figure('Name', 'Δφ(f) по записям', 'Color', 'w', 'Position', [40 40 1150 800]);
    subplot(2, 2, 1);
    hold on;
    for i = 1:numel(R)
        if ~strcmp(R(i).type, 'chirp') || isempty(R(i).curveF), continue; end
        plot(R(i).curveF, R(i).curvePhi(:, 2), '-', 'LineWidth', 0.9);
    end
    grid on; xlabel('f от fc, МГц'); ylabel('Δφ_{ch1−ch0}, град');
    title('Δφ(f) по записям (ch1−ch0)');
    subplot(2, 2, 2);
    hold on;
    for i = 1:numel(R)
        if ~strcmp(R(i).type, 'chirp'), continue; end
        if isfinite(R(i).fdMHz) && isfinite(R(i).Cdeg(2))
            mk = 'o';
            if R(i).snrDb < 20 || R(i).dphiStdDeg(2) > StdMax, mk = 'x'; end
            plot(R(i).fdMHz, R(i).Cdeg(2), mk, 'MarkerSize', 7);
        end
    end
    grid on; xlabel('fd, МГц'); ylabel('C_{ch1−ch0}, град');
    title('Офсет C от fd (x = брак): LTI-тест');
    subplot(2, 2, 3);
    hold on;
    for i = 1:numel(R)
        if ~strcmp(R(i).type, 'chirp'), continue; end
        if isfinite(R(i).fdMHz) && isfinite(R(i).tauNs(2))
            plot(R(i).fdMHz, R(i).tauNs(2), 'o', 'MarkerSize', 7);
        end
    end
    grid on; xlabel('fd, МГц'); ylabel('τ_{ch1−ch0}, нс');
    title('Задержка по наклону Δφ(f), от fd');
    subplot(2, 2, 4);
    hold on;
    for k = 2:nChMax
        tauS = []; tauC = [];
        for i = 1:numel(R)
            if strcmp(R(i).type, 'chirp') && isfinite(R(i).tauNs(k))
                tauS(end+1) = R(i).tauNs(k);  %#ok<AGROW>
                tauC(end+1) = R(i).corrTauNs(k); %#ok<AGROW>
            end
        end
        if ~isempty(tauS)
            plot(tauS, tauC, 'o', 'MarkerSize', 6);
        end
    end
    xl = 2;
    if ~isempty(G)
        allT = [G.tauNs, G.corrTauNs];
        xl = 1.2 * max(1, max(abs(allT(isfinite(allT)))));
    end
    plot([-xl xl], [-xl xl], 'k--');
    grid on; xlabel('τ по наклону Δφ(f), нс');
    ylabel('τ по пику корреляции, нс');
    title('Коррелятор против наклона (офсет коррелятором не виден)');

    fig2 = figure('Name', 'Офсеты по файлам', 'Color', 'w', 'Position', [80 80 1000 600]);
    subplot(2, 1, 1);
    hold on;
    for i = 1:numel(R)
        for k = 2:nChMax
            if strcmp(R(i).type, 'chirp') && isfinite(R(i).Cdeg(k))
                bar(i + (k-2)*0.25 - 0.25, R(i).Cdeg(k), 0.22);
            end
        end
    end
    grid on; ylabel('C_k, град');
    title('Офсеты C_k по файлам');
    subplot(2, 1, 2);
    hold on;
    for i = 1:numel(R)
        for k = 2:nChMax
            if strcmp(R(i).type, 'chirp') && isfinite(R(i).dphiStdDeg(k))
                plot(i, R(i).dphiStdDeg(k), 'o', 'MarkerSize', 5);
            end
        end
    end
    plot([0 numel(R)+1], [StdMax StdMax], 'r--');
    grid on; xlabel('файл (по порядку)'); ylabel('СКО по сегментам, град');
    title('Стабильность фазы по сегментам записи');

    if SavePng
        saveas(fig1, fullfile(DataDir, 'chirp_dphi_curves.png'));
        saveas(fig2, fullfile(DataDir, 'chirp_offsets.png'));
        fprintf('PNG сохранены в %s\n', DataDir);
    end
end

function s = circStdDeg_local(aDeg)
    v = exp(1i * aDeg * pi / 180);
    Rv = abs(sum(v)) / numel(v);
    if Rv >= 1
        s = 0;
    else
        s = sqrt(-2 * log(Rv)) * 180 / pi;
    end
end
