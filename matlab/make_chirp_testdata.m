function truth = make_chirp_testdata(outDir, varargin)
%MAKE_CHIRP_TESTDATA  Синтетические ЛЧМ-записи для проверки анализатора.
%
%   TRUTH = MAKE_CHIRP_TESTDATA('testdata_chirp')
%   TRUTH = MAKE_CHIRP_TESTDATA('testdata_chirp', 'Set', 'offset', 'Seed', 7)
%
%   Генерирует файлы data_<DDMMHH>_<f>_<fd>.bin формата PLNGIQ v1 с ЛЧМ:
%   ЧМ пилообразным напряжением (Pos Ramp), период пилы 0,16 мс, девиация
%   19 МГц при fc >= 1000 МГц и 9,5 МГц при fc < 1000 МГц (как у прибора).
%   fs = 50 МГц, 8192 отсчёта = 163,84 мкс — запись длиннее периода пилы,
%   сброс гарантирован в каждой записи, его позиция задаётся t0 (как у
%   несинхронизированного захвата). Одна запись укорочена до 4096 отсчётов
%   (81,92 мкс < периода пилы — сброса нет) для проверки пути без сброса.
%   Имена — нейминг v3: дробный fd через подчёркивание
%   (12_5 = +12,5 МГц; -3_5 = −3,5 МГц).
%
%   Каналы: x_k(t) = A_k·exp(j·C_k)·s(t − τ_k) + шум_k — линейный тракт
%   «офсет + задержка» с ИЗВЕСТНЫМИ параметрами (возвращаются в TRUTH):
%     Set='offset' (по умолчанию) — реалистичная структура реальных
%       данных: офсеты большие, задержки суб-наносекундные:
%       τ = [0, 0.8, 1.3, 2.1] нс; C = [0, 137.5, −84.2, 44.9]°;
%     Set='delay' — чистые задержки (как старые тональные testdata):
%       τ = [0, 13.7, 41.2, 87.9] нс; C = 0.
%   Дополнительно: запись со сбросом пилы внутри, запись с низким SNR,
%   запись с плавающей фазой (аналог сбойных несущих 740/920).
%
%   Возврат TRUTH — по записи на файл: .file, .fcMHz, .fdMHz, .tauNs
%   (1×4, нс), .Cdeg (1×4, град), .kind, .devMHz (девиация записи),
%   .nomRateMHzPerMs (номинал скорости), .expectReset (есть ли сброс).
%
%   Совместимо с MATLAB и GNU Octave.

    %% --- параметры ---------------------------------------------------------
    if nargin < 1 || isempty(outDir), outDir = 'testdata_chirp'; end
    Set = 'offset'; Seed = 7; SNRGoodDb = 70; SNRLowDb = 5;    % полный SNR; на бин ~35 дБ (полоса ~2/5 полосы Найквиста)
    T = 0.16e-3;                                   % период пилы
    fs = 50e6; nS = 8192;                          % как у прибора (серии 0712)
    devFor = @(fc) 19e6 * (fc >= 1000) + 9.5e6 * (fc < 1000);  % девиация по fc
    for k = 1:2:numel(varargin)
        switch lower(varargin{k})
            case 'set',      Set = varargin{k+1};
            case 'seed',     Seed = varargin{k+1};
            case 'snrgooddb', SNRGoodDb = varargin{k+1};
            case 'snrlowdb',  SNRLowDb  = varargin{k+1};
            otherwise
                error('make_chirp_testdata:arg', 'Неизвестный параметр: %s', varargin{k});
        end
    end
    if strcmp(Set, 'delay')
        tauNs = [0, 13.7, 41.2, 87.9];             % нс
        Cdeg = [0, 0, 0, 0];
    else
        tauNs = [0, 0.8, 1.3, 2.1];                % нс
        Cdeg = [0, 137.5, -84.2, 44.9];
    end
    A = [1.00, 0.98, 1.01, 0.97];

    if ~exist(outDir, 'dir'), mkdir(outDir); end
    rng_local(Seed);

    %% --- сетка записей ------------------------------------------------------
    %  время     fc    fd(токен)  t0, мкс   вид
    recs = {
      '071210', 1000,  '-10',     0,        'normal'
      '071215', 1000,  '-3_5',    40,       'normal'
      '071220', 1000,  '5',       0,        'normal'
      '071225', 1000,  '12_5',    0,        'normal'
      '071230', 1000,  '12_5',    100,      'reset'      % сброс в середине (t=60 мкс)
      '071235', 1000,  '15',      0,        'normal'
      '071240',  900,  '5',       20,       'normal'     % fc<1000: девиация 9,5 МГц
      '071245',  900,  '12_5',    20,       'normal'
      '071250', 1000,  '5',       10,       'lowsnr'     % SNR ниже порога
      '071255', 1000,  '5',       30,       'unstable'   % плавает фаза
      '071257', 1000,  '7_5',     0,        'short'      % 4096 отсчётов: без сброса
      };
    nRec = size(recs, 1);
    truth = struct('file', {}, 'fcMHz', {}, 'fdMHz', {}, ...
                   'tauNs', {}, 'Cdeg', {}, 'kind', {});

    for i = 1:nRec
        tm = recs{i, 1}; fc = recs{i, 2}; fdTok = recs{i, 3};
        t0 = recs{i, 4} * 1e-6; kind = recs{i, 5};
        fd = str2double(strrep(fdTok, '_', '.'));
        snrDb = SNRLowDb * strcmp(kind, 'lowsnr') + SNRGoodDb * (1 - strcmp(kind, 'lowsnr'));
        nSRec = nS;
        if strcmp(kind, 'short'), nSRec = 4096; end   % короче периода пилы
        t = (0:nSRec-1).' / fs;
        devRec = devFor(fc);

        % общий ЛЧМ-сигнал; задержки каналов — ТОЧНЫЕ круговые (фазовый
        % множитель в частотной области): x_k = s(t − τ_k) без артефактов
        % численного интегрирования фазы, LTI-связь каналов точная
        s0 = chirp_gen(t, fd * 1e6, t0, devRec, T);   % fd -> Гц
        S0 = fft(s0);
        fNat = [0:floor(nS/2)-1, -floor(nS/2):-1].' * (fs / nS);   % порядок fft
        iq = zeros(4, nSRec);
        for k = 1:4
            xk = ifft(S0 .* exp(-1i * 2 * pi * fNat * (tauNs(k) * 1e-9))) ...
                 * (A(k) * exp(1i * Cdeg(k) * pi / 180));
            if strcmp(kind, 'unstable')
                % плавание фазы: дрейф ±(25…75)° по записи + блуждание
                drift = 25 * (2*(k-1) - 3) * (t ./ t(end));
                walk = [0; cumsum(randn(nS-1, 1))] * 0.4;
                xk = xk .* exp(1i * (drift + walk) * pi / 180);
            end
            iq(k, :) = xk.' + noise_local(nSRec, snrDb).';
        end
        fname = sprintf('data_%s_%g_%s.bin', tm, fc, fdTok);
        write_iq_capture_local(fullfile(outDir, fname), iq, fc*1e6, fs);

        expectReset = (t0 + nSRec / fs) > T;        % запись перекрывает сброс пилы
        truth(end+1) = struct('file', fname, 'fcMHz', fc, 'fdMHz', fd, ...
            'tauNs', tauNs, 'Cdeg', Cdeg, 'kind', kind, ...
            'devMHz', devRec / 1e6, 'nomRateMHzPerMs', devRec / 1e6 / 0.16, ...
            'expectReset', expectReset); %#ok<AGROW>
        fprintf('%s: fc=%g, fd=%+g МГц (%s), t0=%.1f мкс\n', ...
                fname, fc, fd, kind, t0*1e6);
    end
    fprintf('Записей: %d, папка: %s\n', numel(truth), outDir);
end

%% --- локальные функции --------------------------------------------------------
function s = chirp_gen(t, fd, t0, dev, T)
    %CHIRP_GEN  Отсчёты ЛЧМ s(t): мгновенная частота fd − dev/2 + dev·u/T,
    % u = mod(t + t0, T) (t0 — выравнивание захвата внутри периода пилы).
    % Фаза — накопленный интеграл (cumtrapz): непрерывна на сбросе пилы,
    % как у настоящего ЧМ-сигнала. Ссылка фазы общая для всех каналов,
    % поэтому на разности фаз каналов она не сказывается.
    u = mod(t + t0, T);
    foff = fd - dev/2 + dev * u ./ T;
    ph = 2 * pi * cumtrapz_local(foff) * (t(2) - t(1));   % ∫ f dt, рад
    s = exp(1i * ph);
end

function nz = noise_local(n, snrDb)
    %NOISE_LOCAL  Комплексный гауссов шум под заданный полный SNR, дБ
    % (средняя мощность сигнала принята за 1).
    nz = (randn(n, 1) + 1i * randn(n, 1)) * sqrt(0.5 / 10^(snrDb/10));
end

function y = cumtrapz_local(x)
    %CUMTRAPZ_LOCAL  Кумулятивный трапецеидальный интеграл (столбец).
    y = [0; cumsum((x(1:end-1) + x(2:end)) / 2)];
end

function write_iq_capture_local(fname, iq, fc, fs)
    %WRITE_IQ_CAPTURE_LOCAL  Запись формата PLNGIQ v1 (SC16 LE, 4 канала).
    [nCh, nS] = size(iq);
    fid = fopen(fname, 'w', 'l');
    if fid < 0
        error('make_chirp_testdata:open', 'Не удалось создать %s', fname);
    end
    fwrite(fid, uint8([double('PLNGIQ'), 0, 1]), 'uint8');   % магия 8 байт
    fwrite(fid, [1, 56, 1, nCh, nS, 1], 'uint32'); % версия, размеры, SC16
    fwrite(fid, [round(fc), round(fs), 0], 'uint64');
    fwrite(fid, 1, 'uint64');                      % frame_id
    fwrite(fid, 0, 'int64');                       % time_ns
    fwrite(fid, 0, 'uint64');                      % config_rev
    sc = round(iq * 8192);
    re = max(-32768, min(32767, round(real(sc))));
    im = max(-32768, min(32767, round(imag(sc))));
    for c = 1:nCh
        raw = zeros(2 * nS, 1);
        raw(1:2:end) = re(c, :).';
        raw(2:2:end) = im(c, :).';
        fwrite(fid, raw, 'int16');   % явная точность: без неё Octave пишет байты
    end
    fclose(fid);
end

function rng_local(seed)
    %RNG_LOCAL  Детерминированный ГПСЧ (MATLAB rng / Octave rand+randn).
    try
        rng(seed, 'twister');
    catch
        rand('seed', seed);
        randn('seed', seed);
    end
end
