function res = estimate_chirp_phase(iq, fs, varargin)
%ESTIMATE_CHIRP_PHASE  Разность фаз каналов по ЛЧМ-записи (пила, ЧМ).
%
%   RES = ESTIMATE_CHIRP_PHASE(IQ, FS)
%   RES = ESTIMATE_CHIRP_PHASE(IQ, FS, 'SNRMin', 20, 'NSeg', 8, ...
%                              'DevMHz', 19, 'BandMinMHz', 0.5)
%
%   Сигнал: ЛЧМ, формируемая частотной модуляцией пилообразным напряжением
%   (Pos Ramp): мгновенная частота линейно растёт на DevMHz за период
%   пилы и сбрасывается. fs передаётся аргументом (из заголовка записи):
%   у серий 0712 это 50 МГц, 8192 отсчёта = 163,84 мкс — период пилы
%   0,16 мс покрывается целиком, поэтому сброс есть в каждой записи, и
%   его позиция зависит от взаимного положения захвата и пилы.
%   Для метода это не важно (см. ниже).
%
%   МЕТОД. Если каналы питаются одним сигналом через (почти) линейные
%   тракты, то X_k(f) = H_k(f)·X_0(f) для любой формы сигнала, и фаза
%   кросс-спектра arg[X_k·conj(X_0)](f) = φ_k − 2πf·τ_k — прямая по f:
%     • пересечение с f = 0  — офсет C_k на несущей fc (град);
%     • наклон               — задержка τ_k = −b/0.36, нс (f, МГц).
%   ЛЧМ обеспечивает энергию сразу во всей полосе девиации (±9,5 МГц
%   при девиации 19 МГц), поэтому ОДНА
%   запись даёт разность фаз Δφ(f) по всей полосе, а не в одной точке,
%   как тон. Тон — частный случай (полоса сжалась в один пик), поэтому
%   функция сама распознаёт тон и возвращает signalType='tone'.
%   «Обычный коррелятор» (позиция пика кросс-корреляции) видит только
%   задержку τ_k и НЕ видит офсет C_k: офсет не сдвигает пик. Для
%   сравнения функция считает и корреляционную оценку (corrTauNs).
%
%   Вход:
%     IQ — nChannels x nSamples (комплексные отсчёты каналов);
%     FS — частота дискретизации, Гц.
%   Пары имя-значение:
%     'SNRMin'     — порог SNR полосы (дБ на бин), ниже — «сигнал не
%                    обнаружен» (оценки всё равно считаются). 20.
%     'NSeg'       — число сегментов для оценки стабильности (8).
%     'DevMHz'     — номинальная девиация пилы, МГц (для детекции сброса
%                    и сверки скорости перестройки). 19 при fc >= 1000 МГц,
%                    9,5 ниже — выбирается драйвером по fc.
%     'BandMinMHz' — полоса уже этого значения — тон, не ЛЧМ. 0.5.
%
%   Выход RES:
%     .signalType  — 'chirp' | 'tone' | 'none';
%     .detected    — SNR >= SNRMin;
%     .snrDb       — SNR полосы (дБ на бин, средний по каналам);
%     .bandMinMHz / .bandMaxMHz / .bandCenterMHz — полоса ЛЧМ от fc
%                    (отрицательные частоты = ниже fc);
%     .rateMHzPerMs — скорость перестройки по STFT-гребню (знак = направление);
%     .hasReset, .resetFrac — есть ли сброс пилы в записи и его позиция;
%     .freqUsedMHz — центр полосы (совместимое имя);
%     .Cdeg, .tauNs, .residStdDeg, .dphiCenterDeg, .dphiStdDeg,
%     .corrTauNs, .corrPeakRatio — векторы nChannels x 1 (для канала 0 —
%                    нули/NaN: он опорный).
%
%   Совместимо с MATLAB и GNU Octave (без тулбоксов).

    %% --- разбор аргументов ------------------------------------------------
    SNRMin = 20; NSeg = 8; DevMHz = 19; BandMinMHz = 0.5;
    for k = 1:2:numel(varargin)
        name = varargin{k};
        if ~ischar(name) || k == numel(varargin)
            error('estimate_chirp_phase:arg', ...
                  'Пары имя-значение заданы неверно (позиция %d).', k);
        end
        val = varargin{k+1};
        switch lower(name)
            case 'snrmin',     SNRMin = val;
            case 'nseg',       NSeg = val;
            case 'devmhz',     DevMHz = val;
            case 'bandminmhz', BandMinMHz = val;
            otherwise
                error('estimate_chirp_phase:arg', 'Неизвестный параметр: %s', name);
        end
    end

    [nCh, nS] = size(iq);
    if nCh < 2
        error('estimate_chirp_phase:chans', 'Нужно не менее 2 каналов.');
    end

    nCh1 = nCh;   % векторы результатов
    res = struct('signalType', 'none', 'detected', false, 'snrDb', NaN, ...
                 'bandMinMHz', NaN, 'bandMaxMHz', NaN, 'bandCenterMHz', NaN, ...
                 'rateMHzPerMs', NaN, 'hasReset', false, 'resetFrac', NaN, ...
                 'freqUsedMHz', NaN, ...
                 'Cdeg', nan(nCh1, 1), 'tauNs', nan(nCh1, 1), ...
                 'residStdDeg', nan(nCh1, 1), 'dphiCenterDeg', nan(nCh1, 1), ...
                 'dphiStdDeg', nan(nCh1, 1), 'corrTauNs', nan(nCh1, 1), ...
                 'corrPeakRatio', nan(nCh1, 1), ...
                 'curveF', zeros(0, 1), 'curvePhi', zeros(0, nCh1));
    res.Cdeg(1) = 0; res.tauNs(1) = 0; res.dphiCenterDeg(1) = 0;
    res.residStdDeg(1) = 0; res.corrTauNs(1) = 0; res.corrPeakRatio(1) = 1;

    win  = hann_local(nS);
    fAx  = fftfreqs_local(nS, fs);        % столбец, fftshift (возрастание)
    binW = fs / nS / 1e6;                 % ширина бина, МГц

    %% --- полоса сигнала (по суммарному спектру всех каналов) ---------------
    Ssum = zeros(nS, 1);
    X = cell(nCh, 1);
    for c = 1:nCh
        X{c} = fftshift(fft(iq(c, :).' .* win));
        Ssum = Ssum + abs(X{c}).^2;
    end
    floorP = median(Ssum);
    if floorP <= 0
        return                                   % тишина
    end
    % порог: +9 дБ над шумом, но не ниже 30 дБ от пика полосы — иначе
    % френелевские юбки за краями ЛЧМ расширяют полосу на ~7 МГц
    mask = Ssum > max(8 * floorP, max(Ssum) / 1000);
    % самая длинная непрерывная серия бинов — полоса ЛЧМ
    d = diff([false; mask; false]);
    st = find(d == 1); en = find(d == -1) - 1;
    if isempty(st)
        return                                   % сигнала нет
    end
    [wRun, iRun] = max(en - st + 1);
    band = st(iRun) : en(iRun);
    fLo = fAx(band(1)) / 1e6;
    fHi = fAx(band(end)) / 1e6;
    fC  = (fLo + fHi) / 2;
    bandW = fHi - fLo;

    if bandW < BandMinMHz
        res.signalType = 'tone';                 % тон: см. estimate_tone_phase
        return
    end
    res.signalType = 'chirp';

    %% --- SNR полосы (на бин, среднее по каналам) ----------------------------
    snrCh = zeros(nCh, 1);
    for c = 1:nCh
        Sc = abs(X{c}).^2;
        noiseS = Sc; noiseS(band) = [];
        snrCh(c) = 10 * log10(mean(Sc(band)) / median(noiseS));
    end
    res.snrDb = mean(snrCh);
    res.detected = res.snrDb >= SNRMin;
    res.bandMinMHz = fLo; res.bandMaxMHz = fHi;
    res.bandCenterMHz = fC; res.freqUsedMHz = fC;

    %% --- скорость перестройки и сброс пилы (STFT-гребень канала 0) ----------
    [rate, hasReset, resetFrac] = chirp_rate_local(iq(1, :), fs, DevMHz);
    res.rateMHzPerMs = rate;
    res.hasReset = hasReset;
    res.resetFrac = resetFrac;

    %% --- кросс-спектр и линейный фит Δφ(f) по каждому каналу ----------------
    for k = 2:nCh
        Z = X{k} .* conj(X{1});
        Zb = Z(band);
        fb = fAx(band) / 1e6;                    % МГц, возрастание
        w = abs(Zb);
        phi = unwrap(angle(Zb)) * 180 / pi;      % град, развёрнутая

        % взвешенный фит прямой: phi = a + b·f
        sw = sqrt(w);
        A = [ones(size(fb)), fb] .* (sw * [1 1]);
        yv = phi .* sw;
        coef = A \ yv;
        a = coef(1); b = coef(2);

        res.Cdeg(k) = wrapdeg_local(a);          % офсет на fc (f = 0)
        res.tauNs(k) = -b / 0.36;                % задержка, нс
        res.dphiCenterDeg(k) = wrapdeg_local(a + b * fC);

        rres = phi - (a + b * fb);
        res.residStdDeg(k) = sqrt(sum(w .* rres.^2) / sum(w));

        % прореженная кривая Δφ(f) для графиков (все бины — в .mat драйвера)
        iidx = unique(round(linspace(1, numel(fb), min(150, numel(fb)))));
        if k == 2
            res.curveF = fb(iidx);
            res.curvePhi = nan(numel(iidx), nCh1);
        end
        res.curvePhi(:, k) = wrapdeg_local(phi(iidx));

        %% --- стабильность по сегментам записи -------------------------------
        nSeg = max(2, min(NSeg, floor(nS / 128)));
        L = floor(nS / nSeg);
        wseg = hann_local(L);
        delta = nan(1, nSeg);
        for s = 1:nSeg
            idx = (s-1)*L+1 : s*L;
            Xs0 = fftshift(fft(iq(1, idx).' .* wseg));
            Xsk = fftshift(fft(iq(k, idx).' .* wseg));
            Zs = Xsk .* conj(Xs0);
            fsAx = fftfreqs_local(L, fs) / 1e6;
            ms = abs(Zs) > max(abs(Zs)) / 100;   % под-полоса сегмента
            if nnz(ms) < 5, continue; end
            dseg = angle(Zs(ms)) * 180/pi - (a + b * fsAx(ms));
            v = exp(1i * dseg * pi / 180) .* abs(Zs(ms));
            delta(s) = angle(sum(v)) * 180 / pi; % отклонение от прямой
        end
        dd = delta(~isnan(delta));
        if numel(dd) >= 3
            res.dphiStdDeg(k) = circStdDeg(dd);
        else
            res.dphiStdDeg(k) = NaN;
        end

        %% --- «обычный коррелятор»: пик кросс-корреляции в полосе -------------
        Y = zeros(nS, 1);
        Y(band) = Z(band);                        % корреляция только по полосе
        rr = ifft(ifftshift(Y));
        ar = abs(rr);
        [pk, ipk] = max(ar);
        res.corrPeakRatio(k) = pk / median(ar);
        mfrac = 0;
        if ipk > 1 && ipk < nS
            am = ar(ipk-1); a0 = ar(ipk); ap = ar(ipk+1);
            den = am - 2*a0 + ap;
            if den < 0
                mfrac = 0.5 * (am - ap) / den;    % парабола, суб-отсчётная
            end
        end
        % положительный лаг = канал k опаздывает (x_k(n) = x_0(n − d));
        % r(1) соответствует нулевому лагу -> индекс минус один
        lag = ipk - 1 + mfrac;
        if lag > nS/2, lag = lag - nS; end        % отрицательные задержки
        res.corrTauNs(k) = lag / fs * 1e9;
    end
end

%% --- локальные функции ------------------------------------------------------
function [rate, hasReset, resetFrac] = chirp_rate_local(x, fs, DevMHz)
    %CHIRP_RATE_LOCAL  Скорость перестройки ЛЧМ по гребню STFT.
    % Возвращает rate, МГц/мс (со знаком), факт сброса пилы и позицию сброса
    % в доле записи. Гребень — пик спектра в окнах 128/32; фит устойчив к
    % окну со сбросом (выброс отбрасывается по невязке).
    nS = numel(x);
    nW = 128; hop = 32;
    w = hann_local(nW);
    fAxW = fftfreqs_local(nW, fs) / 1e6;
    m = floor((nS - nW) / hop);
    tUs = zeros(1, m);
    fRidge = zeros(1, m);
    for i = 1:m
        idx = (i-1)*hop+1 : (i-1)*hop+nW;
        S = abs(fftshift(fft(x(idx).' .* w)));
        [~, ip] = max(S);
        fp = fAxW(ip);
        if ip > 1 && ip < nW                       % параболическое уточнение
            am = S(ip-1); a0 = S(ip); ap = S(ip+1);
            den = am - 2*a0 + ap;
            if den < 0
                fp = fp + 0.5 * (am - ap) / den * (fs/nW/1e6);
            end
        end
        fRidge(i) = fp;
        tUs(i) = ((i-1)*hop + nW/2) / fs * 1e6;    % центр окна, мкс
    end
    % сброс пилы: скачок гребня на ~девиацию между соседними окнами
    hasReset = false; resetFrac = NaN;
    use = true(1, m);
    jump = [0, diff(fRidge)];
    jj = find(abs(jump) > 0.5 * DevMHz, 1);
    if ~isempty(jj)
        hasReset = true;
        resetFrac = tUs(jj) / (nS / fs * 1e6);
        % после сброса гребень продолжает другую пилу: фит только по
        % более длинному куску (до сброса или после)
        if jj - 1 >= m - jj + 1
            use = false(1, m); use(1:jj-1) = true;
        else
            use = false(1, m); use(jj:m) = true;
        end
    end
    % устойчивая прямая: выбросы (окно сброса) отбрасываются по невязке
    rate = NaN;
    for it = 1:3
        if nnz(use) < 8, return; end
        p = polyfit(tUs(use), fRidge(use), 1);     % МГц за мкс
        res = fRidge - polyval(p, tUs);
        bad = abs(res) > max(2, 5 * median(abs(res(use))));
        if ~any(bad & use), break; end
        use = use & ~bad;
    end
    rate = p(1) * 1e3;                             % МГц/мс
end

function w = hann_local(L)
    if L == 1
        w = 1;
    else
        w = 0.5 * (1 - cos(2*pi*(0:L-1)' / (L-1)));
    end
end

function f = fftfreqs_local(n, fs)
    f = (-floor(n/2) : ceil(n/2)-1)' * (fs / n);
end

function y = wrapdeg_local(x)
    y = mod(x + 180, 360) - 180;
end

function s = circStdDeg(aDeg)
    v = exp(1i * aDeg * pi / 180);
    R = abs(sum(v)) / numel(v);
    if R >= 1
        s = 0;
    else
        s = sqrt(-2 * log(R)) * 180 / pi;
    end
end
