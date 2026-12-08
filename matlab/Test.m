close all
clear all
clc

%% ============== НАСТРОЙКИ ==============
N_SAMPLES     = 2048;   % длина записи
DISPLAY_LEN   = 2048;
DISPLAY_START = 1;
SAVE_PNG = true;


%% ============== ПАРАМЕТРЫ ГРАФИКА ВОЛН ==============
VIEW_STYLE = 'overlay';   % 'overlay' - все каналы наложены на один axes
                          % 'stacked' - трассы со смещением (нагляднее,
                          %             когда каналы перекрываются)

%% ============== ПАРАМЕТРЫ СПЕКТРОГРАММЫ ==============
WIN_NAME    = 'hann';     % окно: 'hann' | 'hamming' | 'blackman'
                          %       'blackmanharris' | 'flattop' | 'kaiser'
                          %       'rect'
WIN_LEN     = 128;        % длина окна, отсчётов
OVERLAP_PCT = 50;         % перекрытие соседних сегментов, % длины окна
NFFT        = 256;        % размер БПФ (>= длины окна)
SPEC_MODE   = 'IQ';        % 'I_1'  - спектрограмма I_1-составляющей (0...FS/2)
                          % 'IQ' - комплексная (I_1+1j*Q), -FS/2...+FS/2

%% ============== ПАРАМЕТРЫ ГРАФИКА СПЕКТРА ==============
SPEC_AVG         = true;  % true  - усреднение по сегментам (Уэлч), спектр
                          %         чище; окно длиной WIN_LEN
                          % false - одиночный периодограмм: одно окно типа
                          %         WIN_NAME на весь показанный участок

%% ============== ПАРАМЕТРЫ КОРРЕЛЯЦИИ КАНАЛОВ ==============
CORR_MODE        = 'xcorr';  % 'xcorr'   - график взаимной корреляции
                             %             R(задержка) по одному окну
                             % 'sliding' - модуль коэффициента корреляции
                             %             (лаг 0) в скользящем окне,
                             %             график во времени
CORR_WIN_LEN     = 0;      % длина окна корреляции, отсчётов: 128, 256,
                             % 512, ...; [] или 0 - вся длина показанного
                             % участка (DISPLAY_LEN)
CORR_MAX_LAG     = [];       % 'xcorr': максимальная задержка на графике,
                             % отсчётов; [] - все лаги окна
                             % (-(N-1)...+(N-1))
CORR_OVERLAP_PCT = 100;       % 'sliding': перекрытие соседних окон,
                             % % длины окна
CORR_PAIRS       = [1 2 ];

%% ============== ПАРАМЕТРЫ ФАЗОВОГО СПЕКТРА ==============
PHASE_MODE        = 'IQ';   % 'I_1'  - только I_1-составляющая (0...FS/2)
                            % 'IQ' - комплексный I_1+1j*Q (-FS/2...+FS/2)
PHASE_SHOW_UNWRAP = true;   % true - развёрнутая фаза, false - в [-π, π]
PHASE_SHOW_FIT    = true;   % показать линейный фит (оценку задержки)
PHASE_MAX_FREQ    = [];     % |f|max для отображения, Гц; [] - весь диапазон


%% ============== ПАРАМЕТРЫ ГЕНЕРАЦИИ СИГНАЛА ==============
Fc = 3e6;
Fs = 50e6;
dt = 1:2048;
delt = 10;
t = dt*(1/Fs);

df = 19e6;
T = 160e-6;

mu = df/T;

iq_bsic(1,:) = exp(1i*2*pi*(Fc*t + (mu)/2*t.^2));
% iq_bsic(1,:) = exp(1i*2*pi*Fc*t);


iq0(1,:) = circshift(iq_bsic(1,:), 0);
iq0(2,:) = circshift(iq0(1,:), -delt);

fi = 2*pi*Fc*(delt*(1/Fs));

iq1(1,:) = circshift(iq_bsic(1,:), 0);
iq1(2,:) = iq1(1,:).*exp(1i*fi);

FS = Fs;
I_0 = real(iq0);
Q_0 = imag(iq0);

I_1 = real(iq1);
Q_1 = imag(iq1);

%% ============== ОКНО ПРОСМОТРА (контролируемая длина) ================
dLen   = min(max(DISPLAY_LEN, 1), N_SAMPLES);   % ограничение 1...8192
dStart = min(max(DISPLAY_START, 1), N_SAMPLES - dLen + 1);
dEnd   = dStart + dLen - 1;
idx    = dStart:dEnd;
t_ms   = (idx - 1) / FS * 1e3;                  % ось времени, мс

%% ==== ГРАФИК 1: I_1-составляющие всех 2-х каналов на одном графике =====
clr = [ 0.000 0.447 0.741;    % синий
        0.850 0.325 0.098];  % оранжевый

figure('Color', 'w', 'Position', [80 80 980 460]);
hold on; grid on; box on;


for ch = 1:2
    plot(t_ms, I_0(ch, idx), 'LineWidth', 1.1, ...
         'Color', clr(ch, :), 'DisplayName', sprintf('Канал %d', ch));
end
ylabel('I_1, уровень');

xlabel('Время, мс');
title(sprintf('I_1-составляющие 2-х каналов (временая задержка): отсчёты %d...%d (показано %d из %d)', ...
              dStart, dEnd, dLen, N_SAMPLES));
% xlim([t_ms(1) t_ms(end)]);
legend('Канал 1', 'Канал 2', 'Location', 'eastoutside');
%% ============== СОХРАНЕНИЕ ГРАФИКА ==============
if SAVE_PNG
    print(gcf, 'i_channels_4ch_tau.png', '-dpng', '-r150');
end

%% ==== ГРАФИК 1: I_1-составляющие всех 2-х каналов на одном графике =====

figure('Color', 'w', 'Position', [80 80 980 460]);
hold on; grid on; box on;

for ch = 1:2
    plot(t_ms, I_1(ch, idx), 'LineWidth', 1.1, ...
         'Color', clr(ch, :), 'DisplayName', sprintf('Канал %d', ch));
end
ylabel('I_1, уровень');

xlabel('Время, мс');
title(sprintf('I_1-составляющие 2-х каналов (фазовый сдвиг): отсчёты %d...%d (показано %d из %d)', ...
              dStart, dEnd, dLen, N_SAMPLES));
legend('Канал 1', 'Канал 2', 'Location', 'eastoutside');

%% ============== СОХРАНЕНИЕ ГРАФИКА ==============
if SAVE_PNG
    print(gcf, 'i_channels_4ch_fi.png', '-dpng', '-r150');
end

%% ============ СПЕКТР ВСЕХ 4-Х КАНАЛОВ (окна) ================
% Спектр считается по тому же отображаемому участку (DISPLAY_LEN/START):
% окно типа WIN_NAME скользит по участку, спектры сегментов усредняются
% (метод Уэлча); при SPEC_AVG=false - одиночный периодограмм по одному окну.
if SPEC_AVG
    win_spec = make_window(WIN_NAME, WIN_LEN);
    if WIN_LEN > dLen
        warning('WIN_LEN (%d) больше показа (%d): окно уменьшено.', ...
                WIN_LEN, dLen);
        WIN_LEN = dLen;
        win_spec     = make_window(WIN_NAME, WIN_LEN);
    end
    nover_spec = min(round(WIN_LEN * OVERLAP_PCT / 100), ...
                     WIN_LEN - 1);
    nfft_spec  = NFFT;
    if nfft_spec < WIN_LEN
        nfft_spec = 2^nextpow2(WIN_LEN);
        fprintf('NFFT увеличен до %d (должен быть >= длины окна %d).\n', ...
                nfft_spec, WIN_LEN);
    end
else
    % одиночный периодограмм: одно окно на весь показанный участок
    win_spec   = make_window(WIN_NAME, dLen);
    nover_spec = 0;
    nfft_spec  = 2^nextpow2(dLen);          % БПФ не короче окна
end


% _________ расчёт спектра всех каналов для временого сдвига ________
A_cell = cell(1, 2);  F_sp = [];  nSeg = 0;
for ch = 1:2
    if strcmpi(SPEC_MODE, 'IQ')
        seg = I_0(ch, idx) + 1j * Q_0(ch, idx);    % комплексная запись
    else
        seg = I_1(ch, idx);                      % только I_1-составляющая
    end
    [A_cell{ch}, F_sp, nSeg] = welch_spectrum(seg, win_spec, nover_spec, ...
                                              nfft_spec, FS);
end
fprintf('Спектр: окно %s (N=%d), сегментов=%d, БПФ=%d, разрешение %.4g Гц\n', ...
        WIN_NAME, numel(win_spec), nSeg, nfft_spec, FS/nfft_spec);

% общий диапазон dB (как у спектрограмм - не более 90 дБ на экране)
gMax = max(A_cell{1}(:));
gMin = min(A_cell{1}(:));
for ch = 2:2
    gMax = max(gMax, max(A_cell{ch}(:)));
    gMin = min(gMin, min(A_cell{ch}(:)));
end
gMin = max(gMin, gMax - 90);

figure('Color', 'w', 'Position', [80 80 980 460]);
hold on; grid on; box on;
for ch = 1:2
    plot(F_sp / 1e3, A_cell{ch}, 'LineWidth', 1.1, ...
         'Color', clr(ch, :), 'DisplayName', sprintf('Канал %d', ch));
end
xlabel('Частота, кГц');
ylabel('Амплитуда, дБ');
title(sprintf('Спектр 2-х каналов (окно %s, сегментов %d): отсчёты %d...%d', ...
              WIN_NAME, nSeg, dStart, dEnd));
ylim([gMin, gMax + 5]);
if strcmpi(SPEC_MODE, 'IQ')
    xlim([-FS/2, FS/2] / 1e3);
else
    xlim([0, FS/2] / 1e3);
end
legend('Канал 1', 'Канал 2', 'Location', 'southwest');

if SAVE_PNG
    print(gcf, 'spectrum_4ch_tau.png', '-dpng', '-r150');
end

% _________ расчёт спектра всех каналов для фазового сдвига ________
A_cell = cell(1, 2);  F_sp = [];  nSeg = 0;
for ch = 1:2
    if strcmpi(SPEC_MODE, 'IQ')
        seg = I_1(ch, idx) + 1j * Q_1(ch, idx);    % комплексная запись
    else
        seg = I_1(ch, idx);                      % только I_1-составляющая
    end
    [A_cell{ch}, F_sp, nSeg] = welch_spectrum(seg, win_spec, nover_spec, ...
                                              nfft_spec, FS);
end
fprintf('Спектр: окно %s (N=%d), сегментов=%d, БПФ=%d, разрешение %.4g Гц\n', ...
        WIN_NAME, numel(win_spec), nSeg, nfft_spec, FS/nfft_spec);

% общий диапазон dB (как у спектрограмм - не более 90 дБ на экране)
gMax = max(A_cell{1}(:));
gMin = min(A_cell{1}(:));
for ch = 2:2
    gMax = max(gMax, max(A_cell{ch}(:)));
    gMin = min(gMin, min(A_cell{ch}(:)));
end
gMin = max(gMin, gMax - 90);

figure('Color', 'w', 'Position', [80 80 980 460]);
hold on; grid on; box on;
for ch = 1:2
    plot(F_sp / 1e3, A_cell{ch}, 'LineWidth', 1.1, ...
         'Color', clr(ch, :), 'DisplayName', sprintf('Канал %d', ch));
end
xlabel('Частота, кГц');
ylabel('Амплитуда, дБ');
title(sprintf('Спектр 2-х каналов (окно %s, сегментов %d): отсчёты %d...%d', ...
              WIN_NAME, nSeg, dStart, dEnd));
ylim([gMin, gMax + 5]);
if strcmpi(SPEC_MODE, 'IQ')
    xlim([-FS/2, FS/2] / 1e3);
else
    xlim([0, FS/2] / 1e3);
end
legend('Канал 1', 'Канал 2', 'Location', 'southwest');

if SAVE_PNG
    print(gcf, 'spectrum_4ch_fi.png', '-dpng', '-r150');
end

% %% ================= СПЕКТРОГРАММЫ (оконное ДПФ) =======================
% win = make_window(WIN_NAME, WIN_LEN);
% if WIN_LEN > dLen
%     warning('Длина окна (%d) больше показа (%d): окно уменьшено до %d.', ...
%             WIN_LEN, dLen, dLen);
%     WIN_LEN = dLen;
%     win     = make_window(WIN_NAME, WIN_LEN);
% end
% 
% noverlap = min(round(WIN_LEN * OVERLAP_PCT / 100), WIN_LEN - 1);
% if NFFT < WIN_LEN
%     NFFT = 2^nextpow2(WIN_LEN);
%     fprintf('NFFT увеличен до %d (должен быть >= длины окна %d).\n', ...
%             NFFT, WIN_LEN);
% end
% fprintf('Спектрограмма: окно %s (N=%d), перекрытие %d отн. (%d %%), БПФ=%d, ...\n', ...
%         WIN_NAME, WIN_LEN, noverlap, round(100*noverlap/WIN_LEN), NFFT);
% fprintf('  разрешение по частоте %.4g Гц, по времени %.4g мс\n', ...
%         FS/NFFT, 1e3*(WIN_LEN - noverlap)/FS);
% % расчёт STFT всех каналов
% S_cell = cell(1, 4);  F_v = [];  T_v = [];
% for ch = 1:4
%     if strcmpi(SPEC_MODE, 'IQ')
%         seg = I_1(ch, idx) + 1j * Q(ch, idx);    % комплексная запись
%     else
%         seg = I_1(ch, idx);                      % только I_1-составляющая
%     end
%     [S_cell{ch}, F_v, T_v] = stft_spectrogram(seg, win, noverlap, NFFT, FS);
% end
% 
% % общий диапазон dB (не более 90 дБ на экране)
% gMax = max(S_cell{1}(:));
% gMin = min(S_cell{1}(:));
% for ch = 2:4
%     gMax = max(gMax, max(S_cell{ch}(:)));
%     gMin = min(gMin, min(S_cell{ch}(:)));
% end
% gMin = max(gMin, gMax - 90);
% 
% figure('Color', 'w', 'Position', [80 80 1000 720]);
% for ch = 1:2
%     subplot(2, 2, ch);
%     imagesc(T_v * 1e3, F_v / 1e3, S_cell{ch});   % время: мс, частота: кГц
%     axis xy;
%     if exist('parula', 'file') ~= 0
%         colormap(parula);
%     else
%         colormap(jet);
%     end
%     colorbar;
%     caxis([gMin gMax]);
%     xlabel('Время, мс');
%     ylabel('Частота, кГц');
%     title(sprintf('Канал %d: окно %s, N=%d, перекрытие %d %%', ...
%           ch, WIN_NAME, WIN_LEN, round(100*noverlap/WIN_LEN)));
% end
% if exist('sgtitle', 'file') ~= 0
%     sgtitle(sprintf('Спектрограммы 4-х каналов (оконное ДПФ), режим "%s"', ...
%             upper(SPEC_MODE)));
% end
% 
% if SAVE_PNG
%     print(gcf, 'spectrograms_4ch.png', '-dpng', '-r150');
% end

%% =========== КОРРЕЛЯЦИЯ МЕЖДУ КАНАЛАМИ (1-2) ==============
% Нормированная взаимная корреляция комплексных сигналов каналов по
% показанному участку (DISPLAY_START/DISPLAY_LEN). Длина окна корреляции
% CORR_WIN_LEN задаётся отдельно: короткое окно отслеживает изменения
% во времени, длинное (вся запись) даёт менее шумную оценку.
% Без Signal Processing Toolbox; эквиваленты: xcorr(...,'coeff') и
% коэффициент корреляции в скользящем окне.

% _______________________ временая задержка ________
iqCorr = I_0(:, idx) + 1j * Q_0(:, idx);       % комплексные сигналы участка
nPairs = size(CORR_PAIRS, 1);
legTxt = cell(1, nPairs);
for p = 1:nPairs
    legTxt{p} = sprintf('Каналы %d-%d', CORR_PAIRS(p, 1), CORR_PAIRS(p, 2));
end

% длина окна корреляции: [] / 0 / >= длина показа -> весь показанный участок
if isempty(CORR_WIN_LEN) || CORR_WIN_LEN <= 0
    corrLen = dLen;
else
    corrLen = min(CORR_WIN_LEN, dLen);
    if CORR_WIN_LEN > dLen
        warning('CORR_WIN_LEN (%d) больше показа (%d): окно уменьшено до %d.', ...
                CORR_WIN_LEN, dLen, corrLen);
    end
end
fprintf('Корреляция: режим ''%s'', окно %d отсч. (%.4g мс), пар %d\n', ...
        CORR_MODE, corrLen, 1e3 * corrLen / FS, nPairs);

% ---------- функция взаимной корреляции R(задержка), одно окно ----------
% Окно берётся с начала показанного участка (сдвинуть окно можно
% через DISPLAY_START).
M = corrLen - 1;                                    % все лаги окна
if ~isempty(CORR_MAX_LAG) && CORR_MAX_LAG >= 0
    M = min(CORR_MAX_LAG, corrLen - 1);
end
R_cell = cell(1, nPairs);
for p = 1:nPairs
    a = iqCorr(CORR_PAIRS(p, 1), 1:corrLen);
    b = iqCorr(CORR_PAIRS(p, 2), 1:corrLen);
    [R_cell{p}, lags] = xcorr_norm(a, b, M);
    [Rpk, ipk]        = max(abs(R_cell{p}));
    fprintf('  Каналы %d-%d: |R(0)| = %.3f, max|R| = %.3f при задержке %+d отсч. (%+.4g мкс)\n', ...
            CORR_PAIRS(p, 1), CORR_PAIRS(p, 2), ...
            abs(R_cell{p}(lags == 0)), Rpk, lags(ipk), lags(ipk) / FS * 1e6);
end

figure('Color', 'w', 'Position', [80 80 980 460]);
hold on; grid on; box on;
for p = 1:nPairs
    plot(lags, abs(R_cell{p}), 'LineWidth', 1.1, ...
         'Color', clr(p, :), 'DisplayName', legTxt{p});
end
xlabel('Задержка, отсчётов (+: второй канал пары запаздывает)');
ylabel('|R|, нормир. взаимная корреляция');
title(sprintf(['Нормированная взаимная корреляция каналов (временная задержка): ', ...
               'окно %d отсч. (%.4g мс): отсчёты %d...%d'], ...
              corrLen, 1e3 * corrLen / FS, dStart, dStart + corrLen - 1));
xlim([-50 50]);
ylim([0 1.05]);
plot([0 0], ylim, 'k:', 'HandleVisibility', 'off'); % отметка лага 0
legend(legTxt, 'Location', 'eastoutside');

if SAVE_PNG
    print(gcf, 'xcorr_4ch_tau.png', '-dpng', '-r150');
end

% _______________________ фазовая задержка ________
iqCorr = I_1(:, idx) + 1j * Q_1(:, idx);       % комплексные сигналы участка
nPairs = size(CORR_PAIRS, 1);
legTxt = cell(1, nPairs);
for p = 1:nPairs
    legTxt{p} = sprintf('Каналы %d-%d', CORR_PAIRS(p, 1), CORR_PAIRS(p, 2));
end

% длина окна корреляции: [] / 0 / >= длина показа -> весь показанный участок
if isempty(CORR_WIN_LEN) || CORR_WIN_LEN <= 0
    corrLen = dLen;
else
    corrLen = min(CORR_WIN_LEN, dLen);
    if CORR_WIN_LEN > dLen
        warning('CORR_WIN_LEN (%d) больше показа (%d): окно уменьшено до %d.', ...
                CORR_WIN_LEN, dLen, corrLen);
    end
end
fprintf('Корреляция: режим ''%s'', окно %d отсч. (%.4g мс), пар %d\n', ...
        CORR_MODE, corrLen, 1e3 * corrLen / FS, nPairs);

% ---------- функция взаимной корреляции R(задержка), одно окно ----------
% Окно берётся с начала показанного участка (сдвинуть окно можно
% через DISPLAY_START).
M = corrLen - 1;                                    % все лаги окна
if ~isempty(CORR_MAX_LAG) && CORR_MAX_LAG >= 0
    M = min(CORR_MAX_LAG, corrLen - 1);
end
R_cell = cell(1, nPairs);
for p = 1:nPairs
    a = iqCorr(CORR_PAIRS(p, 1), 1:corrLen);
    b = iqCorr(CORR_PAIRS(p, 2), 1:corrLen);
    [R_cell{p}, lags] = xcorr_norm(a, b, M);
    [Rpk, ipk]        = max(abs(R_cell{p}));
    fprintf('  Каналы %d-%d: |R(0)| = %.3f, max|R| = %.3f при задержке %+d отсч. (%+.4g мкс)\n', ...
            CORR_PAIRS(p, 1), CORR_PAIRS(p, 2), ...
            abs(R_cell{p}(lags == 0)), Rpk, lags(ipk), lags(ipk) / FS * 1e6);
end

figure('Color', 'w', 'Position', [80 80 980 460]);
hold on; grid on; box on;
for p = 1:nPairs
    plot(lags, abs(R_cell{p}), 'LineWidth', 1.1, ...
         'Color', clr(p, :), 'DisplayName', legTxt{p});
end
xlabel('Задержка, отсчётов (+: второй канал пары запаздывает)');
ylabel('|R|, нормир. взаимная корреляция');
title(sprintf(['Нормированная взаимная корреляция каналов (фазовая задержка): ', ...
               'окно %d отсч. (%.4g мс): отсчёты %d...%d'], ...
              corrLen, 1e3 * corrLen / FS, dStart, dStart + corrLen - 1));
xlim([-50 50]);
ylim([0 1.05]);
plot([0 0], ylim, 'k:', 'HandleVisibility', 'off'); % отметка лага 0
legend(legTxt, 'Location', 'eastoutside');

if SAVE_PNG
    print(gcf, 'xcorr_4ch_fi.png', '-dpng', '-r150');
end

%% =========== РАЗНОСТЬ ФАЗ ПО КРОСС-СПЕКТРУ МЕЖДУ КАНАЛАМИ ===========
% ph(f) = unwrap(angle(X2(f) .* conj(X1(f))))
% Фаза кросс-спектра = разность фаз между каналами на каждой частоте.
% При задержке τ второго канала относительно первого:
%       ph(f) = -2π · f · τ,   dph/df = -2πτ
% Оценка задержки:  τ_est = -наклон / (2π).
% τ_est < 0  =>  канал 2 опережает канал 1.


% _______________________ временая задержка ________
x_phase = I_0(:, idx) + 1j * Q_0(:, idx);
halfF = floor(dLen/2) + 1;

fPos = (0:halfF-1).' * (FS / dLen);

figure('Color', 'w', 'Position', [80 80 980 460]);
hold on; grid on; box on;
infoLines = cell(1, nPairs);
for p = 1:nPairs
    ch1 = CORR_PAIRS(p, 1);
    ch2 = CORR_PAIRS(p, 2);
    x1 = x_phase(ch1, :);
    x2 = x_phase(ch2, :);

    X1 = fft(x1);
    X2 = fft(x2);
    cross = X2 .* conj(X1);
    mag   = abs(cross);

    % берём только положительные частоты (0...FS/2)
    ph_wrapped = angle(cross(1:halfF));
    ph_unwrap  = unwrap(ph_wrapped);
    mag_pos    = mag(1:halfF);

    plot(fPos / 1e3, ph_unwrap, 'LineWidth', 1.1, ...
         'Color', clr(p, :), 'DisplayName', legTxt{p});

    % фитим только бины с реальной энергией (исключаем шум)
    useBins = mag_pos > 1e-2 * max(mag_pos);
    if strcmpi(PHASE_MODE, 'IQ')   % если хотите ограничить полосу - см. ниже
        % (опционально) useBins = useBins & (fPos > 2e6) & (fPos < 23e6);
    end

    if PHASE_SHOW_FIT && sum(useBins) > 10
        pf      = polyfit(fPos(useBins), ph_unwrap(useBins), 1);
        tau_est = -pf(1) / (2*pi);
        infoLines{p} = sprintf('%s:  dφ/df = %.4g рад/Гц  →  τ ≈ %+.3f мкс', ...
                               legTxt{p}, pf(1), tau_est * 1e6);
    else
        infoLines{p} = legTxt{p};
    end
end

xlabel('Частота, кГц');
ylabel('Разность фаз (unwrap), рад');
title(sprintf(['Разность фаз по частоте (временная задержка) (кросс-спектр), ', ...
               'окно %d отсч. (%.3g мс)'], dLen, 1e3 * dLen / FS));
legend(legTxt, 'Location', 'eastoutside');

% ---- текстовые метки со значениями прямо на графике ----
xL = xlim; yL = ylim;
for p = 1:nPairs
    text(xL(1)+0.02*(xL(2)-xL(1)), yL(2)-p*0.06*(yL(2)-yL(1)), ...
         infoLines{p}, 'Color', clr(p,:), 'FontSize', 9, ...
         'FontWeight', 'bold', 'Interpreter', 'none');
    fprintf('  %s\n', infoLines{p});
end

if SAVE_PNG
    print(gcf, 'phase_spectrum_4ch_tau.png', '-dpng', '-r150');
end

% _______________________ фазовая задержка ________
x_phase = I_1(:, idx) + 1j * Q_1(:, idx);
halfF = floor(dLen/2) + 1;

fPos = (0:halfF-1).' * (FS / dLen);

figure('Color', 'w', 'Position', [80 80 980 460]);
hold on; grid on; box on;
infoLines = cell(1, nPairs);
for p = 1:nPairs
    ch1 = CORR_PAIRS(p, 1);
    ch2 = CORR_PAIRS(p, 2);
    x1 = x_phase(ch1, :);
    x2 = x_phase(ch2, :);

    X1 = fft(x1);
    X2 = fft(x2);
    cross = X2 .* conj(X1);
    mag   = abs(cross);

    % берём только положительные частоты (0...FS/2)
    ph_wrapped = angle(cross(1:halfF));
    ph_unwrap  = unwrap(ph_wrapped);
    mag_pos    = mag(1:halfF);

    plot(fPos / 1e3, ph_unwrap, 'LineWidth', 1.1, ...
         'Color', clr(p, :), 'DisplayName', legTxt{p});

    % фитим только бины с реальной энергией (исключаем шум)
    useBins = mag_pos > 1e-2 * max(mag_pos);
    if strcmpi(PHASE_MODE, 'IQ')   % если хотите ограничить полосу - см. ниже
        % (опционально) useBins = useBins & (fPos > 2e6) & (fPos < 23e6);
    end

    if PHASE_SHOW_FIT && sum(useBins) > 10
        pf      = polyfit(fPos(useBins), ph_unwrap(useBins), 1);
        tau_est = -pf(1) / (2*pi);
        infoLines{p} = sprintf('%s:  dφ/df = %.4g рад/Гц  →  τ ≈ %+.3f мкс', ...
                               legTxt{p}, pf(1), tau_est * 1e6);
    else
        infoLines{p} = legTxt{p};
    end
end

xlabel('Частота, кГц');
ylabel('Разность фаз (unwrap), рад');
title(sprintf(['Разность фаз по частоте (фазовая задержка) (кросс-спектр), ', ...
               'окно %d отсч. (%.3g мс)'], dLen, 1e3 * dLen / FS));
legend(legTxt, 'Location', 'eastoutside');

% ---- текстовые метки со значениями прямо на графике ----
xL = xlim; yL = ylim;
for p = 1:nPairs
    text(xL(1)+0.02*(xL(2)-xL(1)), yL(2)-p*0.06*(yL(2)-yL(1)), ...
         infoLines{p}, 'Color', clr(p,:), 'FontSize', 9, ...
         'FontWeight', 'bold', 'Interpreter', 'none');
    fprintf('  %s\n', infoLines{p});
end

if SAVE_PNG
    print(gcf, 'phase_spectrum_4ch_fi.png', '-dpng', '-r150');
end

%% ======================= ЛОКАЛЬНЫЕ ФУНКЦИИ ===========================
function w = make_window(name, N)
% ОКОННАЯ ФУНКЦИЯ (периодические определения - стандарт для спектрального
% анализа; совпадают с hann(N,'periodic') и т.п. из Signal Toolbox).
    n  = (0:N-1).';
    nm = lower(name);
    switch nm
        case 'hann'            % окно Ханна
            w = 0.5 * (1 - cos(2*pi*n/N));
        case 'hamming'         % окно Хэмминга
            w = 0.54 - 0.46 * cos(2*pi*n/N);
        case 'blackman'        % окно Блэкмана
            w = 0.42 - 0.50*cos(2*pi*n/N) + 0.08*cos(4*pi*n/N);
        case 'blackmanharris'  % окно Блэкмана-Харриса (4 слагаемых)
            w = 0.35875 - 0.48829*cos(2*pi*n/N) + 0.14128*cos(4*pi*n/N) ...
                - 0.01168*cos(6*pi*n/N);
        case 'flattop'         % окно с плоской вершиной (Flattop)
            w = 0.21557895 - 0.41663158*cos(2*pi*n/N) ...
                + 0.277263158*cos(4*pi*n/N) - 0.083578947*cos(6*pi*n/N) ...
                + 0.006947368*cos(8*pi*n/N);
        case 'kaiser'          % окно Кайзера (beta = 8)
            beta = 8;
            w = besseli0(beta * sqrt(max(0, 1 - (2*n/N - 1).^2))) / besseli0(beta);
        case 'rect'            % прямоугольное окно (без взвешивания)
            w = ones(N, 1);
        otherwise
            warning('Окно "%s" неизвестно - используется hann.', name);
            w = 0.5 * (1 - cos(2*pi*n/N));
    end
end

function [S_dB, F, T] = stft_spectrogram(x, win, noverlap, nfft, fs)
% ОКОННОЕ ДПФ (STFT) -> спектрограмма в дБ.
% Для вещественного x - односторонний спектр (0...fs/2),
% для комплексного x  - двусторонний (-fs/2...fs/2).
% Эквивалент в Signal Toolbox: [S,F,T] = spectrogram(x,win,noverlap,nfft,fs);
% нормировка: 2/sum(win) для вещественного x, 1/sum(win) для комплексного.
% x и win - векторы (строка ИЛИ столбец): приводятся к столбцу, иначе
% "строка .* столбец" в R2016b+ даёт матрицу N x N (неявное расширение).
    x   = x(:);              % сегмент -> столбец (защита от строки)
    win = win(:);            % окно -> столбец
    N   = numel(win);
    hop = N - noverlap;
    L   = numel(x);
    if hop < 1
        error('Перекрытие %d слишком велико для окна длиной %d.', noverlap, N);
    end
    nSeg = floor((L - N) / hop) + 1;
    if nSeg < 1
        error('Участок (%d отсч.) короче окна (%d отсч.): увеличьте DISPLAY_LEN или уменьшите WIN_LEN.', L, N);
    end
    half = floor(nfft/2) + 1;
    if isreal(x)
        scale = 2 / sum(win);        % односторонний спектр: удвоение пары ±f
        S = zeros(half, nSeg);
        for k = 1:nSeg
            i0 = (k-1) * hop;
            Xk = fft(x(i0+1 : i0+N) .* win, nfft);
            S(:, k) = abs(Xk(1:half)) * scale;
        end
        F = (0:half-1).' * (fs / nfft);
    else
        scale = 1 / sum(win);        % двусторонний спектр: без удвоения
        S = zeros(nfft, nSeg);
        for k = 1:nSeg
            i0 = (k-1) * hop;
            Xk = fftshift(fft(x(i0+1 : i0+N) .* win, nfft));
            S(:, k) = abs(Xk) * scale;
        end
        F = (-floor(nfft/2) : nfft-1-floor(nfft/2)).' * (fs / nfft);
    end
    S_dB = 20 * log10(S + eps);
    T    = (((0:nSeg-1) * hop) + (N-1)/2).' / fs;   % время центра окна
end

function [A_dB, F, nSeg] = welch_spectrum(x, win, noverlap, nfft, fs)
% СПЕКТР ЧЕРЕЗ ОКНА: усреднённый (Уэлч) или одиночный амплитудный спектр, дБ.
% Окно win скользит по x с перекрытием noverlap; спектры сегментов
% усредняются по мощности, результат переводится в амплитуду (дБ).
% Для вещественного x - односторонний спектр (0...fs/2), нормировка
% 2/sum(win) восстанавливает амплитуду гармоники (кроме DC и Найквиста);
% для комплексного x - двусторонний (-fs/2...fs/2), нормировка 1/sum(win).
% Одиночный периодограмм = одно окно на весь участок (noverlap = 0).
% Эквивалент в Signal Toolbox: [Pxx,F] = pwelch(x,win,noverlap,nfft,fs).
    win = win(:);
    N   = numel(win);
    hop = N - noverlap;
    L   = numel(x);
    if hop < 1
        error('Перекрытие %d слишком велико для окна длиной %d.', noverlap, N);
    end
    nSeg = floor((L - N) / hop) + 1;
    if nSeg < 1
        error('Участок (%d отсч.) короче окна (%d отсч.): увеличьте DISPLAY_LEN или уменьшите WIN_LEN.', L, N);
    end
    half = floor(nfft/2) + 1;
    if isreal(x)
        P = zeros(1, half);              % накопитель мощности |X|^2
        scale = 2 / sum(win);            % односторонний спектр: удвоение ±f
        for k = 1:nSeg
            i0 = (k-1) * hop;
            seg = x(i0+1 : i0+N);
            seg_w = seg .* win.';
            Xk = fft(seg_w, nfft);
            P  = P + abs(Xk(1:half)).^2;
        end
        F = (0:half-1).' * (fs / nfft);
    else
        P = zeros(1, nfft);              % накопитель мощности |X|^2
        scale = 1 / sum(win);            % двусторонний спектр: без удвоения
        for k = 1:nSeg
            i0 = (k-1) * hop;
            seg = x(i0+1 : i0+N);
            seg_w = seg .* win.';
            x_fft = fft(seg_w, nfft);
            Xk = fftshift(x_fft);
            P  = P + abs(Xk).^2;
        end
        F = (-floor(nfft/2) : nfft-1-floor(nfft/2)).' * (fs / nfft);
    end
    A_dB = 20 * log10(sqrt(P / nSeg) * scale + eps);
end

function [R, lags] = xcorr_norm(a, b, maxLag)
% НОРМИРОВАННАЯ ВЗАИМНАЯ КОРРЕЛЯЦИЯ (комплексная, через БПФ).
%   R(k) = sum_n conj(a(n)) * b(n+k) / sqrt(sum|a|^2 * sum|b|^2),
%   k = -maxLag ... +maxLag;  |R(k)| <= 1.
% lag > 0 означает, что сигнал b запаздывает относительно a (b(n) = a(n-k));
% |R(0)| - модуль коэффициента корреляции при совмещённых началах отсчётов.
% Без Signal Processing Toolbox; эквивалент xcorr(a, b, maxLag, 'coeff').
% a, b - векторы (строка ИЛИ столбец), длина может различаться.
    a = a(:).';                                     % -> строка
    b = b(:).';                                     % -> строка
    Lmin = min(numel(a), numel(b));
    if isempty(maxLag) || maxLag < 0
        maxLag = Lmin - 1;                          % все возможные лаги
    end
    maxLag = min(maxLag, Lmin - 1);
    Nfft = 2^nextpow2(numel(a) + numel(b) - 1);     % БПФ без круговых наложений
    r = ifft(fft(b, Nfft) .* conj(fft(a, Nfft)));   % r(m+1) -> лаг m >= 0
    % отрицательные лаги - в "хвосте" циклического результата:
    % r(Nfft-m+1) -> лаг -m
    R    = [r(Nfft-Lmin+2 : end), r(1 : Lmin)];     % лаги -(Lmin-1)...(Lmin-1)
    c0   = Lmin;                                    % позиция лага 0
    R    = R(c0-maxLag : c0+maxLag);                % лаги -maxLag...+maxLag
    lags = -maxLag : maxLag;
    R    = R / sqrt(sum(abs(a).^2) * sum(abs(b).^2));
end
