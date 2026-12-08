function run_chirp_tests()
%RUN_CHIRP_TESTS  Автотесты ЛЧМ-анализатора на синтетике с известной истиной.
%
%   RUN_CHIRP_TESTS   (запуск из папки matlab)
%
%   1) точность C_k и τ_k на хороших записях — в том числе дробный
%      (12_5) и отрицательный (-10, -3_5) fd, записи со сбросом пилы и
%      укороченную (4096 отсчётов, короче периода пилы — без сброса);
%   2) брак: запись с низким SNR и запись с плавающей фазой детектируются;
%   3) LTI-агрегация: офсет C стабилен по записям одной fc, разброс
%      сопоставим с шумом измерения;
%   4) «обычный коррелятор»: на чистой задержке видит τ, на
%      офсет-доминированных каналах — нет (объяснение P.S. про коррелятор);
%   5) регресс тонального пути: analyze_phase_diffs на старых testdata
%      воспроизводит таблицу из README.
%
%   Печатает PASS/FAIL по пунктам; при провале завершается ошибкой.
%   Совместимо с MATLAB и GNU Octave.

    thisDir = fileparts(mfilename('fullpath'));
    if isempty(thisDir), thisDir = pwd; end
    addpath(thisDir);
    nFail = 0;
    tolC = 0.5;      % град: допуск на офсет
    tolTau = 0.05;   % нс:  допуск на задержку

    %% --- набор «офсет + задержка» (реалистичная структура) ---------------
    td = fullfile(thisDir, '..', 'testdata_chirp');
    truth = make_chirp_testdata(td, 'Seed', 7);
    [R, G] = analyze_chirp_phase_diffs(struct('DataDir', td, 'MakeFigures', false));
    tC = truth(1).Cdeg;      % истина одинакова для всего набора
    tT = truth(1).tauNs;

    for j = 1:numel(truth)
        r = find(strcmp({R.file}, truth(j).file), 1);
        nFail = chk(~isempty(r), sprintf('%s: обработан', truth(j).file), nFail);
        if isempty(r), continue; end
        if strcmp(truth(j).kind, 'lowsnr')
            nFail = chk(R(r).snrDb < 20, sprintf('%s: низкий SNR помечен (%.1f дБ)', ...
                truth(j).file, R(r).snrDb), nFail);
            continue;
        end
        if strcmp(truth(j).kind, 'unstable')
            nFail = chk(max(R(r).dphiStdDeg(2:4)) > 1.0, ...
                sprintf('%s: плавающая фаза помечена (СКО %.2f° > 1°)', ...
                truth(j).file, max(R(r).dphiStdDeg(2:4))), nFail);
            continue;
        end
        for k = 2:4
            dC = wrap180_local(R(r).Cdeg(k) - tC(k));
            dT = R(r).tauNs(k) - tT(k);
            nFail = chk(abs(dC) < tolC, sprintf('%s ch%d: C=%+8.2f°, истина %+7.1f°, откл %.3f°', ...
                truth(j).file, k-1, R(r).Cdeg(k), tC(k), dC), nFail);
            nFail = chk(abs(dT) < tolTau, sprintf('%s ch%d: τ=%+7.3f нс, истина %+5.1f, откл %.4f', ...
                truth(j).file, k-1, R(r).tauNs(k), tT(k), dT), nFail);
        end
        % сброс пилы: полные записи (163,84 мкс) перекрывают период 160 мкс
        % — сброс обязателен; укороченная ('short') запись — без сброса
        if truth(j).expectReset
            nFail = chk(R(r).hasReset, sprintf('%s: сброс пилы детектирован', ...
                truth(j).file), nFail);
        else
            nFail = chk(~R(r).hasReset, sprintf('%s: сброса нет (запись короче пилы)', ...
                truth(j).file), nFail);
        end
        % скорость перестройки: номинал по девиации записи (19/9,5 МГц)
        nomRate = truth(j).nomRateMHzPerMs;
        nFail = chk(abs(abs(R(r).rateMHzPerMs) - nomRate) / nomRate < 0.15, ...
            sprintf('%s: скорость %.1f МГц/мс (номинал %.1f)', ...
            truth(j).file, R(r).rateMHzPerMs, nomRate), nFail);
    end

    %% --- LTI-агрегация и коррелятор -----------------------------------------
    for jg = 1:numel(G)
        k = G(jg).ch + 1;
        nFail = chk(G(jg).Cstable, sprintf(['fc=%g ch%d: C стабилен ' ...
            '(разброс %.3f°, шум %.3f°)'], G(jg).fcMHz, G(jg).ch, ...
            G(jg).CscatterDeg, G(jg).noiseMedDeg), nFail);
        nFail = chk(abs(wrap180_local(G(jg).Cdeg - tC(k))) < tolC, ...
            sprintf('fc=%g ch%d: C ср.=%+.2f° (истина %+.1f°)', ...
            G(jg).fcMHz, G(jg).ch, G(jg).Cdeg, tC(k)), nFail);
        nFail = chk(abs(G(jg).tauNs - tT(k)) < tolTau, ...
            sprintf('fc=%g ch%d: τ ср.=%+.3f нс (истина %+.1f)', ...
            G(jg).fcMHz, G(jg).ch, G(jg).tauNs, tT(k)), nFail);
        % коррелятор не видит офсет: τ_corr ≈ 0 при суб-нс задержках
        nFail = chk(abs(G(jg).corrTauNs) < 5, ...
            sprintf('fc=%g ch%d: коррелятор %+.2f нс ≈ 0 — офсет им не виден', ...
            G(jg).fcMHz, G(jg).ch, G(jg).corrTauNs), nFail);
    end

    %% --- набор «чистая задержка»: коррелятор обязан её увидеть -------------
    tdD = fullfile(thisDir, '..', 'testdata_chirp_delay');
    if exist(tdD, 'dir'), rmdir(tdD, 's'); end
    truthD = make_chirp_testdata(tdD, 'Set', 'delay', 'Seed', 3);
    R2 = analyze_chirp_phase_diffs(struct('DataDir', tdD, 'MakeFigures', false));
    for j = 1:numel(truthD)
        if ~any(strcmp(truthD(j).kind, {'normal', 'reset', 'short'})), continue; end
        r = find(strcmp({R2.file}, truthD(j).file), 1);
        if isempty(r), continue; end
        for k = 2:4
            nFail = chk(abs(wrap180_local(R2(r).Cdeg(k))) < tolC, ...
                sprintf(['%s ch%d (чистая задержка): C=%+.2f° (истина 0°)'], ...
                truthD(j).file, k-1, R2(r).Cdeg(k)), nFail);
            dT = R2(r).tauNs(k) - truthD(j).tauNs(k);
            nFail = chk(abs(dT) < tolTau, ...
                sprintf('%s ch%d: τ=%+7.3f нс (истина %+5.1f)', ...
                truthD(j).file, k-1, R2(r).tauNs(k), truthD(j).tauNs(k)), nFail);
            dcorr = R2(r).corrTauNs(k) - truthD(j).tauNs(k);
            nFail = chk(abs(dcorr) < 5, ...
                sprintf('%s ch%d: коррелятор %+6.2f нс (истина %+5.1f)', ...
                truthD(j).file, k-1, R2(r).corrTauNs(k), truthD(j).tauNs(k)), nFail);
        end
    end
    rmdir(tdD, 's');

    %% --- регресс тонального пути (старые testdata, таблица README) ---------
    analyze_phase_diffs(struct('DataDir', fullfile(thisDir, '..', 'testdata'), ...
        'MakeFigures', false, 'SavePng', false));
    S = load(fullfile(thisDir, '..', 'testdata', 'phase_diff_results.mat'), 'R');
    Rt = S.R;
    ref = {   % файл -> [Δφ ch1, ch2, ch3], град (таблица README)
        'data_180921_900_10.bin',   [-49.3, -148.3,  43.6];
        'data_190914_1000_-5.bin',  [ 24.7,   74.2, 158.2];
        'data_180914_1000_10.bin',  [-49.3, -148.3,  43.6];
        };
    for jj = 1:size(ref, 1)
        r = find(strcmp({Rt.file}, ref{jj, 1}), 1);
        if isempty(r)
            nFail = chk(false, sprintf('регресс: %s не найден', ref{jj, 1}), nFail);
            continue;
        end
        d = max(abs(wrap180_local(Rt(r).dphiDeg(2:4).' - ref{jj, 2})));
        nFail = chk(d < 0.5, sprintf('регресс %s: Δφ совпали (max откл %.2f°)', ...
            ref{jj, 1}, d), nFail);
    end
    % чистка артефактов тонального прогона из testdata
    artifacts = {'phase_diff_results.csv', 'phase_diff_calibration.csv', ...
                 'phase_diff_results.mat'};
    for a = 1:numel(artifacts)
        f = fullfile(thisDir, '..', 'testdata', artifacts{a});
        if exist(f, 'file'), delete(f); end
    end

    fprintf('\n=== ИТОГ: провалов %d ===\n', nFail);
    if nFail > 0
        error('run_chirp_tests:failed', 'Провалено проверок: %d', nFail);
    end
end

function nFail = chk(cond, msg, nFail)
    %CHK  Одна проверка: печать и подсчёт.
    if cond
        fprintf('PASS  %s\n', msg);
    else
        fprintf('FAIL  %s\n', msg);
        nFail = nFail + 1;
    end
end

function y = wrap180_local(x)
    y = mod(x + 180, 360) - 180;
end
