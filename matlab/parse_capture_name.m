function nm = parse_capture_name(fname)
%PARSE_CAPTURE_NAME  Разбор имени файла записи data_<time>_<f>_<fd>[_v<N>].bin.
%
%   NM = PARSE_CAPTURE_NAME('data_071210_1000_12_5_v2.bin')
%
%   Поддерживаются нейминги всех версий:
%     v1: data_<DDMMHH>_<f>_<fd>.bin          fd целый, может быть со знаком;
%     v2: знак fd допускается и '+' и '-';
%     v3 (ЛЧМ): дробный fd, десятичный разделитель — ПОДЧЁРКИВАНИЕ:
%               data_071210_1000_12_5.bin  -> fd = +12.5 МГц,
%               data_071210_900_-3_5.bin   -> fd = -3.5 МГц.
%     v4 (повторные съёмки): необязательный хвост _v<N> — номер записи,
%               когда у нового файла совпали fc и fd с предыдущим:
%               data_071210_1000_12_5_v2.bin -> fd = +12.5 МГц, version = 2.
%               Без хвоста version = 1 (первая запись пары fc/fd).
%   Дробной может быть только последняя часть (fd); <f> — частота приёма,
%   МГц (целая). Все прочие подчёркивания после третьего поля относятся
%   к дробной части fd и склеиваются через точку (12_5, 12_50 -> 12.5).
%
%   Выход NM — структура:
%     .ok       — разобрано ли имя (false для чужих файлов);
%     .time     — строка <time> (как в имени, обычно DDMMHH);
%     .fcMHz    — частота приёма, МГц (double);
%     .fdMHz    — смещение, МГц, со знаком и дробной частью (double);
%     .fdToken  — строка fd как в имени (для сообщений);
%     .version  — номер повторной записи N из хвоста _v<N> (double);
%                 без хвоста равно 1;
%     .hasVersion — был ли в имени хвост _v<N> (logical).
%
%   Совместимо с MATLAB и GNU Octave.

    nm = struct('ok', false, 'time', '', 'fcMHz', NaN, 'fdMHz', NaN, ...
                'fdToken', '', 'version', 1, 'hasVersion', false);

    [p, fext] = fileparts(fname);
    if ~isempty(p)
        return                      % файл не в корне — имя не наше
    end
    tok = strsplit(fext, '_');      % {'data','071210','1000','12','5'} ...
    if numel(tok) < 4
        return
    end
    if ~strcmp(tok{1}, 'data')
        return
    end
    if ~isempty(regexp(tok{2}, '^\d+$', 'once'))
        nm.time = tok{2};
    else
        return
    end
    % <f>: целое (или дробное — на будущее) число со знаком
    if isempty(regexp(tok{3}, '^[+-]?\d+(\.\d+)?$', 'once'))
        return
    end
    fc = str2double(tok{3});
    if ~isfinite(fc)
        return
    end
    % Необязательный хвост _v<N> — номер повторной записи, когда у нового
    % файла совпали fc и fd (нейминг v4). Токен версии ПОСЛЕДНИЙ и начинается
    % с буквы 'v'; fd всегда числовой, поэтому конфликта нет. Отрезаем его до
    % разбора fd, иначе «12_5_v2» склеилось бы в некорректное «12.5.v2».
    version = 1;
    hasVersion = false;
    if numel(tok) >= 5 && ~isempty(regexp(tok{end}, '^[vV][0-9]+$', 'once'))
        version = str2double(tok{end}(2:end));
        hasVersion = true;
        tok(end) = [];                    % убираем токен версии из разбора fd
    end
    % <fd>: всё после третьего поля; подчёркивания = десятичные разряды
    fdToken = strjoin(tok(4:end), '_');
    fdStr = strjoin(tok(4:end), '.');
    if isempty(regexp(fdStr, '^[+-]?\d+(\.\d+)?$', 'once'))
        return                      % например, data_x_y.bin
    end
    fd = str2double(fdStr);
    if ~isfinite(fd)
        return
    end

    nm.ok = true;
    nm.fcMHz = fc;
    nm.fdMHz = fd;
    nm.fdToken = fdToken;
    nm.version = version;
    nm.hasVersion = hasVersion;
end
