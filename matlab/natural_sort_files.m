function files = natural_sort_files(files)
%NATURAL_SORT_FILES  Сортировка имён записей с числовым хвостом _v<N>.
%
%   FILES = NATURAL_SORT_FILES(C) сортирует ячейку имён C. Хвост версии
%   _v<N> (номер повторной записи при совпадении fc/fd — нейминг v4)
%   сравнивается ЧИСЛОВО: v2 раньше v10 (обычная строчная сортировка
%   даёт обратный порядок: «v10» < «v2», т.к. сравнение идёт по символам).
%
%   Имена БЕЗ хвоста _v<N> сортируются лексикографически, как прежде, а
%   файл без хвоста предшествует версиям той же записи (т.к. «.» < «_»).
%   Прочая часть имени (время, fc, fd) не затрагивается.
%
%   Пример:
%     natural_sort_files({'data_1_1000_5_v10.bin', ...
%                         'data_1_1000_5.bin', ...
%                         'data_1_1000_5_v2.bin'})
%     ans =
%       {'data_1_1000_5.bin'  'data_1_1000_5_v2.bin'  'data_1_1000_5_v10.bin'}
%
%   Совместимо с MATLAB и GNU Octave.

    n = numel(files);
    if n <= 1
        return;                      % уже отсортировано
    end
    keys = cell(n, 1);
    for i = 1:n
        keys{i} = version_pad_local(files{i});
    end
    [~, ord] = sort(keys);
    files = files(ord);
end

function k = version_pad_local(name)
%VERSION_PAD_LOCAL  Ключ сортировки: хвост _v<N> -> _v<N с нулями в разрядах>.
%   Ноль-заполнение до фиксированной ширины делает лексикографическое
%   сравнение ключей эквивалентным числовому comparison версий. Имя без
%   хвоста версии возвращается как есть.
    k = name;
    t = regexp(name, '^(.*_[vV])([0-9]+)(\.[Bb][Ii][Nn])$', 'tokens', 'once');
    if ~isempty(t)
        k = sprintf('%s%09d%s', t{1}, str2double(t{2}), t{3});
    end
end
