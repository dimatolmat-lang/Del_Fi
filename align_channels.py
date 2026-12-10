# -*- coding: utf-8 -*-
"""Выравнивание фаз каналов ЗХ-записи по калибровочным коэффициентам.

Назначение: устранить систематическую разность фаз/задержек между каналами
прибора (фидеры, фильтры, тракты LO), измеренную на сеансах ЛЧМ-калибровки.
После выравнивания идентичный сигнал во всех каналах имеет ~нулевую
разность фаз (остаток = шум измерения, ~0.4-1.2 град для сеанса 071226).

Вход: матрица IQ (8192, 4) — отсчёты x каналы (или (4, 8192) — каналы x
отсчёты), комплексная; центральная частота fc в МГц.
Диапазон калибровки: 980-1200 МГц (сеанс 071226, 100 ЛЧМ-записей).

Модель разности фаз канала k относительно опорного (из анализатора
analyze_chirp_phase_diffs / fit_phase_model, согласовано с py-портом):
    dphi_k(f) = C_k - 0.36 * tau_k * f[МГц]   [град]
    (tau_k > 0: сигнал в канале k приходит ПОЗЖЕ опорного)
Компенсация (обратна измерению):
    X_k(f) <- X_k(f) * exp(-j*C_k + j*2*pi*tau_k*f)

Коэффициенты хранятся в папке Coefficient/ рядом со скриптом
(cal_channels.json): сетка fc -> {C_deg[3], tau_ns[3]} относительно опорного
канала; при fc между точками сетки — линейная интерполяция, вне диапазона —
линейная экстраполяция с флагом extrapolated=True.

Использование как функции:
    from align_channels import align_channels
    iq_al, info = align_channels(iq_8192x4, fc=1000.0)      # fc в МГц
    # iq_al имеет ту же форму и ориентацию, что и iq;
    # info['ref'] — номер опорного канала (0 = первый канал файла),
    # info['C_deg'], info['tau_ns'] — применённые коэффициенты,
    # info['extrapolated'] — True, если fc вне сетки калибровки.

CLI:
    python align_channels.py file.bin --fc 1000 -o aligned.bin
    python align_channels.py --build phase_diff_results_chirp.csv [ещё.csv]
        [--max-fd 12.5] [--mad-max 15]   (None отключает фильтр/отсечку)
    python align_channels.py --show
    python align_channels.py --selftest
"""

import json
import os
import struct
import sys
import time

import numpy as np

MODULE_DIR = os.path.dirname(os.path.abspath(__file__))
DEFAULT_COEFF_DIR = os.path.join(MODULE_DIR, 'Coefficient')
CAL_FILENAME = 'cal_channels.json'
MAGIC = b'PLNGIQ\x00\x01'          # "PLNGIQ\0\1" — как в read_iq_capture.m
MAGIC_LEGACY = b'PLNGIQ\x00\x00'   # старый писатель пакета (до 091226)
ADC_SCALE = 8192.0
K_DEG_PER_MHZ_PER_NS = 0.36      # dphi[град] = C - 0.36*tau[нс]*f[МГц]
DEFAULT_FS_MHZ = 50.0            # стандарт сеансов 0712 (из заголовка)


# ----------------------------------------------------------------------------
# чтение/запись записей (формат PLNGIQ v1, int16, каналы блоками)
# ----------------------------------------------------------------------------
def read_capture(path):
    """Читает .bin запись; возвращает (iq (n_ch, n_s) complex, meta)."""
    with open(path, 'rb') as f:
        magic = f.read(8)
        if magic not in (MAGIC, MAGIC_LEGACY):
            raise ValueError('%s: не запись PLNGIQ v1 (магика %r, жду %r)'
                             % (path, magic, MAGIC))
        ver, hs, nfr, nch, ns, fmt = struct.unpack('<6I', f.read(24))
        fc, fs, res = struct.unpack('<3Q', f.read(24))
        f.read(24)
        raw = np.fromfile(f, dtype=np.int16, count=2 * nch * ns).astype(np.float64)
    if raw.size != 2 * nch * ns:
        raise ValueError('%s: файл обрезан (ждём %d int16, есть %d)'
                         % (path, 2 * nch * ns, raw.size))
    iq = np.empty((nch, ns), dtype=np.complex128)
    for c in range(nch):
        blk = raw[2 * c * ns: 2 * (c + 1) * ns]
        iq[c] = (blk[0::2] + 1j * blk[1::2]) / ADC_SCALE
    meta = dict(fc=fc, fs=fs, ns=ns, nch=nch, ver=ver, hdr_size=hs)
    return iq, meta


def write_capture(path, iq, fc, fs):
    """Пишет .bin запись в том же формате (int16, масштаб 1/8192).

    fc и fs задаются в Гц (как в заголовке прибора и в read_iq_capture.m).
    """
    iq = np.asarray(iq)
    if iq.ndim != 2:
        raise ValueError('ожидаю матрицу 2D')
    nch, ns = iq.shape
    sc_re = np.clip(np.round(iq.real * ADC_SCALE), -32768, 32767).astype(np.int16)
    sc_im = np.clip(np.round(iq.imag * ADC_SCALE), -32768, 32767).astype(np.int16)
    with open(path, 'wb') as f:
        f.write(MAGIC)
        f.write(struct.pack('<6I', 1, 56, 1, nch, ns, 1))
        f.write(struct.pack('<3Q', int(round(fc)), int(round(fs)), 0))
        f.write(struct.pack('<Q', 1))
        f.write(struct.pack('<q', 0))
        f.write(struct.pack('<Q', 0))
        for c in range(nch):
            raw = np.empty(2 * ns, dtype=np.int16)
            raw[0::2] = sc_re[c]
            raw[1::2] = sc_im[c]
            raw.tofile(f)


# ----------------------------------------------------------------------------
# коэффициенты: загрузка, интерполяция, смена опоры
# ----------------------------------------------------------------------------
def load_coefficients(coeff_dir=None):
    """Загружает cal_channels.json; возвращает dict коэффициентов."""
    d = coeff_dir or DEFAULT_COEFF_DIR
    path = os.path.join(d, CAL_FILENAME)
    if not os.path.isfile(path):
        raise FileNotFoundError('нет файла коэффициентов %s\n'
                                'сначала соберите: python align_channels.py --build <csv>'
                                % path)
    with open(path, 'r', encoding='utf-8') as f:
        cal = json.load(f)
    for key in ('fc_mhz', 'C_deg', 'tau_ns', 'ref_channel'):
        if key not in cal:
            raise ValueError('%s: нет ключа %r' % (path, key))
    return cal


def _interp_extrap(x_grid, y_vals, x_q, wrap=False):
    """Линейная интерполяция с экстраполяцией краевыми сегментами.

    wrap=True — для углов: значения разворачиваются по кратчайшей дуге
    (соседние +179.6 и -179.8 — это непрерывный проход через ±180, а не
    скачок до 0). Возвращает (y(x_q), extrapolated).
    """
    x_grid = np.asarray(x_grid, float)
    y_vals = np.asarray(y_vals, float)
    if x_grid.size == 1:
        return float(y_vals[0]), True
    if wrap and x_grid.size > 1:
        y_u = np.empty_like(y_vals)
        y_u[0] = y_vals[0]
        for i in range(1, y_u.size):
            y_u[i] = y_u[i - 1] + _wrap180(y_vals[i] - y_u[i - 1])
        y_vals = y_u
    inside = (x_q >= x_grid[0]) and (x_q <= x_grid[-1])
    y = float(np.interp(x_q, x_grid, y_vals))
    if not inside:
        k0, k1 = (0, 1) if x_q < x_grid[0] else (x_grid.size - 2, x_grid.size - 1)
        slope = (y_vals[k1] - y_vals[k0]) / (x_grid[k1] - x_grid[k0])
        y = float(y_vals[k1] + slope * (x_q - x_grid[k1]))
    return y, not inside


def coefficients_at_fc(cal, fc_mhz, ref=None):
    """Коэффициенты для произвольного fc (интерполяция/экстраполяция).

    Возвращает dict: fc, ref, C_deg, tau_ns, extrapolated, mad_deg, n.
    C_deg/tau_ns — списки длиной n_ch_cal (все каналы, у опорного нули).
    """
    fc = float(fc_mhz)
    grid = np.asarray(cal['fc_mhz'], float)
    if grid.size < 1:
        raise ValueError('пустая сетка fc в калибровке')
    cal_ref = int(cal['ref_channel'])
    C_tab = np.asarray(cal['C_deg'], float)     # [n_fc][n_ch-1], пары vs cal_ref
    tau_tab = np.asarray(cal['tau_ns'], float)
    mad_tab = np.asarray(cal.get('C_mad_deg', np.zeros_like(C_tab)), float)
    n_ch_cal = C_tab.shape[1] + 1               # включая опорный

    extrap = False
    C = np.zeros(n_ch_cal)
    tau = np.zeros(n_ch_cal)
    mad = np.zeros(n_ch_cal)
    for k in range(n_ch_cal):
        if k == cal_ref:
            continue
        j = k if k < cal_ref else k - 1         # столбец пары k-vs-cal_ref
        C[k], e = _interp_extrap(grid, C_tab[:, j], fc, wrap=True)
        tau[k], e2 = _interp_extrap(grid, tau_tab[:, j], fc)
        mad[k], _ = _interp_extrap(grid, mad_tab[:, j], fc)
        extrap = extrap or e or e2

    out = dict(fc=fc, ref=cal_ref,
               C_deg=[float(_wrap180(v)) for v in C],   # в ветку ±180
               tau_ns=tau, extrapolated=extrap,
               mad_deg=mad, n_ch_cal=n_ch_cal)
    if ref is not None and int(ref) != cal_ref:
        out = rebase_coefficients(out, int(ref))
    return out


def rebase_coefficients(coeff, new_ref):
    """Перевыражает коэффициенты относительно другого опорного канала.

    C'_k = wrap(C_k - C_new), tau'_k = tau_k - tau_new (для всех k,
    включая старую опору; у новой опоры нули).
    """
    r = int(new_ref)
    C = np.array(coeff['C_deg'], float)
    tau = np.array(coeff['tau_ns'], float)
    if not (0 <= r < C.size):
        raise ValueError('опорный канал %d вне 0..%d' % (r, C.size - 1))
    C_new = np.mod(C - C[r] + 180.0, 360.0) - 180.0
    tau_new = tau - tau[r]
    C_new[r] = 0.0
    tau_new[r] = 0.0
    out = dict(coeff)
    out.update(ref=r, C_deg=C_new, tau_ns=tau_new)
    return out


# ----------------------------------------------------------------------------
# основная функция
# ----------------------------------------------------------------------------
def align_channels(iq, fc, fs_mhz=DEFAULT_FS_MHZ, ref=None, coeff_dir=None):
    """Выравнивает каналы записи относительно опорного (по умолчанию —
    самый стабильный канал из калибровки; смена опоры ничего не меняет
    физически: все попарные разности совпадают).

    Параметры
    ---------
    iq : complex ndarray (8192, 4) или (4, 8192)
        Матрица IQ. Столбцы/строки каналов определяются автоматически:
        если форма (N, 4) — каналы в столбцах; если (4, N) — в строках.
        Возвращается матрица той же формы и ориентации.
    fc : float
        Центральная частота записи, МГц (например 1000.0).
    fs_mhz : float
        Частота дискретизации, МГц. Стандарт сеансов 0712 = 50 МГц
        (значение по умолчанию); для записей с другой fs укажите явно.
    ref : int или None
        Номер опорного канала (0 = первый канал файла). None = канал,
        выбранный при сборке калибровки по стабильности.
    coeff_dir : путь к папке Coefficient (по умолчанию — рядом со скриптом).

    Возвращает
    -----------
    (iq_aligned, info) — выровненная матрица (та же форма) и словарь:
    ref, C_deg, tau_ns (применённые), extrapolated, mad_deg (ожидаемый
    остаток разности фаз, град), fc_grid, n_ch_cal.
    """
    iq = np.asarray(iq)
    if not np.iscomplexobj(iq):
        raise TypeError('iq должна быть комплексной матрицей IQ, получено %s'
                        % iq.dtype)
    if iq.ndim != 2:
        raise ValueError('ожидаю 2D матрицу, получено %dD' % iq.ndim)

    # ориентация: (N, 4) — каналы в столбцах; (4, N) — в строках
    if iq.shape[1] == 4 and iq.shape[0] != 4:
        rows_are_samples = True
        n_ch, n_s = iq.shape[1], iq.shape[0]
        iq_ch = iq.T
    elif iq.shape[0] == 4:
        rows_are_samples = False
        n_ch, n_s = iq.shape
        iq_ch = iq
    elif iq.shape[1] == 4:
        # квадрат 4x4: считаем строками-каналами (как в файлах записей)
        rows_are_samples = False
        n_ch, n_s = iq.shape
        iq_ch = iq
    else:
        raise ValueError('не вижу 4 каналов: форма %r (нужна (N,4) или (4,N))'
                         % (iq.shape,))

    cal = load_coefficients(coeff_dir)
    coeff = coefficients_at_fc(cal, fc, ref=ref)

    if n_ch < coeff['n_ch_cal']:
        # записей с меньшим числом каналов, чем откалибровано: правим что есть
        sys.stderr.write('внимание: каналов в записи %d, откалибровано %d — '
                         'правлю только первые %d\n'
                         % (n_ch, coeff['n_ch_cal'], n_ch))
    n_appl = min(n_ch, coeff['n_ch_cal'])
    C = np.zeros(n_ch)
    tau = np.zeros(n_ch)
    C[:n_appl] = coeff['C_deg'][:n_appl]
    tau[:n_appl] = coeff['tau_ns'][:n_appl]

    # компенсация в частотной области: exp(-jC + j*2*pi*tau*f)
    f_hz = np.fft.fftfreq(n_s, d=1.0 / (fs_mhz * 1e6))
    iq_al = iq_ch.copy()
    for k in range(n_ch):
        if C[k] == 0.0 and tau[k] == 0.0:
            continue
        ph = 1j * (np.deg2rad(-C[k]) + 2 * np.pi * tau[k] * 1e-9 * f_hz)
        iq_al[k] = np.fft.ifft(np.fft.fft(iq_ch[k]) * np.exp(ph))

    if coeff['extrapolated']:
        sys.stderr.write('внимание: fc=%.1f МГц вне сетки калибровки '
                         '[%.0f, %.0f] — коэффициенты экстраполированы\n'
                         % (fc, cal['fc_mhz'][0], cal['fc_mhz'][-1]))

    info = dict(ref=coeff['ref'], C_deg=C, tau_ns=tau,
                extrapolated=coeff['extrapolated'],
                mad_deg=np.concatenate([coeff['mad_deg'][:n_appl],
                                        np.zeros(n_ch - n_appl)]),
                fc_grid=list(map(float, cal['fc_mhz'])),
                n_ch_cal=coeff['n_ch_cal'], fs_mhz=fs_mhz)
    return (iq_al.T if rows_are_samples else iq_al), info


# ----------------------------------------------------------------------------
# сборка коэффициентов из CSV анализатора
# ----------------------------------------------------------------------------
def _wrap180(x):
    return np.mod(np.asarray(x, float) + 180.0, 360.0) - 180.0


def _channel_stability(C_rec):
    """Дисперсия фазы КАЖДОГО канала (включая опору файла) по записям.

    C_rec: массив (n_records, 3) — C_k vs опора файла за один fc.
    Уравнения: var(C_k) = s_k^2 + s_0^2 (опора входит в C_k);
    var(C_i - C_j) = s_i^2 + s_j^2 (опора сокращается).
    6 уравнений, 4 неизвестных -> МНК, отрицательные дисперсии = 0.
    Возвращает (sigma_deg[4], ok).
    """
    C_rec = np.asarray(C_rec, float)
    n = C_rec.shape[0]
    if n < 4:
        return np.full(4, np.nan), False
    cols = [C_rec[:, k] for k in range(3)]          # C_1, C_2, C_3 (vs ch0)
    v = {}
    for k in range(3):
        rel = _wrap180(cols[k] - cols[k][0])        # якорь = первая запись
        v[('c', k)] = np.var(rel - np.median(rel))
    for i, j in ((0, 1), (0, 2), (1, 2)):
        d = _wrap180(cols[i] - cols[j])
        rel = _wrap180(d - d[0])
        v[('d', i, j)] = np.var(rel - np.median(rel))
    # строки A: неизвестные s = [s0^2, s1^2, s2^2, s3^2]
    A, b = [], []
    for k in range(3):
        row = np.zeros(4); row[0] = 1; row[k + 1] = 1
        A.append(row); b.append(v[('c', k)])
    for i, j in ((0, 1), (0, 2), (1, 2)):
        row = np.zeros(4); row[i + 1] = 1; row[j + 1] = 1
        A.append(row); b.append(v[('d', i, j)])
    A = np.array(A); b = np.array(b)
    s2, *_ = np.linalg.lstsq(A, b, rcond=None)
    s2 = np.clip(s2, 0, None)
    return np.sqrt(s2), True


def build_coefficients(csv_paths, out_dir=DEFAULT_COEFF_DIR, ref='auto',
                       fs_mhz=DEFAULT_FS_MHZ, max_fd_mhz=12.5,
                       mad_max_deg=15.0, min_snr_db=20.0,
                       max_dphi_std_deg=None, spike_max_deg=60.0):
    """Собирает Coefficient/cal_channels.json из CSV анализатора.

    CSV — выход analyze_chirp_phase_diffs (файл с колонками fc_MHz,
    C_ch{k}_ch0_deg, tau_ch{k}_ch0_ns, type). Берутся строки type=chirp;
    по каждому fc — медианы C/tau, разброс (медианное абсолютное
    отклонение) и число записей. Несколько CSV объединяются (например,
    старая и новая сессии калибровки).

    max_fd_mhz: записи с |fd| больше этого отбрасываются (по умолчанию
    12,5). Обоснование — сеанс 091226: при |fd| >= 15 полоса ЧМ упирается
    в край ±fs/2 или заворачивается, и C смещается систематически
    (до −20° у пар с tau ~ 2 нс). None — не фильтровать.

    min_snr_db, max_dphi_std_deg: пер-записные критерии качества. По
    умолчанию только SNR >= 20 дБ (как SNRMin анализатора); критерий
    СКО фаз по сегментам анализатора (1 град) для сборки слишком строг
    (у хороших записей 1,5-4,6 град), поэтому по умолчанию выключен.
    None — не фильтровать.

    spike_max_deg: детектор выбросов сетки — точка fc исключается, если
    у какого-то канала C отклоняется от ОБОИХ соседей больше чем на
    spike_max_deg (по кратчайшей дуге, знаки разностей противоположны —
    «игла» на гладкой кривой). Ловит «согласованно-неверные» fc (низкий
    SNR, одинаковая ошибка фита во всех записях), к которым разброс
    MAD слеп. ПОДТВЕРЖДЁННАЯ игла (>= 3 записей и медианный MAD C
    <= 5 град) не отбрасывается: это воспроизводимая особенность
    тракта (например, fc=1000 — граница режимов девиации генератора,
    скачок C ~90 град в обеих сессиях). Итеративно. None — выключено.

    mad_max_deg: точки fc, у которых медианный по каналам MAD медиан C
    превышает порог (по умолчанию 15°), исключаются из сетки — это
    «мёртвые» fc (провалы генератора/тракта: SNR ~ 20 дБ, разброс C
    десятки градусов); между соседними точками работает интерполяция.
    Список с MAD сохраняется в JSON (excluded_fc). None — не отбрасывать.

    ref: 'auto' — опорным назначается самый стабильный канал (минимальная
    дисперсия фазы, оценённая из попарных разностей); либо номер 0..3.
    """
    import csv as _csv

    rows = []
    n_fd_drop = 0
    for p in csv_paths:
        with open(p, 'r', encoding='utf-8-sig') as f:
            for r in _csv.DictReader(f):
                if r.get('type') != 'chirp':
                    continue
                if max_fd_mhz is not None:
                    try:
                        fd = float(r.get('fd_MHz', 'nan'))
                    except (TypeError, ValueError):
                        fd = np.nan
                    if not np.isfinite(fd) or abs(fd) > max_fd_mhz:
                        n_fd_drop += 1
                        continue
                rows.append(r)
    if not rows:
        raise ValueError('в %s нет chirp-строк' % csv_paths)
    if n_fd_drop:
        print('фильтр |fd| <= %g: отброшено записей %d' % (max_fd_mhz, n_fd_drop))

    fcs = sorted({float(r['fc_MHz']) for r in rows})
    n_ch_max = 4
    per_fc = {fc: [] for fc in fcs}
    for r in rows:
        per_fc[float(r['fc_MHz'])].append(r)

    # медианы/разброс по каждому fc (пары vs канала 0 файла); запись
    # валидна для канала k, если числа конечны и качество по критериям
    # анализатора (SNR >= min_snr_db, СКО фазы сегментов <= max_dphi_std_deg)
    def _rec_ok(r, k):
        try:
            c = float(r['C_ch%d_ch0_deg' % k])
            t = float(r['tau_ch%d_ch0_ns' % k])
            s = float(r['dphi_std_ch%d_ch0_deg' % k])
            q = float(r['snr_dB'])
        except (KeyError, TypeError, ValueError):
            return False
        if not (np.isfinite(c) and np.isfinite(t) and np.isfinite(s)
                and np.isfinite(q)):
            return False
        if min_snr_db is not None and q < min_snr_db:
            return False
        if max_dphi_std_deg is not None and s > max_dphi_std_deg:
            return False
        return True

    C_med = np.full((len(fcs), n_ch_max - 1), np.nan)
    tau_med = np.full((len(fcs), n_ch_max - 1), np.nan)
    C_mad = np.full((len(fcs), n_ch_max - 1), np.nan)
    tau_mad = np.full((len(fcs), n_ch_max - 1), np.nan)
    C_rec_all = {}
    for i, fc in enumerate(fcs):
        rs = per_fc[fc]
        for k in range(1, n_ch_max):
            ok = [r for r in rs if _rec_ok(r, k)]
            if not ok:
                continue                     # канал неизмерим на этом fc
            C = np.array([float(r['C_ch%d_ch0_deg' % k]) for r in ok])
            tau = np.array([float(r['tau_ch%d_ch0_ns' % k]) for r in ok])
            # C завёрнуты в ±180: медиана/разброс по записям — относительно
            # якоря (первой записи), затем возврат в её ветку
            C_rel = _wrap180(C - C[0])
            C_med[i, k - 1] = C[0] + np.median(C_rel)
            tau_med[i, k - 1] = np.median(tau)
            C_mad[i, k - 1] = np.median(
                np.abs(_wrap180(C_rel - np.median(C_rel))))
            tau_mad[i, k - 1] = np.median(np.abs(tau - tau_med[i, k - 1]))
        # записи, валидные по ВСЕМ каналам — для оценки стабильности опоры
        ok_all = [r for r in rs
                  if all(_rec_ok(r, k) for k in range(1, n_ch_max))]
        C_rec_all[fc] = (np.array(
            [[float(r['C_ch%d_ch0_deg' % k]) for k in range(1, n_ch_max)]
             for r in ok_all]) if ok_all else np.full((0, n_ch_max - 1), np.nan))
        per_fc[fc] = {'rows': rs, 'n_ok_all': len(ok_all)}

    # точки в сетку: fc остаётся, только если все 3 канала измеримы, и
    # медианный по каналам MAD C <= mad_max_deg (мёртвые fc — провалы
    # SNR генератора/тракта, разброс C десятки градусов); между соседями
    # работает интерполяция (лучше мусорной медианы)
    excluded = []
    if len(fcs) > 2:
        keep = []
        for i in range(len(fcs)):
            if np.any(~np.isfinite(C_med[i])):
                excluded.append((float(fcs[i]), None, None))
            elif mad_max_deg is not None and np.median(C_mad[i]) > mad_max_deg:
                excluded.append((float(fcs[i]), float(np.median(C_mad[i])), None))
            else:
                keep.append(i)
        if excluded:
            n_nan = sum(1 for e in excluded if e[1] is None)
            fcs = [fcs[i] for i in keep]
            C_rec_all = {fc: C_rec_all[fc] for fc in fcs}
            per_fc = {fc: per_fc[fc] for fc in fcs}
            C_med, tau_med = C_med[keep], tau_med[keep]
            C_mad, tau_mad = C_mad[keep], tau_mad[keep]
            print('отброшено fc: %d (без валидных записей: %d; MAD C > %g: %d)'
                  ' -> %s' % (len(excluded), n_nan, mad_max_deg,
                              len(excluded) - n_nan,
                              ' '.join('%g' % e[0] for e in excluded)))

    # «иглы» на кривой C(fc): отклонение от обоих соседей больше порога
    # (по кратчайшей дуге, противоположные знаки). Подтверждённая игла
    # (n_ok_all >= 3 и медианный MAD C <= 5 град) — НЕ отбрасывается: это
    # воспроизводимая особенность тракта на данном fc (например, fc=1000 —
    # граница режимов девиации генератора 19/9,5 МГц, скачок ~90 град виден
    # в обеих сессиях). Неподтверждённая (мало записей/большой разброс) —
    # мусор, исключаем; между соседями работает интерполяция. Итеративно.
    if spike_max_deg is not None:
        for _ in range(10):
            n0 = len(fcs)
            drop = None
            worst = 0.0
            for i in range(1, n0 - 1):
                n_ok_fc = per_fc[fcs[i]]['n_ok_all']
                mmad = np.median(C_mad[i])
                if n_ok_fc >= 3 and (mmad <= 5.0 or not np.isfinite(mmad)):
                    continue                     # игла подтверждена — оставляем
                for k in range(n_ch_max - 1):
                    if not np.isfinite(C_med[i, k]):
                        continue
                    dl = _wrap180(C_med[i, k] - C_med[i - 1, k])
                    dr = _wrap180(C_med[i + 1, k] - C_med[i, k])
                    if abs(dl) > spike_max_deg and abs(dr) > spike_max_deg \
                            and dl * dr < 0:
                        mag = min(abs(dl), abs(dr))
                        if mag > worst:
                            worst, drop = mag, i
            if drop is None:
                break
            excluded.append((float(fcs[drop]), None, float(worst)))
            print('неподтверждённая игла: fc=%g исключён (отклонение %.0f '
                  'град от соседей, n=%d, MAD=%.1f)'
                  % (fcs[drop], worst, per_fc[fcs[drop]]['n_ok_all'],
                     np.nan_to_num(np.median(C_mad[drop]))))
            fcs.pop(drop)
            C_rec_all = {fc: C_rec_all[fc] for fc in fcs}
            per_fc = {fc: per_fc[fc] for fc in fcs}
            C_med = np.delete(C_med, drop, axis=0)
            tau_med = np.delete(tau_med, drop, axis=0)
            C_mad = np.delete(C_mad, drop, axis=0)
            tau_mad = np.delete(tau_mad, drop, axis=0)

    # стабильность каналов: дисперсии из попарных разностей C (опора исчезает)
    sums = np.zeros(4)
    cnt = np.zeros(4)
    n_ok = 0
    for fc in fcs:
        s, ok = _channel_stability(C_rec_all[fc])
        if ok:
            sums += s ** 2 * C_rec_all[fc].shape[0]
            cnt += C_rec_all[fc].shape[0]
            n_ok += 1
    sigma = np.where(cnt > 0, np.sqrt(sums / np.maximum(cnt, 1)), np.nan)
    if ref == 'auto':
        # опора — самый стабильный канал; при NaN — первый
        cand = np.where(np.isnan(sigma), np.inf, sigma)
        ref_ch = int(np.argmin(cand))
    else:
        ref_ch = int(ref)
    sig_txt = '/'.join('%.1f' % x if np.isfinite(x) else 'н/д'
                       for x in sigma)
    ref_txt = ('auto: минимальная дисперсия фазы по каналам 0-3 '
               '(%s град RMS, %d из %d fc-групп)'
               % (sig_txt, n_ok, len(fcs)))

    # перебазирование на выбранный опорный: C'_k = C_k - C_ref (пары k vs ref)
    def rebase_row(C_row, tau_row):
        C_new = np.zeros(n_ch_max)
        tau_new = np.zeros(n_ch_max)
        C_file = np.concatenate([[0.0], C_row])      # пары vs канала 0 файла
        tau_file = np.concatenate([[0.0], tau_row])
        for k in range(n_ch_max):
            C_new[k] = _wrap180(C_file[k] - C_file[ref_ch])
            tau_new[k] = tau_file[k] - tau_file[ref_ch]
        C_new[ref_ch] = 0.0
        tau_new[ref_ch] = 0.0
        # обратно к формату "пары vs ref" (без столбца опоры)
        keep = [k for k in range(n_ch_max) if k != ref_ch]
        return C_new[keep], tau_new[keep]

    C_out = np.zeros_like(C_med)
    tau_out = np.zeros_like(tau_med)
    for i in range(len(fcs)):
        C_out[i], tau_out[i] = rebase_row(C_med[i], tau_med[i])

    cal = {
        'version': 1,
        'created_utc': time.strftime('%Y-%m-%d %H:%M:%S'),
        'source': [os.path.basename(p) for p in csv_paths],
        'fs_mhz_default': float(fs_mhz),
        'units': {'fc': 'МГц', 'C': 'град', 'tau': 'нс',
                   'model': 'dphi_k(f) = C_k - 0.36*tau_k*f[МГц], tau>0 = позже'},
        'ref_channel': ref_ch,
        'ref_choice': ref_txt,
        'fc_mhz': [float(f) for f in fcs],
        'n_per_fc': [int(per_fc[fc]['n_ok_all']) for fc in fcs],
        'C_deg': [[float(x) for x in row] for row in C_out],
        'tau_ns': [[float(x) for x in row] for row in tau_out],
        'C_mad_deg': [[float(x) for x in row] for row in C_mad],
        'tau_mad_ns': [[float(x) for x in row] for row in tau_mad],
        'max_fd_mhz': (None if max_fd_mhz is None else float(max_fd_mhz)),
        'mad_max_deg': (None if mad_max_deg is None else float(mad_max_deg)),
        'excluded_fc': [{'fc_mhz': fc, 'c_mad_deg': m, 'spike_deg': s}
                     for fc, m, s in excluded],
    }
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, CAL_FILENAME)
    with open(path, 'w', encoding='utf-8') as f:
        json.dump(cal, f, ensure_ascii=False, indent=1)
    return cal, path


# ----------------------------------------------------------------------------
# самопроверка
# ----------------------------------------------------------------------------
def _selftest(coeff_dir=None):
    ok = True
    cal = load_coefficients(coeff_dir)
    rng = np.random.default_rng(20261208)
    fs = float(cal.get('fs_mhz_default', 50.0))
    n_s = 8192

    # синтетическая запись: ЛЧМ 118.75 МГц/мс + смещения из реальной калибровки
    fc_test = 1000.0
    coeff = coefficients_at_fc(cal, fc_test)
    C_t = np.array(coeff['C_deg'], float)
    tau_t = np.array(coeff['tau_ns'], float)
    t = np.arange(n_s) / (fs * 1e6)
    x0 = np.exp(2j * np.pi * (0.5 * 118.75e6 / 1e-3 * t ** 2)) \
        + 0.01 * (rng.standard_normal(n_s) + 1j * rng.standard_normal(n_s))
    f_hz = np.fft.fftfreq(n_s, 1 / (fs * 1e6))
    # смещения вводим во ВСЕ каналы (у опорного C'=0, tau'=0 -> H=1)
    iq = np.empty((4, n_s), dtype=complex)
    for k in range(4):
        H = np.exp(1j * np.deg2rad(C_t[k])) * np.exp(-2j * np.pi * tau_t[k] * 1e-9 * f_hz)
        iq[k] = np.fft.ifft(np.fft.fft(x0) * H)

    def mean_dphi(mat):
        """Средняя |dphi| по каналам 1-3 (мощностная оценка)."""
        res = []
        for k in range(1, 4):
            Z = np.fft.fft(mat[k]) * np.conj(np.fft.fft(mat[0]))
            band = np.abs(Z) > 0.5 * np.abs(Z).max()
            res.append(np.degrees(np.abs(np.angle(np.mean(Z[band])))))
        return res

    before = mean_dphi(iq)

    # 1) выравнивание (вход (4, 8192))
    iq_al, info = align_channels(iq, fc_test, fs_mhz=fs, coeff_dir=coeff_dir)
    after = mean_dphi(iq_al)
    print('тест 1 (вход (4,8192), fc=%.0f): |dphi| до %s -> после %s (град)'
          % (fc_test, np.round(before, 1), np.round(after, 4)))
    if max(after) > 1e-2:
        ok = False
        print('  ПРОВАЛ: остаток больше 0.01 град')

    # 2) вход (8192, 4) — та же запись, столбцы-каналы
    iq_al2, _ = align_channels(iq.T, fc_test, fs_mhz=fs, coeff_dir=coeff_dir)
    if iq_al2.shape != (n_s, 4):
        ok = False
        print('тест 2 ПРОВАЛ: форма %r, ждали (%d, 4)' % (iq_al2.shape, n_s))
    same = np.allclose(iq_al2.T, iq_al, atol=1e-9)
    print('тест 2 (вход (8192,4)): форма %r, совпадает с (4,8192): %s'
          % (iq_al2.shape, same))
    if not same:
        ok = False

    # 3) смена опорного канала: попарные разности не меняются
    iq_al3, info3 = align_channels(iq, fc_test, fs_mhz=fs, ref=2,
                                   coeff_dir=coeff_dir)
    d0 = mean_dphi(iq_al3)
    # при опоре ch2 выровненные каналы равны исходному сигналу канала 2:
    # проверим, что выровненный ch0 = исходный ch2 (с точностью до фазы 0)
    X2 = np.fft.fft(iq_al3[2])
    X0c = np.fft.fft(iq_al3[0])
    rel = np.abs(np.angle(np.mean(X2[np.abs(X2) > 0.5 * np.abs(X2).max()]
                                  * np.conj(X0c[np.abs(X2) > 0.5 * np.abs(X2).max()]))))
    print('тест 3 (опора ch2): |dphi| после %s град; ch2-vs-ch0 после: %.4f град'
          % (np.round(d0, 4), np.degrees(rel)))
    if max(d0) > 1e-2 or np.degrees(rel) > 1e-2:
        ok = False

    # 4) экстраполяция fc вне сетки — флаг
    fc_hi = float(max(cal['fc_mhz'])) + 100
    coef_ex = coefficients_at_fc(cal, fc_hi)
    print('тест 4 (fc=%.0f, вне сетки): extrapolated=%s' % (fc_hi, coef_ex['extrapolated']))
    if not coef_ex['extrapolated']:
        ok = False

    # 5) запись -> файл -> чтение: результат идентичен (в пределах int16)
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        p = os.path.join(td, 'a.bin')
        write_capture(p, iq_al, fc_test * 1e6, fs * 1e6)
        # байтовая совместимость с read_iq_capture.m: magic "PLNGIQ\0\1",
        # заголовок 56 байт, поля на своих местах
        with open(p, 'rb') as fbin:
            m = fbin.read(8)
            v, hs, nfr, nch_w, ns_w, sfmt = struct.unpack('<6I', fbin.read(24))
            fc_w, fs_w = struct.unpack('<2Q', fbin.read(16))[:2]
        if m != b'PLNGIQ\x00\x01' or v != 1 or hs != 56 or nfr != 1 \
                or nch_w != 4 or ns_w != 8192 or sfmt != 1 \
                or fc_w != int(round(fc_test * 1e6)) \
                or fs_w != int(round(fs * 1e6)):
            print('тест 5 (заголовок): НЕ СОВПАДАЕТ: magic=%r' % m)
            ok = False
        iq_rt, meta = read_capture(p)
        err = np.max(np.abs(iq_rt - iq_al))
        print('тест 5 (bin roundtrip): max|Δ| = %.2e (масштаб int16 1/8192)'
              % err)
        if err > 2.0 / ADC_SCALE:
            ok = False

    # 6) интерполяция C через границу ±180: соседи +179.6/-179.8 — это
    #    непрерывный проход через 180, а не скачок до 0
    cal_wrap = dict(cal)
    cal_wrap = dict(cal_wrap, fc_mhz=[100.0, 200.0],
                    C_deg=[[179.6, 5.0, -3.0], [-179.8, 7.0, -4.0]],
                    tau_ns=[[0.0, 1.0, 2.0], [0.0, 1.1, 2.2]],
                    C_mad_deg=[[1, 1, 1]] * 2, ref_channel=0)
    cw = coefficients_at_fc(cal_wrap, 150.0)['C_deg']
    print('тест 6 (wrap-интерполяция): C(150)=%s (ch1 должен быть ~±180)'
          % ['%.1f' % v for v in cw])
    if abs(_wrap180(cw[1] - 179.9)) > 1.0:
        ok = False

    print('САМОПРОВЕРКА: %s' % ('ПРОЙДЕНА' if ok else 'ПРОВАЛЕНА'))
    return ok


# ----------------------------------------------------------------------------
# CLI
# ----------------------------------------------------------------------------
def _main(argv):
    args = argv[1:]
    if not args:
        print(__doc__)
        return 0 if '--help' in ('-h',) else 0
    if '--selftest' in args:
        return 0 if _selftest() else 1
    if '--show' in args:
        cal = load_coefficients()
        print(json.dumps(cal, ensure_ascii=False, indent=1))
        return 0
    if '--build' in args:
        i = args.index('--build')
        known = ('--ref', '--coeff-dir', '--max-fd', '--mad-max')
        tail = args[i + 1:]
        csvs, j = [], 0
        while j < len(tail):
            if tail[j] in known:
                j += 2
                continue
            if not tail[j].startswith('--'):
                csvs.append(tail[j])
            j += 1
        ref = 'auto'
        if '--ref' in args:
            ref = int(args[args.index('--ref') + 1])
        out = DEFAULT_COEFF_DIR
        if '--coeff-dir' in args:
            out = args[args.index('--coeff-dir') + 1]
        max_fd, mad_max = 12.5, 15.0
        if '--max-fd' in args:
            v = args[args.index('--max-fd') + 1]
            max_fd = None if v.lower() == 'none' else float(v)
        if '--mad-max' in args:
            v = args[args.index('--mad-max') + 1]
            mad_max = None if v.lower() == 'none' else float(v)
        cal, path = build_coefficients(csvs, out_dir=out, ref=ref,
                                       max_fd_mhz=max_fd, mad_max_deg=mad_max)
        print('коэффициенты записаны: %s' % path)
        print('fc: %s; опорный канал: %d' % (cal['fc_mhz'], cal['ref_channel']))
        print('выбор опоры: %s' % cal['ref_choice'])
        return 0

    # режим: выровнять файл
    inp = args[0]
    fc = None
    fs = None
    ref = None
    outp = None
    for j, a in enumerate(args):
        if a == '--fc':
            fc = float(args[j + 1])
        elif a == '--fs':
            fs = float(args[j + 1])
        elif a == '--ref':
            ref = int(args[j + 1])
        elif a in ('-o', '--out'):
            outp = args[j + 1]
    iq, meta = read_capture(inp)
    if fc is None:
        fc = meta['fc'] / 1e6          # из заголовка записи
    if fs is None:
        fs = meta['fs'] / 1e6
    iq_al, info = align_channels(iq, fc, fs_mhz=fs, ref=ref)
    if outp is None:
        base, _ = os.path.splitext(inp)
        outp = base + '_aligned.bin'
    if outp.endswith('.npy'):
        np.save(outp, iq_al.T if iq_al.shape[1] == 4 else iq_al)
    else:
        write_capture(outp, iq_al, fc * 1e6, fs * 1e6)
    print('выровнено: %s' % outp)
    print('  опорный канал: %d (0 = первый); fc=%.1f МГц, fs=%.1f МГц'
          % (info['ref'], fc, fs))
    print('  C_deg:  %s' % np.round(info['C_deg'], 2))
    print('  tau_ns: %s' % np.round(info['tau_ns'], 3))
    print('  ожидаемый остаток разности фаз: ~%s град (MAD по сессии)'
          % np.round(info['mad_deg'][1:4], 2))
    if info['extrapolated']:
        print('  ВНИМАНИЕ: fc вне сетки калибровки [%.0f, %.0f] — '
              'коэффициенты экстраполированы'
              % (min(info['fc_grid']), max(info['fc_grid'])))
    return 0


if __name__ == '__main__':
    sys.exit(_main(sys.argv))
