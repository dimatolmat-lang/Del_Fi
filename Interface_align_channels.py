# -*- coding: utf-8 -*-
"""Интерфейс взаимодействия с функцией align_channels
(выравнивание фаз каналов ЗХ-записи по калибровочным коэффициентам).

По аналогии с kosmos/Interface.py (IDirectionFindingModule):

    object = IChannelAlignmentModule(configs)
    fc_grid = object.configure(coefficients, configs)   # разовая инициализация
    ...
    iq_aligned = object.infer(frame, fc=1000.0)         # выравнивание кадра

Здесь роль «весов» модели играют калибровочные коэффициенты
(Coefficient/cal_channels.json): сетка частот центра fc -> {C_deg, tau_ns}
относительно опорного канала; см. документацию align_channels.py.

configs — словарь параметров (все необязательны):
    coeff_dir : путь к папке Coefficient
                (по умолчанию — рядом с align_channels.py);
    fs_mhz    : частота дискретизации записей, МГц (по умолчанию 50.0);
    ref       : номер опорного канала (0 = первый канал файла)
                или None — самый стабильный канал из калибровки;
    fc        : частота центра записей по умолчанию, МГц; если не задана,
                её нужно передавать в infer(frame, fc=...).
"""

from collections.abc import Mapping, Sequence
from typing import Any

import numpy as np
from align_channels import (
    DEFAULT_COEFF_DIR,
    DEFAULT_FS_MHZ,
    align_channels,
    build_coefficients,
    load_coefficients,
)


class IChannelAlignmentModule:
    def __init__(self, configs: Mapping[str, Any]):
        self.coeff_dir = configs.get('coeff_dir', DEFAULT_COEFF_DIR)
        self.fs_mhz    = float(configs.get('fs_mhz', DEFAULT_FS_MHZ))
        self.ref       = configs.get('ref', None)
        self.fc        = configs.get('fc', None)

        self.cal       = None      # таблица коэффициентов после configure()
        self.last_info = None      # info последнего infer()

    def configure(
        self,
        coefficients: Any = None,
        configs: Mapping[str, Any] | None = None,
    ) -> np.ndarray:
        """
        Разовая инициализация. Загружает калибровочную таблицу
        коэффициентов (аналог весов модели), применяет configs и
        пересчитывает всё, что зависит только от конфигурации.

        coefficients: путь к папке Coefficient с cal_channels.json
            (None — взять coeff_dir из configs).

        Возвращает fc_grid — 1-D float64 массив частот центра
        калибровки, МГц, по возрастанию.
        """
        if configs is not None:
            self.coeff_dir = configs.get('coeff_dir', self.coeff_dir)
            self.fs_mhz    = float(configs.get('fs_mhz', self.fs_mhz))
            self.ref       = configs.get('ref', self.ref)
            self.fc        = configs.get('fc', self.fc)

        coeff_dir = self.coeff_dir if coefficients is None else coefficients
        self.coeff_dir = coeff_dir
        self.cal = load_coefficients(coeff_dir)

        return np.asarray(self.cal['fc_mhz'], dtype=np.float64)

    def calibrate(self, csv_paths: Sequence[str]) -> None:
        """
        Пересчитывает и сохраняет поправку по фазе каналов: собирает
        коэффициенты из CSV калибровочных (ЛЧМ) сеансов — выход
        analyze_chirp_phase_diffs — и перезагружает таблицу.
        """
        ref = 'auto' if self.ref is None else self.ref
        build_coefficients(list(csv_paths), out_dir=self.coeff_dir,
                           ref=ref, fs_mhz=self.fs_mhz)
        self.cal = load_coefficients(self.coeff_dir)

    def infer(self, frame: np.ndarray,
              fc: float | None = None) -> np.ndarray:
        """
        frame: complex128, shape (samples_per_channel, channel_count)
            или (channel_count, samples_per_channel) — как в
            align_channels; форма и ориентация результата совпадают
            с исходными.

        fc: частота центра кадра, МГц. None — берётся configs['fc'];
            если не задан ни там, ни здесь — ошибка.

        Возвращает iq_aligned — выровненную матрицу; подробную
        информацию о применённых коэффициентах (ref, C_deg, tau_ns,
        extrapolated, ...) см. в self.last_info.
        """
        if self.cal is None:
            raise RuntimeError('сначала вызовите configure()')
        fc_use = self.fc if fc is None else fc
        if fc_use is None:
            raise ValueError('не задана частота центра fc: передайте её '
                             'в infer(frame, fc=...) или configs["fc"]')

        iq_aligned, self.last_info = align_channels(
            frame, fc=fc_use, fs_mhz=self.fs_mhz,
            ref=self.ref, coeff_dir=self.coeff_dir)
        return iq_aligned


# import json
# with open('params.json', 'r', encoding='utf-8') as params_file:
#     params = json.load(params_file)
# frame = ...  # complex128 (8192, 4), например через read_capture из align_channels
#
# object = IChannelAlignmentModule(params)
#
# fc_grid = object.configure(None, params)
# iq_aligned = object.infer(frame, fc=1000.0)