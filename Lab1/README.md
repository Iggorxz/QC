# Практикум 1: алгоритм Шора (варіант 3, N = 143)

Ігор Волошин, ФІ-52мн. Звіт: `report/report.pdf`.

## Встановлення
Потрібен Python 3.10+.
Використовується спільне середовище з кореня репозиторію:
```
cd ..
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
cd Lab1
```
Перевірено на Qiskit 2.6.3, Qiskit Aer 0.18.4, Python 3.13 (macOS, Apple M2, 8 ГБ RAM).

## Файли
| Файл | Що робить |
|---|---|
| `shor_core.py` | Оператори U (матриця перестановки або MCX), обернене КПФ / AQFT, стандартна 3n-схема, ланцюгові дроби, постобробка |
| `shor_opt.py` | Напівкласичне КПФ на n + 1 кубітах (Griffiths–Niu) з опційним AQFT |
| `task1_states.py` | Завдання 1(б): п'ять проміжних станів для N = 15, a = 7 |
| `task1_variant.py` | Завдання 1(в): N = 143, основи 10, 3, 4 (3n = 24 кубіти) |
| `task2_semiclassical.py` | Завдання 2(а): напівкласична схема для N = 143 |
| `task2_aqft.py` | Завдання 2(б): пошук мінімального k_max для AQFT |
| `task2_resources.py` | Завдання 2(в): таблиця кубітів, вентилів, CX, глибини, часу |
| `task3_point.py`, `task3_scaling.py` | Завдання 3: пошук максимального N (кожна точка — окремий процес, ліміт 15 хв) |
| `task3_plots.py` | Завдання 3: графіки часу та пам'яті |

Результати: `results/` (текст, JSONL), графіки: `figures/`.

## Запуск
Усі скрипти обмежують симулятор двома потоками. Важкі прогони краще запускати по одному.
```
../.venv/bin/python task1_states.py                 # кілька секунд
../.venv/bin/python task1_variant.py 4              # ~5 хв на кожну основу; без аргументів — усі три
../.venv/bin/python task2_semiclassical.py          # ~1.5 хв
../.venv/bin/python task2_aqft.py                   # ~15 хв
../.venv/bin/python task2_resources.py              # ~1 хв; з --time ще ~6 хв
../.venv/bin/python task3_scaling.py std 4 10       # ~25 хв
../.venv/bin/python task3_scaling.py semi 4 12      # ~5 хв (n = 13 потребує понад 8 ГБ RAM)
../.venv/bin/python task3_plots.py
```
Звіт: `cd report && latexmk -pdf report.tex`.

## Бібліотечний і власний код
З Qiskit використано лише базові будівельні блоки: `QuantumCircuit`, регістри,
стандартні вентилі (`h`, `x`, `p`, `cp`, `swap`, `mcx`, `measure`, `reset`, `if_test`),
`UnitaryGate`, `Statevector`, `transpile` (лише для підрахунку вентилів) і `AerSimulator`.
Побудову операторів U, обернене КПФ і AQFT, напівкласичну схему, ланцюгові дроби,
постобробку та експериментальні скрипти реалізовано власноруч.
Бібліотечні QFT, модульна арифметика та реалізації алгоритму Шора не використовувались.
