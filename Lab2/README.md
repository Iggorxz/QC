# Практикум 2: алгоритм Гровера (варіант 3)

Ігор Волошин, ФІ-52мн. Звіт: `report/report.pdf`.

f1(x) = ¬x1 ∧ (x1 ⊕ x2) ∧ (x2 ⊕ ¬x3) ∧ (x3 ⊕ x4),
f2(x) = (x1 ⊕ x2) ∧ (x2 ⊕ ¬x3) ∧ (x3 ⊕ x4).

## Встановлення
Використовується спільне середовище з кореня репозиторію:
```
cd ..
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
cd Lab2
```
Перевірено на Qiskit 2.6.3, Qiskit Aer 0.18.4, Python 3.13 (macOS, Apple M2, 8 ГБ RAM).

## Файли
| Файл | Що робить |
|---|---|
| `grover_core.py` | Генератор схеми Гровера: фазовий оракул через \|−⟩, дифузія, оборотні оракули (AND з XOR-множників, ланцюжок на n змінних), MCX у трьох режимах: без допоміжних кубітів, v-chain на CCX, v-chain на RCCX |
| `variant.py` | Предикати f1, f2 варіанта 3 |
| `bbht.py` | Алгоритм BBHT для невідомого M та пошук усіх розв'язків з виключенням знайдених |
| `task1_states.py` | Завдання 1(б): чотири проміжні стани для n = 3 |
| `task1_f1.py` | Завдання 1(в): P_succ(k) для f1, k = 0..5 |
| `task2_unknown_m.py` | Завдання 2(а): f2 при зайвих ітераціях і BBHT |
| `task2_mcz_table.py` | Завдання 2(б): таблиця декомпозицій MCZ для n = 4, 6, 8, 10 |
| `task3_point.py`, `task3_scaling.py` | Завдання 3: масштабування при M = 1 (кожна точка — окремий процес, ліміт 15 хв) |
| `task3_plots.py` | Завдання 3: графіки часу та пам'яті |

Результати: `results/`, графіки: `figures/`.

## Запуск
```
../.venv/bin/python task1_states.py        # кілька секунд
../.venv/bin/python task1_f1.py            # кілька секунд
../.venv/bin/python task2_unknown_m.py     # ~1 хв
../.venv/bin/python task2_mcz_table.py     # ~1 хв
../.venv/bin/python task3_scaling.py 3 30  # ~25 хв, зупиняється на першому перевищенні ліміту
../.venv/bin/python task3_plots.py
```
