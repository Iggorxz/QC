# Практикум 3: протокол BB84 (варіант 3)

Ігор Волошин, ФІ-52мн. Звіт: `report/report.pdf`.

## Встановлення
Використовується спільне середовище з кореня репозиторію:
```
cd ..
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
cd Lab3
mkdir -p results figures
```
Перевірено на Qiskit 2.6.3, Qiskit Aer 0.18.4, Python 3.13 (macOS, Apple M2, 8 ГБ RAM).

## Файли
| Файл | Що робить |
|---|---|
| `bb84_core.py` | Схеми одного раунду (без атаки, перехоплення, CNOT), шум, просіювання, перевірка QBER, теоретичні формули |
| `variant.py` | Дані варіанта 3 |
| `task1_protocol.py` | Завдання 1(а, б): 12 раундів варіанта і випадковий сеанс |
| `task1_length.py` | Завдання 1(в): мінімальне N для ключа 256 бітів |
| `task2_attacks.py` | Завдання 2: обидві атаки та стани після CNOT |
| `task3_noise.py` | Завдання 3: шум, параметри варіанта, графік QBER(p_eve) |

Результати: `results/`, графіки: `figures/`.

## Запуск
Усі скрипти разом працюють менше хвилини.
```
../.venv/bin/python task1_protocol.py
../.venv/bin/python task1_length.py
../.venv/bin/python task2_attacks.py
../.venv/bin/python task3_noise.py
```
