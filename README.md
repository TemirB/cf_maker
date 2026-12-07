# cf_maker

Анализ трёхмерных двухчастичных корреляционных функций в LCMS: гауссовы фиты,
зависимости радиусов и λ от kT/быстроты, 1D/2D-проекции и сравнение зарядов.
Вход — ROOT-гистограммы `TH3D` или `TH3F`, выход — ROOT-файлы, графики и
машиночитаемые параметры и состояние запуска.

## Зависимости

- CMake ≥ 3.20, Make, компилятор C++17 (GCC или Clang).
- CERN ROOT с CMake-конфигурацией и Minuit2; окружение ROOT должно быть активно.
- OpenSSL (libcrypto) и подмодуль nlohmann/json, закреплённый в Git.
- Python ≥ 3.9 для лабораторной автоматизации и её тестов.
- Go для сборщика презентации и его тестов; для самого анализа Go не нужен.
- XeLaTeX и latexmk для PDF; Biber для текста и полных слайдов.
  [Зависимости PDF](docs/thesis/README.md).

```bash
git clone --recurse-submodules <URL-репозитория> cf_maker
cd cf_maker
# Если репозиторий уже склонирован:
git submodule update --init --recursive
# Для ROOT, установленного вне системных путей:
source /path/to/root/bin/thisroot.sh
```

## Сборка и проверки

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure
```

CTest запускает проверки ядра, входов, статистики, фитов, проекций, графиков,
resume и отказов, а также полный анализ сгенерированных Gaussian-данных.
При наличии Python и Go он также запускает тесты очереди/публикации и сборщика
презентации. Если интерпретатор отсутствует, CMake явно сообщает о пропуске.

Только приложение, без тестовых целей и генератора:

```bash
cmake -S . -B build-release -DCMAKE_BUILD_TYPE=Release \
  -DBUILD_TESTING=OFF -DCF_MAKER_BUILD_TOOLS=OFF
cmake --build build-release --parallel 4
cmake --install build-release --prefix /path/to/install
```

ASan/UBSan инструментирует все C++-цели, включая общую библиотеку и тесты:

```bash
cmake -S . -B build-sanitize -DCMAKE_BUILD_TYPE=Debug -DCF_MAKER_SANITIZE=ON
cmake --build build-sanitize --parallel 4
ctest --test-dir build-sanitize --output-on-failure
```

На macOS с Homebrew ROOT/TBB возможен сбой при завершении процесса в
`tbb::detail::r1::governor::release_resources()`. Для проверенного здесь окружения
нужна предварительная загрузка allocator TBB; библиотеки ROOT не инструментированы:

```bash
ASAN_OPTIONS=detect_leaks=0 UBSAN_OPTIONS=halt_on_error=1 \
DYLD_INSERT_LIBRARIES=/opt/homebrew/opt/tbb/lib/libtbbmalloc.dylib \
ctest --test-dir build-sanitize --output-on-failure
```

Make оборачивает те же команды: `make test`, `make sanitize-test`,
`make doctor`, `make format-check`, `make lint`. По умолчанию Make использует
`g++`, `JOBS=2`; другой компилятор задаётся явно: `make test CXX=clang++ JOBS=4`.
Для macOS-настройки clang-tidy см. [AGENTS.md](AGENTS.md).

## Запуск

Проверка без лабораторных данных:

```bash
./build/generate_gaussian input/gaussian
./build/main input/gaussian/config.json
# Или: make demo
```

Генератор не перезаписывает существующие входные файлы. Он создаёт данные с
известными радиусами и конфиг всех стадий; результат будет в `input/gaussian/results`.

Для реального расчёта отредактируйте пути в копии `config/kt.json` или
`config/y.json`, затем передайте её приложению:

```bash
./build/main /path/to/config.json
# Или: make run CONFIG=/path/to/config.json
```

Конфиги в `config/` содержат пути и настройки лабораторных выборок. Для другой
машины нужно поменять `machine.base_input`, `machine.base_output` и имена входов.
Относительные пути входов и выходов разрешаются относительно рабочего каталога запуска.
Для независимых расчётов используйте разные выходные каталоги.

| Код возврата | Результат |
|---|---|
| `0` | Запрошенные стадии завершены, выбранные фиты пригодны |
| `1` | Ошибка конфигурации, входа, записи или выполнения |
| `2` | Стадии выполнены, но есть отсутствующие или непригодные фиты; сохранена диагностика |

Выходной каталог содержит `run_config.json`, `run_manifest.json`, лог и файлы
выбранных стадий: `cf3d.root`, `kt.root`/`rapidity.root`, `1d.root`, `2d.root`,
`ratio_projs.root`, `proj_ratios.root`. Manifest различает `running`, `completed` и `incomplete`, содержит
параметры фитов и список изображений текущего запуска.
Resume с `stages.cf3d=false` проверяет метаданные и SHA-256 входного файла.

[Контракт входа, статистика, конфигурация и независимая проверка χ²](docs/analysis.md).
Для общих пар используется ошибка среднего веса из N, S и Q; независимость
пар — допущение модели. Синтетический фиксированный фон отмечается отдельно.

## PDF и лабораторная автоматизация

```bash
make run-presentation CONFIG=/path/to/config.json
make presentation RESULTS=/path/to/results
make thesis
```

Сборщик презентации компилируется из Go-исходников. PDF сохраняется в каталоге
результатов и в `docs/thesis/build/presentation/`. При коде анализа `2` получается
диагностический PDF; фатальная ошибка останавливает сборку.

- [Документы и презентация](docs/thesis/README.md).
- [Очередь лабораторных расчётов и публикация](docs/lab-automation.md).
- [Сравнение статистических моделей](proof/README.md).

## Структура

| Каталог | Назначение |
|---|---|
| `src/` | Анализ, конфигурация, ROOT I/O, фитирование и рисование |
| `tests/` | C++-, Python- и интеграционные проверки |
| `config/` | Конфиги лабораторных kT/y-выборок |
| `tools/` | Генератор, диагностика, сборщик PDF и лабораторная автоматизация |
| `proof/` | Воспроизводимые проверки статистики |
| `docs/` | Инструкции и исходники LaTeX |
| `external/` | Закреплённый подмодуль nlohmann/json |

Сборки, кэши, входные данные и результаты не хранятся в Git.
