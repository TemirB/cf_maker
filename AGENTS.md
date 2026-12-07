# Работа с репозиторием

- Рабочий код — `src/`, проверки — `tests/`, вспомогательные программы — `tools/` и `proof/`.
- Не редактировать `external/nlohmann_json`: это закреплённый Git-подмодуль.
- Не добавлять в Git сборки, бинарники, кэши, ROOT-входы, результаты анализа и готовые PDF.
  Генерируемые файлы должны попадать в игнорируемые каталоги `build*`, `input/`, `results/`.
- Сохранять существующие незакоммиченные изменения пользователя.
- При изменении команд, зависимостей или формата выходов обновлять соответствующие инструкции.

# Именование

- Пространства имён, функции, методы, переменные: `snake_case`.
- Типы и значения `enum class`: `PascalCase` (`FitResult`, `LCMSAxis::Out`).
- Приватные члены класса: суффикс `_`.
- Константы `constexpr`: `kPascalCase` (`kCount`, `kHc2`).
- Макросы: `SCREAMING_SNAKE`.
- Для нового кода соблюдать эти правила; не переименовывать весь проект попутно.

# Сборка и тестирование

Нужны CMake ≥ 3.20, C++17, ROOT и OpenSSL. Перед конфигурацией активировать ROOT
и выполнить `git submodule update --init --recursive`.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel 4
ctest --test-dir build --output-on-failure
```

`BUILD_TESTING=OFF` отключает тестовые цели, `CF_MAKER_BUILD_TOOLS=OFF` — генератор
(при включённых тестах он всё равно нужен). Общие исходники компилируются один раз
в `cf_maker_core`; новые исходники добавлять явно в `CMakeLists.txt`.

CTest включает Python-тесты лабораторной автоматизации и Go-тесты сборщика,
если найдены Python ≥ 3.9 и Go. Для полной проверки установить оба инструмента.
Независимый запуск без ROOT:

```bash
python3 -B -m unittest discover -s tests -p 'test_lab_*.py'
cd tools/presentation_builder && go test main.go main_test.go
```

Санитайзеры должны инструментировать приложение, общую библиотеку, инструменты
и тесты. Не добавлять отдельные ручные sanitizer-флаги в Makefile:

```bash
cmake -S . -B build-sanitize -DCMAKE_BUILD_TYPE=Debug -DCF_MAKER_SANITIZE=ON
cmake --build build-sanitize --parallel 4
ctest --test-dir build-sanitize --output-on-failure
```

# Контракты анализа

- Не менять статистическую модель и физические формулы ради прохождения тестов.
- ROOT-объекты должны иметь явного владельца; входные данные открывать только для чтения.
- Не хранить входной `TFile` между независимыми вызовами анализа.
- Legacy Minuit и опция `M` требуют последовательного выполнения; Minuit2 допускает потоки.
- Непригодные фиты сохраняются для диагностики, но не попадают в физические графики.
- Сохранять коды CLI: `0` — успех, `1` — ошибка, `2` — непригодные выбранные фиты.
- Сохранять проверку provenance при resume и manifest текущего запуска для публикации.
- Регрессионные проверки обязательны для изменений статистики, I/O, потоков и отказов.
  Полный прогон выполнять на синтетических данных; реальные входы в репозитории отсутствуют.

# Форматирование и статический анализ

```bash
make format-check
make lint
```

Форматировать изменённые C++-файлы через `clang-format -i`, Go — через `gofmt -w`.
На macOS clang-tidy из Homebrew LLVM требует SDK:

```bash
make lint CXX=clang++ CLANG_TIDY=/opt/homebrew/opt/llvm/bin/clang-tidy \
  CLANG_TIDY_ARGS="--extra-arg=-isysroot --extra-arg=$(xcrun --show-sdk-path)"
```

Документы собираются отдельно: `make thesis`, `make presentation RESULTS=/path/to/results`.
Требования и проверка отсутствующих рисунков — в `docs/thesis/README.md`.
Лабораторные публикации и установка служб не входят в локальный прогон тестов.
