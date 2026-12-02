# Домашка: третичные лимфоидные структуры (TLS) в single-cell и bulk RNA-seq

**Открыть домашку: https://onion-42.github.io/biotech-single-cell-hw/**

- Срок: **6 декабря, 23:59 по Москве**.
- Куда сдавать: файл с ответами (кнопка «Скачать ответы» на последнем слайде) — в Telegram https://t.me/nadjalukashevich.
- Код писать не нужно. Все графики уже посчитаны; на слайдах есть ползунки и переключатели, которые показывают, как меняется
  результат при другом параметре. Вопросов 11: 8 с выбором варианта и 3 открытых. Ответы можно писать по-русски или по-английски.
- Ответы сохраняются в браузере автоматически: вкладку можно закрыть и вернуться позже (в том же браузере).

## Что внутри

Один датасет single-cell RNA-seq мочевого пузыря (5 немышечно-инвазивных опухолей и 3 цистита; GEO GSE310802,
Péricart et al. 2026, https://doi.org/10.1158/2326-6066.CIR-26-0104) проходит весь анализ: контроль качества →
нормализация → PCA → Harmony → кластеризация Leiden → аннотация → опухоль против цистита. Затем bulk RNA-seq рака
поджелудочной железы с меткой TLS (GEO GSE275766, Sawada et al. 2025, https://doi.org/10.1038/s41590-025-02259-8)
и сравнение двух списков генов.

## Для преподавателей: как пересобрать графики

Страница — статический сайт в `docs/` (GitHub Pages: ветка `main`, папка `/docs`). Картинки и числа строит
`build/make_figures.py`; функции анализа в `build/hw_functions.py` взяты без изменений из ноутбука первой версии.

```bash
pip install -r requirements.txt
mkdir -p data && cd data
BASE=https://github.com/onion-42/biotech-single-cell-hw/releases/download/data-v1
for f in sc_main.h5ad bulk_counts.tsv.gz bulk_meta.tsv; do curl -L -O "$BASE/$f"; done
cd .. && python build/make_figures.py          # ~20 минут на 8 CPU, ~12 ГБ RAM
```

- Результат: `docs/img/*.png` и `docs/numbers.json`. Числа в тексте `docs/index.html` вписаны вручную из `numbers.json`;
  после пересборки их нужно сверить.
- `HW_SMOKE=1 python build/make_figures.py` — быстрый прогон на 400 клетках на образец (проверка кода, не для сайта).
- `HW_DATA_DIR=/path` — если данные лежат не в `data/`.

Данные (release `data-v1`): https://github.com/onion-42/biotech-single-cell-hw/releases/tag/data-v1

Первая версия домашки (Jupyter-ноутбуки, варианты «без ИИ» и «с ИИ», модули spatial и TCGA) — тег
[`v1`](https://github.com/onion-42/biotech-single-cell-hw/tree/v1).
