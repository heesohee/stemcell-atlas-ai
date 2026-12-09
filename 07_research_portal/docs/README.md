# docs

| 파일 | 내용 |
|---|---|
| [design.md](design.md) | **§0 추천 연구 질문** (2026-12-01) · 트랙 A–F 설계와 데이터 선택 이유 |
| `연구디자인_261201_v0.2.html` → `줄기세포ML_연구디자인_내부용_261201_v0.2.pdf` | **한 장 연구 디자인** — 연구 질문 · 입력/출력 · 평가 · 상업적 확장 |
| `쉽게보기_261130_v0.1.html` → `줄기세포ML_쉽게보기_내부용_261130_v0.1.pdf` | 한 장 요약 (처음 보는 사람용) |

`연구디자인_261201_v0.1.*` 은 v0.2 로 대체됐다(연구 질문과 상업적 확장이 v0.2 에만 있다).

## 한 장 요약 다시 만들기

HTML 을 고친 뒤 헤드리스 Chrome 으로 A4 한 장 PDF 를 만든다.

```bash
cd docs && "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome" \
  --headless --disable-gpu --disable-features=WebContentsForceDark,AutoDarkMode \
  --no-pdf-header-footer \
  --print-to-pdf="$PWD/줄기세포ML_연구디자인_내부용_261201_v0.2.pdf" \
  "file://$PWD/연구디자인_261201_v0.2.html"
```

`--disable-features=…` 와 HTML 의 `color-scheme: light only` 가 둘 다 필요하다.
안 주면 Chrome 이 시스템 외관을 따라가 **PDF 전체를 어둡게 반전시켜 출력하는 경우가 있다**(실제로 겪었다).

한 장을 넘기지 않았는지 확인한다:

```bash
python3 -c "import re,sys; d=open(sys.argv[1],'rb').read(); print(len(re.findall(rb'/Type\s*/Page[^s]', d)))" docs/줄기세포ML_연구디자인_내부용_261201_v0.2.pdf
```

두 장이 됐다면 어디가 넘쳤는지는 `pdftotext -f 2 -l 2 <pdf> -` 로 본다.
내용을 고치면 날짜와 버전(`_261201_v0.2`)을 올리고 파일을 새로 만든다.

---

## ⚠ 2026-12-09 — 한 장 보고서의 수치가 낡았다

`연구디자인_261201_v0.2.html` 과 그 PDF 는 **T00 = 0.1244 · 성공선 0.1057** 로 적혀 있다.
전 단계를 깨끗하게 다시 돌린 결과 재현값은 **0.1442 · 0.1226** 이다.

주석 포화 문제를 고치면 숫자가 또 바뀌므로, **지금 PDF 를 다시 뽑지 않는다.**
라벨을 고치고 T00 을 다시 잰 뒤 `v0.3` 으로 한 번에 갱신한다.
그때까지 이 PDF 를 외부에 돌리지 않는다. 경위는
[T00 README 의 12-09 절](../../05_machine_learning/improve/T00_baseline/README.md).
