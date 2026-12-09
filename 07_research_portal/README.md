# 07. Research Portal

연구 결과를 사람이 읽을 수 있는 형태로 낸다.

| 폴더 | 내용 |
|---|---|
| [`docs/`](docs/) | 설계 원문 · 한 장 보고서(HTML → PDF) · 단계별 개요 |
| `viewer/` | 단계 산출물 → HTML 보고서 (계획) |

## 문서

| 파일 | 내용 |
|---|---|
| `docs/design.md` | **§0 추천 연구 질문** · 트랙 A–F 설계와 데이터 선택 이유 |
| `docs/research_overview.md` | 단계별 진행 상황 |
| `docs/줄기세포ML_연구디자인_내부용_261201_v0.2.pdf` | 한 장 연구 디자인 |
| `docs/줄기세포ML_쉽게보기_내부용_261130_v0.1.pdf` | 한 장 요약 (처음 보는 사람용) |

## 02 단계 대시보드와 무엇이 다른가

| | 02 Dataset Dashboard | 07 Research Portal |
|---|---|---|
| 보여주는 것 | **데이터셋** — 무엇이 있고 어디까지 처리됐나 | **결과** — 무엇을 알아냈나 |
| 독자 | 연구자 본인 | 동료 · 외부 |
| 형태 | 서버(FastAPI) + 스냅샷 HTML | 보고서(PDF·HTML) |

## 한 장 보고서 다시 만들기

```bash
cd 07_research_portal/docs && "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome" --headless --disable-gpu --disable-features=WebContentsForceDark,AutoDarkMode --no-pdf-header-footer --print-to-pdf="$PWD/줄기세포ML_연구디자인_내부용_261201_v0.2.pdf" "file://$PWD/연구디자인_261201_v0.2.html"
```

`--disable-features=…` 와 HTML 의 `color-scheme: light only` 가 둘 다 필요하다.
안 주면 Chrome 이 시스템 외관을 따라가 PDF 전체를 어둡게 반전시켜 출력하는 경우가 있다.
