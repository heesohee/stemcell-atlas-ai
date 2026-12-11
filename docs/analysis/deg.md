# 조건별 DEG 결과 (2026-11-30)

실행: `STEMCELL_ROOT=$PWD Rscript src/bulk/run_deg.R` → `python3 src/bulk/check_markers.py`
산출물 `results/deg/` (git 제외)

> 표적 검증 **통과** · EDA 결론 **1건 뒤집힘** · STO-01 p값 **못 믿음**
>
> 알려진 경로 표적이 기대 방향으로 움직였다 — 파이프라인이 맞게 돌았다는 뜻이다.
> 데이터가 큐레이션을 고친 사례(NRC 조건)도 나왔다. 다만 STO-01 은 반복이 없어
> p값을 결론에 쓰지 않는다.

각 처리군을 그 데이터셋의 대조군과 비교(limma). 단위에 따라 방법을 나눴다.
- **raw count** (LIV-01): edgeR TMM + limma-voom, 세포주(donor)를 블록으로
- **FPKM** (STO-01): log2(x+1) → **분위수 정규화** → limma `trend=TRUE`

## 1. 표적 유전자 검증 — 파이프라인이 맞게 돌았다

알려진 경로 표적이 기대 방향으로 움직이는지 봤다(FDR<0.05인 것만).

| 데이터 | 대조 | 일치 | 유전자 |
|---|---|---|---|
| LIV-01 | minus_wnt | **5/5** | AXIN2↓ NOTUM↓ NKD1↓ LGR5↓ SP5↓ |
| LIV-01 | minus_rspo | **6/6** | AXIN2↓ NOTUM↓ NKD1↓ LGR5↓ SP5↓ TBX3↓ |
| LIV-01 | minus_wnt_rspo | **6/6** | 〃 |
| STO-01 생쥐 | bmp4 | **5/5** | ID1↑ ID2↑ ID3↑ SMAD6↑ SMAD7↑ |
| STO-01 생쥐 | noggin_wd | **4/4** | ID1↑ ID2↑ ID3↑ SMAD6↑ |
| STO-01 생쥐 | noggin_wd_bmp4 | **5/5** | ID1↑ ID3↑ SMAD6↑ SMAD7↑ MSX1↑ |
| STO-01 사람 | egf_bmp4 | **4/4** | ID1↑ ID2↑ ID3↑ SMAD7↑ |
| STO-01 생쥐 | **nrc** | **0/2** | LGR5↓ SP5↓ — **큐레이션과 반대** (아래 3번) |

Wnt 17/17, BMP 23/23이 맞는다. **Noggin 제거만으로도 BMP 표적이 올라가는 것**이 확인돼,
"억제제 제거 = 그 경로 활성 +1"이라는 인코딩 규칙이 표적 수준에서 뒷받침된다.

## 2. 효과 크기 — EDA의 결론 하나를 뒤집었다

| 대조 | DE 유전자(FDR<0.05) | Wnt 표적 평균 logFC |
|---|---|---|
| minus_wnt (Wnt3a 제거 + DKK) | 3,198 | −2.83 |
| minus_wnt_rspo | 1,439 | −3.30 |
| minus_rspo | 879 | −2.71 |

**전역 변화량은 3.6배 차이 나는데, Wnt 표적의 하락 폭은 거의 같다.** LGR5는 세 조건 모두 −6 ~ −8.
그래서 PC1 상관(`d_rspo` r=+0.13)으로 "R-spondin은 영향이 작다"고 본 [EDA 결론](eda.md)은 틀렸다.
간모세포 오가노이드에서 **R-spondin만 빼도 Wnt 출력은 Wnt3a를 뺀 것만큼 무너진다.**

## 3. 데이터가 큐레이션을 고쳤다 — NRC 조건

NRC(Noggin + Rspo1 + CHIR)에 CHIR가 들어가므로 `d_wnt = +1`로 적었는데,
표적은 반대로 갔다(LGR5·SP5 유의하게 **감소**). 기본 배지에 이미 Wnt3a가 있어 NRC가 오히려 Wnt를 낮추는 것으로 보인다.

당시엔 `d_wnt`를 **미확인(빈칸)** 으로 되돌렸다. 발현 결과를 보고 값을 채우면 순환이 되기 때문이다.

**2026-11-30 논문 Methods로 해결됐다.** NRC는 CM이 아니라 **basal medium 기반**이다
(본문: "add Noggin, Rspondin1 and CHIR-99021 in basal culture medium"). CM에 이미 R-spondin1 + CHIR가 들어 있으므로
NRC의 Wnt 상태는 CM과 **같다(d_wnt = 0)**. 대신 EGF · FGF10 · SB431542 · gastrin · Y-27632가 빠진다.
즉 LGR5·SP5가 내려간 것은 Wnt 때문이 아니라 **EGF·FGF가 빠진 탓**으로 읽는 것이 맞다.
값은 이제 성분표에서 유도한다 — `data/metadata/media.csv` → `src/pathway/build_pathway.py`.

## 4. 한계: STO-01의 p값은 믿을 게 못 된다

생쥐 쪽은 유전자의 **23~48%가 FDR<0.05**로 나온다. 군당 반복이 2개인데 반복끼리 거의 겹쳐
(PC 좌표 BI-1 0.434 / BI-2 0.441) 군내 분산이 과소추정된 탓이다. 기술 반복에 가깝다.

- 분위수 정규화는 꼭 필요했다(정규화 전 FPKM 합계가 샘플 간 2.35배 차이). 넣은 뒤 bmp4 기준 9,115 → 7,572개로 줄었다.
- 그래도 비율은 높으므로 **STO-01은 p값이 아니라 효과 크기(logFC)와 표적 일치로 판단한다.**
- LIV-01은 donor 3명이 생물학적 반복이라 사정이 낫다(잔차 자유도 5). 비율도 5~19%로 납득할 범위.

## 5. 도구 메모: mygene.info가 다른 종의 Ensembl id를 준다

생쥐 `Id1`을 물었더니 `ENSMSIG…`, `Id3`은 `ENSFALG…`(딱새)가 돌아왔다. `species=mouse`를 줘도 그렇다.
그대로 쓰면 "행렬에 없음"으로 조용히 넘어가 **검증이 무력해진다** — 처음 실행에서 실제로 BMP 표적 8개 중 6개를 놓쳤다.
`check_markers.py`는 이제 접두어(`ENSG` / `ENSMUSG`)로 거르고, 못 거르면 경고를 낸다.

## 다음

- `analysis/decon/` — STO-02(같은 연구 scRNA)로 STO-01 bulk 세포 구성 추정 → 실측과 비교
- LIV-03(GSE228249, OSM·Wnt/R-spondin·하이드로코르티손 제거 82샘플) 조건 큐레이션 후 같은 분석
- 경로별 기여를 나누려면 데이터셋을 모아야 한다 (한 데이터셋 안에서는 경로 열이 얽혀 있음)
