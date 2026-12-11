# 03. Transcriptomics Analysis

Bulk RNA-seq 과 scRNA-seq 을 각각 그 데이터에 맞는 방법으로 분석한다.

| 폴더 | 하는 일 | 상태 |
|---|---|---|
| [`src/bulk/`](https://github.com/heesohee/stemcell-atlas-ai/tree/main/src/bulk) | 조건별 DEG (limma). 입력 단위에 따라 방법을 가른다 | 검증 완료 |
| [`src/singlecell/`](https://github.com/heesohee/stemcell-atlas-ai/tree/main/src/singlecell) · [`src/integration/`](https://github.com/heesohee/stemcell-atlas-ai/tree/main/src/integration) | scRNA 주석(조성 실측) · bulk 디컨볼루션 | 주석 OK · 디컨볼루션 **기각** |

## 단위에 따라 방법을 가른다

RNA-seq 이라는 이유만으로 방법을 고르지 않는다. `data/processed/expr/_units.csv` 의
`unit` 열을 보고 정한다.

| 입력 | 방법 |
|---|---|
| raw count | edgeR TMM 정규화 + limma-voom |
| FPKM / TPM | log2(x+1) + 분위수 정규화 + limma (trend=TRUE) |

## 검증된 것

교과서 표적 유전자가 기대한 방향으로 움직이는지로 파이프라인을 확인했다.

| 경로 | 표적 | 일치 |
|---|---|---|
| Wnt 제거 | AXIN2 NOTUM NKD1 LGR5 SP5 TBX3 ↓ | 17/17 |
| BMP 증가 | ID1 ID2 ID3 SMAD6 SMAD7 ↑ | 23/23 |

## 실행

```bash
./workflows/run_all.sh deg
```

```bash
./workflows/run_all.sh decon
```
