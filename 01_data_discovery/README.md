# 01. Data Discovery

공개 데이터를 찾고, accession 이 실재하는지 확인하고, 내려받는다.
산출물은 **02 단계의 카탈로그**(`02_dataset_dashboard/catalog/datasets.csv`)에 쌓인다.

| 파일 | 하는 일 |
|---|---|
| `verify.py` | 카탈로그의 accession 을 전수 조회해 `verified` 열을 채운다 |
| `fetch.sh` | `.input/raw/<id>/` 로 내려받는다 (`curl -C -` 이어받기) |

## 조회처

| 출처 | 확인 방법 |
|---|---|
| GEO | NCBI E-utilities |
| ArrayExpress | BioStudies API |
| Zenodo | Zenodo API |
| 그 외 | 논문 Data availability 섹션 |

## 실행

```bash
python3 01_data_discovery/verify.py
```

```bash
bash 01_data_discovery/fetch.sh --size f_bulk
```

```bash
bash 01_data_discovery/fetch.sh f_bulk f_sc
```

**큰 파일은 반드시 `--size` 로 용량을 먼저 본다.** 예: ArrayExpress E-MTAB-15667(BRN-05)은
공개 파일이 Seurat `.rds` 3개 약 18GB 다 — 현재 `.input` 전체(633MB)의 28배.

## 원칙

- 못 찾았다는 사실을 **"없다"로 바꾸지 않는다.** `Not found` 로 적는다.
- accession 번호를 추측해 채우지 않는다. 조회로 확인되지 않으면 빈칸으로 둔다.
