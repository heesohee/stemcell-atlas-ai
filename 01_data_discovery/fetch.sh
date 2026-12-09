#!/usr/bin/env bash
# 데이터 내려받기. 파일은 .input/raw/<카탈로그 id>/ 에 쌓인다 (curl -C - 로 이어받기).
# 사용: bash 01_data_discovery/fetch.sh <id|묶음> ...
#   id      : 카탈로그 id (LIV-03, HRT-03, ...) — 아래 URL 표에 있는 것만
#   묶음    : f_bulk (트랙 F 1단계 bulk) | f_sc (짝 scRNA) | focus_<조직>
#   --size  : 내려받지 않고 용량만 본다
# 큰 파일(수 GB)은 용량을 먼저 확인하고 받는다. 목록은 02_dataset_dashboard/catalog/datasets.csv.
set -euo pipefail

REPO="$(cd "$(dirname "$0")/.." && pwd)"
RAW="${STEMCELL_INPUT:-$REPO/.input}/raw"

# id -> GEO 시리즈 (supplementary 폴더 전체를 받는다)
geo_of() {
  case "$1" in
    STO-01) echo GSE226195 ;;  STO-02) echo GSE226196 ;;  LIV-01) echo GSE186249 ;;
    LIV-03) echo GSE228249 ;;  LIV-06) echo GSE111301 ;;  LIV-08) echo GSE63859  ;;
    LIV-09) echo GSE123498 ;;  LUN-05) echo GSE184143 ;;  LUN-06) echo GSE184142 ;;
    LUN-09) echo GSE142246 ;;  LUN-03) echo GSE171430 ;;  HRT-03) echo GSE148025 ;;
    HRT-04) echo GSE209677 ;;  HRT-05) echo GSE239890 ;;  HRT-06) echo GSE263193 ;;
    SKM-03) echo GSE131125 ;;  SKM-02) echo GSE147457 ;;  BON-01) echo GSE160787 ;;
    BON-02) echo GSE242524 ;;  INT-02) echo GSE92332  ;;  KID-01) echo GSE118184 ;;
    BLD-01) echo GSE140802 ;;  PSC-03) echo GSE122662 ;;
    *) echo "" ;;
  esac
}

GROUP_F_BULK="LIV-01 LIV-03 STO-01 SKM-03"      # 성장인자 제거 · 용량 설계 (작은 bulk)
GROUP_F_SC="STO-02 LUN-06 HRT-05"               # 짝 scRNA (디컨볼루션 검증용)
GROUP_FOCUS_LUNG="LUN-05 LUN-06 LUN-09 LUN-03"
GROUP_FOCUS_LIVER="LIV-01 LIV-03 LIV-08 LIV-09"
GROUP_FOCUS_HEART="HRT-03 HRT-04 HRT-05 HRT-06"
GROUP_FOCUS_SKELETAL="SKM-03 SKM-02 BON-01 BON-02"

SIZE_ONLY=0
IDS=()
for a in "$@"; do
  case "$a" in
    --size) SIZE_ONLY=1 ;;
    f_bulk) IDS+=($GROUP_F_BULK) ;;
    f_sc) IDS+=($GROUP_F_SC) ;;
    focus_lung) IDS+=($GROUP_FOCUS_LUNG) ;;
    focus_liver) IDS+=($GROUP_FOCUS_LIVER) ;;
    focus_heart) IDS+=($GROUP_FOCUS_HEART) ;;
    focus_skeletal) IDS+=($GROUP_FOCUS_SKELETAL) ;;
    *) IDS+=("$a") ;;
  esac
done
[ ${#IDS[@]} -gt 0 ] || { echo "사용: $0 [--size] <id|f_bulk|f_sc|focus_lung|focus_liver|focus_heart|focus_skeletal> ..." >&2; exit 2; }

for id in "${IDS[@]}"; do
  gse="$(geo_of "$id")"
  [ -n "$gse" ] || { echo "URL 표에 없는 id: $id (ArrayExpress · Zenodo 는 따로 받는다)" >&2; continue; }
  base="https://ftp.ncbi.nlm.nih.gov/geo/series/${gse:0:$(( ${#gse} - 3 ))}nnn/$gse/suppl/"
  listing="$(curl -sf "$base" || true)"
  files="$(printf '%s' "$listing" | grep -oE 'href="'"$gse"'[^"]+"' | sed 's/href="//;s/"$//' || true)"
  [ -n "$files" ] || { echo "$id ($gse): supplementary 파일 없음" >&2; continue; }
  for f in $files; do
    if [ "$SIZE_ONLY" = 1 ]; then
      sz=$(curl -sfI "$base$f" | awk 'tolower($1)=="content-length:"{printf "%.1f MB", $2/1048576}')
      printf '%-8s %-12s %-55s %s\n' "$id" "$gse" "$f" "${sz:-?}"
    else
      mkdir -p "$RAW/$id"
      echo ">> $id  $f"
      curl -L --fail -C - -o "$RAW/$id/$f" "$base$f"
    fi
  done
done
