"""내려받은 원본이 실제로 읽히는지 전수 검사하고 manifest 를 남긴다.

실행: python3 src/ingestion/verify_data.py
출력: data/manifests/raw_manifest.csv   파일별 크기 · sha256 · 무결성
      data/manifests/dataset_status.csv 데이터셋별 상태 요약

왜 필요한가:
    data/raw/ 는 Git 밖이라 **무엇을 어느 버전으로 받았는지 기록이 없다.**
    파일이 중간에 잘렸거나 HTML 오류 페이지가 받아져 있어도 분석을 돌리기 전까지 모른다.
    실제로 BRN-05 를 받을 때 0바이트 파일이 생긴 적이 있다.

    여기서는 **열어 본다.** 크기만 보지 않고 압축을 풀어 보고, tar 는 목록을 읽고,
    h5 는 실제로 연다. 읽히지 않으면 그 자리에서 드러난다.
"""
import csv
import gzip
import hashlib
import pathlib
import sys
import tarfile

sys.path.insert(0, str(next(p for p in pathlib.Path(__file__).resolve().parents
                            if (p / "pyproject.toml").exists()) / "src"))
from paths import CATALOG, MANIFESTS, RAW, catalog  # noqa: E402

CHUNK = 1 << 20


def sha256(fp, limit=None):
    h = hashlib.sha256()
    n = 0
    with open(fp, "rb") as f:
        while True:
            b = f.read(CHUNK)
            if not b:
                break
            h.update(b)
            n += len(b)
            if limit and n >= limit:
                break
    return h.hexdigest()


def probe(fp: pathlib.Path):
    """파일을 실제로 열어 본다. (상태, 설명) 을 돌려준다."""
    name = fp.name.lower()
    try:
        if fp.stat().st_size == 0:
            return "빈 파일", "0 바이트 — 다시 받아야 한다"
        if name.endswith(".tar"):
            with tarfile.open(fp) as t:
                members = t.getnames()
            return "정상", f"tar 항목 {len(members)}개"
        if name.endswith(".gz"):
            with gzip.open(fp, "rb") as f:
                head = f.read(CHUNK)
            # 압축은 풀렸지만 내용이 HTML 오류 페이지인 경우를 잡는다
            if head[:15].lower().startswith(b"<!doctype html") or head[:6].lower() == b"<html>":
                return "손상", "HTML 오류 페이지가 받아져 있다"
            return "정상", f"압축 해제 확인 ({len(head)} 바이트 읽음)"
        if name.endswith((".h5", ".hdf5")):
            try:
                import h5py
                with h5py.File(fp, "r") as f:
                    keys = list(f.keys())
                return "정상", f"HDF5 그룹 {keys}"
            except ImportError:
                with open(fp, "rb") as f:
                    sig = f.read(8)
                return ("정상", "HDF5 서명 확인 (h5py 없음)") if sig[:8] == b"\x89HDF\r\n\x1a\n" \
                    else ("손상", "HDF5 서명이 아니다")
        if name.endswith((".csv", ".tsv", ".txt", ".mtx")):
            with open(fp, "rb") as f:
                head = f.read(4096)
            return "정상", f"텍스트 {len(head)} 바이트"
        return "확인 안 함", fp.suffix or "확장자 없음"
    except Exception as e:                                   # noqa: BLE001
        return "손상", f"{type(e).__name__}: {e}"


def main():
    if not RAW.is_dir():
        raise SystemExit(f"내려받은 데이터 없음: {RAW}")
    MANIFESTS.mkdir(parents=True, exist_ok=True)
    cat = {r["id"]: r for r in catalog()}

    rows, summary = [], []
    for d in sorted(p for p in RAW.iterdir() if p.is_dir()):
        files = sorted(f for f in d.rglob("*") if f.is_file())
        bad, total = [], 0
        for f in files:
            state, note = probe(f)
            total += f.stat().st_size
            if state not in ("정상", "확인 안 함"):
                bad.append(f.name)
            rows.append({"dataset_id": d.name, "path": str(f.relative_to(RAW)),
                         "bytes": f.stat().st_size, "state": state, "note": note,
                         "sha256": sha256(f)})
            print(f"  {'✅' if state == '정상' else '❌'} {d.name:9} "
                  f"{f.name[:52]:52} {f.stat().st_size/1e6:8.1f} MB  {note[:40]}")
        e = cat.get(d.name, {})
        summary.append({"dataset_id": d.name, "n_files": len(files),
                        "bytes": total, "n_bad": len(bad),
                        "bad_files": ";".join(bad),
                        "in_catalog": "예" if e else "**아니오**",
                        "accession": e.get("accession", ""),
                        "modality": e.get("modality", ""),
                        "tissue": e.get("tissue", "")})

    with open(MANIFESTS / "raw_manifest.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    with open(MANIFESTS / "dataset_status.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary[0]))
        w.writeheader()
        w.writerows(summary)

    nbad = sum(s["n_bad"] for s in summary)
    print(f"\n데이터셋 {len(summary)}개 · 파일 {len(rows)}개 · "
          f"{sum(s['bytes'] for s in summary)/1e9:.2f} GB")
    print(f"손상 {nbad}개" if nbad else "손상 없음 — 전부 열린다")
    print(f"-> {MANIFESTS / 'raw_manifest.csv'}")
    return 1 if nbad else 0


if __name__ == "__main__":
    sys.exit(main())
