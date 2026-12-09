#!/usr/bin/env python3
"""서버 없이 열리는 단일 HTML 스냅샷을 만든다.

대시보드는 API 호출형이라 index.html만 전달하면 빈 화면이다. 이 스크립트는 API 응답을
전부 수집해 HTML 안에 심고, `api()` 를 내장 조회로 바꿔치기한 사본을 만든다
→ 서버 없이 더블클릭으로 열린다. 고객·동료에게 파일 하나로 전달하는 용도.

실행 (서버가 떠 있지 않아도 된다 — app 을 직접 불러 쓴다):
    python3 dashboard/build_snapshot.py
산출:
    dashboard/catalog_snapshot_<YYMMDD>.html   (git 제외)
"""
import datetime
import json
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import app as dashboard_app  # noqa: E402  (HERE 를 경로에 넣은 뒤에 불러야 한다)


def collect():
    """app.py 의 라우트 함수를 직접 호출해 응답 본문을 모은다 (HTTP 불필요)."""
    def body(resp):
        return json.loads(resp.body)

    data = {"/api/datasets": body(dashboard_app.datasets()),
            "/api/status": body(dashboard_app.status())}

    for d in data["/api/datasets"]["datasets"]:
        ds_id = d["id"]
        data[f"/api/dataset/{ds_id}"] = body(dashboard_app.dataset(ds_id))
    return data


def main():
    data = collect()
    html = (HERE / "static" / "index.html").read_text(encoding="utf-8")

    stub = (
        "const SNAPSHOT = " + json.dumps(data, ensure_ascii=False) + ";\n"
        "async function api(path){\n"
        "  if(path in SNAPSHOT) return SNAPSHOT[path];\n"
        "  throw new Error('스냅샷에 없는 경로: ' + path);\n"
        "}\n"
    )
    marker = ("async function api(path){ const r = await fetch(path); "
              "if(!r.ok) throw new Error(path); return r.json(); }")
    if marker not in html:
        sys.exit("index.html 의 api() 정의를 찾지 못했다 — build_snapshot.py 의 marker 를 맞춰야 한다")
    html = html.replace(marker, stub)

    banner = ('<div style="background:#fdf3e7;border-bottom:1px solid #c47d26;'
              'padding:5px 16px;font-size:12px;color:#8a5a1a">'
              f'읽기 전용 스냅샷 · {datetime.date.today().isoformat()} 기준 · '
              '최신 상태는 대시보드를 직접 실행해 확인한다</div>')
    html = html.replace("<body>", "<body>\n" + banner, 1)

    out = HERE / f"catalog_snapshot_{datetime.date.today():%y%m%d}.html"
    out.write_text(html, encoding="utf-8")
    n = len(data["/api/datasets"]["datasets"])
    print(f"{out}  ({out.stat().st_size/1e6:.1f} MB, 데이터셋 {n}개)")


if __name__ == "__main__":
    main()
