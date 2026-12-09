# 파이프라인 실행

```bash
bash workflows/run_all.sh all          # 전체 재현
bash workflows/run_all.sh decon        # 한 단계만
```

**보고할 수치는 반드시 `all` 을 한 번 돌린 직후의 것만 쓴다.** 단계를 건너뛰면 오래된 중간
산출물을 읽을 수 있다 — 2026-12-09 에 실제로 겪었고, 기준선이 조용히 달라져 있었다
([experiments/T00_baseline/README.md](../experiments/T00_baseline/README.md)).

`Snakefile` 은 아직 없다. 단계가 늘어 의존관계를 손으로 관리하기 어려워지면 그때 만든다.
