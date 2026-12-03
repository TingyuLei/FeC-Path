# FeC-Path 1.0.0 validation / release policy

发布门：

1. `./fecpath self-test` PASS；
2. raw project `preflight` PASS；
3. 30/30 cases complete；
4. frozen scientific-reference audit PASS；
5. GS-NMD phase audit PASS；
6. GS-NMD within-cycle onset audit PASS；
7. public results / figures / paper-package manifests complete；
8. `STATUS.json` 中 `release_ready=true`。

任何门失败时不得把输出称为 FINAL scientific release。

FINAL science core 延续已通过 30 raw trajectories frozen-reference validation 的 RC3 数值核心；本版新增/修改仅为 GS-NMD temporal validation、publication terminology、reporting 和 figure assembly。
