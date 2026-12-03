# FeC-Path 1.0.0 服务器运行

```bash
APP=/path/to/FeC-Path
RAW=/path/to/raw_xyz_root
PROJECT=/path/to/fecpath_project
OUTPUT=/path/to/output

cd "$APP"
./fecpath self-test
./fecpath init "$PROJECT" --trajectory-root "$RAW"
./fecpath preflight "$PROJECT"
nohup ./fecpath run "$PROJECT" --output "$OUTPUT" --workers 30 \
  > "$OUTPUT.run.log" 2>&1 &
```

查看：

```bash
tail -f "$OUTPUT.run.log"
./fecpath status "$OUTPUT"
```

中断后：

```bash
./fecpath resume "$PROJECT" --output "$OUTPUT" --workers 30
```

完成后：

```bash
./fecpath status "$OUTPUT"
./fecpath pack "$OUTPUT" --profile paper
```
