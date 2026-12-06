#!/bin/bash
set -e
ROOT=/data2/whdong/GCADJ_JOINT_NC
SRC=$ROOT/GCADJ_2x25new
DST=$ROOT/GCADJ_2x25gradcheck

echo "=== 杀残留 + 删旧 gradcheck ==="
pkill -f gradcheck.py 2>/dev/null || true
rm -rf "$DST"

echo "=== 精简复制 code ==="
for k in kernel_P kernel_C; do
  mkdir -p "$DST/$k"
  cp -a "$SRC/$k/code" "$DST/$k/"
done

echo "=== 精简 runs（配置 + restart + data） ==="
for k in kernel_P kernel_C; do
  mkdir -p "$DST/$k/runs"
  s=$SRC/$k/runs
  d=$DST/$k/runs
  for f in input.geos input.gcadj run gc_slurm chemga.dat globchem.dat mglob.dat \
           ratj.d RXN_ID STR_ID jv_atms.dat jv_spec.dat jv_spec_aod.dat \
           ITER iterate.dat diaginfo.dat tracerinfo.dat; do
    [ -e "$s/$f" ] && cp -a "$s/$f" "$d/"
  done
  [ -e "$s/restart.2x25.geos5.2023010100" ] && cp -a "$s/restart.2x25.geos5.2023010100" "$d/"
  [ -e "$s/data" ] && cp -a "$s/data" "$d/data"
  [ -e "$s/BC_2x25_CH" ] && cp -a "$s/BC_2x25_CH" "$d/"
  mkdir -p "$d/OptData" "$d/diag_nc" "$d/adjtmp" "$d/diagadj"
done

echo "=== 修 DRUN 路径 + 2 天窗口（两个内核） ==="
for k in kernel_P kernel_C; do
  sed -i "s|^DRUN=.*|DRUN=$DST|" $DST/$k/runs/run
  f=$DST/$k/runs/input.geos
  sed -i 's/End   YYYYMMDD, HHMMSS  : 20230201 000000/End   YYYYMMDD, HHMMSS  : 20230103 000000/' $f
  sed -i 's/Schedule output for JAN : .*/Schedule output for JAN : 3330000000000000000000000000000/' $f
  echo "  $k DRUN=$(grep '^DRUN=' $DST/$k/runs/run) End=$(grep 'End   YYYYMMDD' $f | tr -s ' ')"
done

echo "=== 完成 ==="
du -sh "$DST"
