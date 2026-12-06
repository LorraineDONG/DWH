#!/bin/bash
set -e
ROOT=/data2/whdong/GCADJ_JOINT_NC
SRC=$ROOT/GCADJ_2x25gradcheck
DST=$ROOT/GCADJ_2x25percell

echo "=== 新建 GCADJ_2x25percell（从 gradcheck 复制，含 EXP 补丁 + 关传输 + APSRC=F） ==="
rm -rf "$DST"
mkdir -p "$DST"
for k in kernel_P kernel_C; do
  mkdir -p "$DST/$k"
  cp -a "$SRC/$k/code" "$DST/$k/"
done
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

echo "=== DRUN 路径 + 1 天窗口（20230101->20230102）+ 输出菜单 ==="
for k in kernel_P kernel_C; do
  sed -i "s|^DRUN=.*|DRUN=$DST|" $DST/$k/runs/run
  f=$DST/$k/runs/input.geos
  sed -i 's/End   YYYYMMDD, HHMMSS  : 20230103 000000/End   YYYYMMDD, HHMMSS  : 20230102 000000/' $f
  sed -i 's/Schedule output for JAN : .*/Schedule output for JAN : 3000000000000000000000000000000/' $f
  echo "  $k End=$(grep 'End   YYYYMMDD' $f | tr -s ' ') Transport=$(grep 'Turn on Transport' $f | tr -s ' ') APSRC=$(grep 'APSRC' $DST/$k/runs/input.gcadj | tr -s ' ')"
done
du -sh "$DST"
