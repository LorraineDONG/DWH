#!/bin/bash
set -e
P=/data2/whdong/GCADJ_JOINT_NC/GCADJ_2x25new/kernel_P
G=/data2/whdong/GCADJ_JOINT_NC/GCADJ_2x25gradcheck/kernel_P

echo "=== 1. 重编译主框架 P 内核（EXP 补丁） ==="
cd $P/code
rm -f sector_emis_mod.o
make geos > /data2/whdong/GCADJ_JOINT_NC/_p_exp_build.log 2>&1
echo "main BUILD EXIT: $?"
tail -1 /data2/whdong/GCADJ_JOINT_NC/_p_exp_build.log
ls -la geos

echo "=== 2. 同步补丁 + geos 到 gradcheck ==="
cp $P/code/sector_emis_mod.f $G/code/sector_emis_mod.f
cp $P/code/geos $G/code/geos

echo "=== 3. 重编译 gradcheck P 内核 ==="
cd $G/code
rm -f sector_emis_mod.o
make geos > /data2/whdong/GCADJ_JOINT_NC/_g_exp_build.log 2>&1
echo "gradcheck BUILD EXIT: $?"
tail -1 /data2/whdong/GCADJ_JOINT_NC/_g_exp_build.log
ls -la geos
