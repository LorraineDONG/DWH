import subprocess
F = "/data2/whdong/GCADJ_JOINT_NC/GCADJ_2x25new/kernel_P/code/sector_emis_mod.f"
s = open(F).read()
s = s.replace("USE ADJ_ARRAYS_MOD, ONLY : EMS_SF_ADJ",
              "USE ADJ_ARRAYS_MOD, ONLY : EMS_SF, EMS_SF_ADJ")
open(F, "w").write(s)
print("fixed CO2 USE:", "EMS_SF, EMS_SF_ADJ" in open(F).read())
