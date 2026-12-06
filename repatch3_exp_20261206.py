import subprocess, re
subprocess.run("cp /data2/whdong/GCADJ_JOINT_NC/GCADJ_2x25gradcheck/kernel_P/code/sector_emis_mod.f "
               "/data2/whdong/GCADJ_JOINT_NC/GCADJ_2x25new/kernel_P/code/sector_emis_mod.f", shell=True, check=True)

F = "/data2/whdong/GCADJ_JOINT_NC/GCADJ_2x25new/kernel_P/code/sector_emis_mod.f"
s = open(F).read()

# forward: exact
def fwd(body):
    for IDX in ["IDA", "IDN", "IDS", "IDO"]:
        body = body.replace("EMS_SF(I,J,M,%s(K))" % IDX, "EXP(EMS_SF(I,J,M,%s(K)))" % IDX)
    return body
def scoped(s, name, fn):
    m = re.search(r'(FUNCTION\s+' + name + r'\b.*?END FUNCTION\s+' + name + r')', s, re.S)
    assert m, name
    return s[:m.start()] + fn(m.group(1)) + s[m.end():]
for fn in ["SF_NOX_EFF", "SF_SO2_EFF", "SF_CO_EFF", "SF_CO2_EFF"]:
    s = scoped(s, fn, fwd)

IND = "     &                          "  # 续行缩进（& 在第6列）
def adj(s, Fs, IDX):
    # 1) energy 分支：+ G*Fs(换行) -> 拆两行
    s = s.replace("+ G * %s(I,J,K)\n" % Fs,
                  "+ G * %s(I,J,K)\n%s* EXP(EMS_SF(I,J,M,IDA(K)))\n" % (Fs, IND))
    # 2) IDA 行：+ G*Fs*EMS_SF(IDX) -> 拆三行
    s = s.replace("+ G * %s(I,J,K) * EMS_SF(I,J,M,%s(K))" % (Fs, IDX),
                  "+ G * %s(I,J,K)\n%s* EXP(EMS_SF(I,J,M,IDA(K)))\n%s* EXP(EMS_SF(I,J,M,%s(K)))" % (Fs, IND, IND, IDX))
    # 3) IDX 行：+ G*Fs*EMS_SF(IDA) -> 拆三行
    s = s.replace("+ G * %s(I,J,K) * EMS_SF(I,J,M,IDA(K))" % Fs,
                  "+ G * %s(I,J,K)\n%s* EXP(EMS_SF(I,J,M,IDA(K)))\n%s* EXP(EMS_SF(I,J,M,%s(K)))" % (Fs, IND, IND, IDX))
    return s
s = adj(s, "FNOX", "IDN")
s = adj(s, "FSO2", "IDS")
s = adj(s, "FCO", "IDO")
# CO2（只有 IDA）
s = s.replace("+ G * FCO2(I,J,K)\n", "+ G * FCO2(I,J,K)\n%s* EXP(EMS_SF(I,J,M,IDA(K)))\n" % IND)

open(F, "w").write(s)
print("re-patched (3-line continuation)")
t = open(F).read()
print("NOX both EXP lines:", t.count("G * FNOX(I,J,K)") >= 3)
