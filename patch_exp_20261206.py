import re

F = "/data2/whdong/GCADJ_JOINT_NC/GCADJ_2x25new/kernel_P/code/sector_emis_mod.f"
s = open(F).read()

# ---- 1. Forward SF_*_EFF: 把 EMS_SF( 加 EXP（只在 245-313 行区间，用函数边界）----
# 逐个函数体内做替换（安全，不影响 GET_SECTOR_EMISSION 已有的 EXP）
def repl_forward(body):
    # 每个 EMS_SF( 前加 EXP( ，但已经是 EXP(EMS_SF 的不要重复
    return re.sub(r'(?<!EXP\()EMS_SF\(', 'EXP(EMS_SF(', body)

# 分别对四个 forward 函数做
import re as _re
def subfunc(s, name, repl):
    # 找到 FUNCTION name ... END FUNCTION name
    pat = _re.compile(r'(FUNCTION\s+' + name + r'\b.*?END FUNCTION\s+' + name + r')', _re.S)
    m = pat.search(s)
    assert m, name + " not found"
    return s[:m.start()] + repl(m.group(1)) + s[m.end():]

for fn in ["SF_NOX_EFF", "SF_SO2_EFF", "SF_CO_EFF", "SF_CO2_EFF"]:
    s = subfunc(s, fn, repl_forward)

# ---- 2. Adjoint SECTOR_ADJ_*: 正确转置 ----
# IDA 行:  G*F*EMS_SF(IDX)  -> G*F*EXP(IDA)*EXP(IDX)
# IDX 行:  G*F*EMS_SF(IDA)  -> G*F*EXP(IDA)*EXP(IDX)
# energy:  G*F               -> G*F*EXP(IDA)
def adjoint_replace(s, Fs, IDX):
    # IDA 行
    s = s.replace("G * %s(I,J,K) * EMS_SF(I,J,M,%s(K))" % (Fs, IDX),
                  "G * %s(I,J,K) * EXP(EMS_SF(I,J,M,IDA(K))) * EXP(EMS_SF(I,J,M,%s(K)))" % (Fs, IDX))
    # IDX 行（IDA(K) 出现在这里）
    s = s.replace("G * %s(I,J,K) * EMS_SF(I,J,M,IDA(K))" % Fs,
                  "G * %s(I,J,K) * EXP(EMS_SF(I,J,M,IDA(K))) * EXP(EMS_SF(I,J,M,%s(K)))" % (Fs, IDX))
    # energy 分支（IDX=0）
    s = s.replace("G * %s(I,J,K)" % Fs,
                  "G * %s(I,J,K) * EXP(EMS_SF(I,J,M,IDA(K)))" % Fs)
    return s

s = adjoint_replace(s, "FNOX", "IDN")
s = adjoint_replace(s, "FSO2", "IDS")
s = adjoint_replace(s, "FCO", "IDO")
# CO2（只有 IDA）
s = s.replace("G * FCO2(I,J,K)", "G * FCO2(I,J,K) * EXP(EMS_SF(I,J,M,IDA(K)))")

open(F, "w").write(s)
print("patched sector_emis_mod.f")

# 校验：确认 forward 有 EXP，adjoint 有 EXP(IDA)*EXP(IDX)
t = open(F).read()
print("SF_NOX_EFF EXP:", "EXP(EMS_SF(I,J,M,IDA(K)))" in t and "EXP(EMS_SF(I,J,M,IDN(K)))" in t)
print("SECTOR_ADJ_NOX both-EXP:", t.count("EXP(EMS_SF(I,J,M,IDA(K))) * EXP(EMS_SF(I,J,M,IDN(K)))") >= 2)
