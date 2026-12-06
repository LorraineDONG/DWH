import re
GC = "/data2/whdong/GCADJ_JOINT_NC/GCADJ_2x25gradcheck"
for k in ["kernel_P", "kernel_C"]:
    p = GC + "/" + k + "/runs/input.gcadj"
    s = open(p).read()
    s2 = re.sub(r"(Include a priori term APSRC\s*:\s*)T", r"\1F", s)
    open(p, "w").write(s2)
    print(k, "APSRC:", "F" if "APSRC" in s2 and re.search(r"APSRC\s*:\s*F", s2) else "CHANGED?" )

    p = GC + "/" + k + "/runs/input.geos"
    s = open(p).read()
    s2 = re.sub(r"(Turn on Transport\s*:\s*)T", r"\1F", s)
    open(p, "w").write(s2)
    print(k, "Transport:", "F" if re.search(r"Turn on Transport\s*:\s*F", s2) else "CHANGED?")
