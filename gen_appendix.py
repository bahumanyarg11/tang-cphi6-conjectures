from machine import base_relation
def fmt(c):
    v = 0; x = c
    while x % 3 == 0: x //= 3; v += 1
    s = "" if v == 0 else (f"3^{{{v}}}" if v > 1 else "3")
    if v == 0: return str(x)
    if abs(x) == 1: return ("-" if x < 0 else "") + s
    return f"{x}\\cdot {s}"
def poly_tex(P):
    terms = []
    for n in sorted(P):
        c = P[n]
        cs = fmt(c)
        mon = "" if n == 0 else ("t" if n == 1 else f"t^{{{n}}}")
        term = cs if mon == "" else (f"{cs}\\,{mon}" if cs not in ("1", "-1") else ("-" if cs == "-1" else "") + mon)
        terms.append(term)
    out = terms[0]
    for i, tm in enumerate(terms[1:], 1):
        sep = (" " if tm.startswith("-") else " + ")
        if i % 4 == 0:
            out += " \\\\\n&\\qquad" + sep + tm
        else:
            out += sep + tm
    return out
lines = []
for m in range(3):
    for k in (-1, 0, 1):
        P = base_relation("Ap", m, k)
        kk = "" if k == 0 else (f"t^{{{k}}}")
        ym = "" if m == 0 else (f"y^{{{m}}}" if m > 1 else "y")
        lines.append(f"U_{{A'}}\\big(p_1{ym}{kk}\\big) &= p_1 y^{{{3*m+7}}}\\Big({poly_tex(P)}\\Big),")
tex = "\\begin{align*}\n" + "\\\\\n".join(lines).rstrip(",") + ".\n\\end{align*}\n"
# break long lines with allowbreak via \begin{dmath}? keep simple: use small font in paper
open("paper/appendix_relations.tex", "w").write(tex)
print(tex[:1500])
