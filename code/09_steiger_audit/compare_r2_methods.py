"""Verify the R2 dispute: 198-SNP supplementary table, two scaling conventions."""
import sys, math
sys.path.insert(0,"D:/M/mdd+st/MR_analysis/final")
from read_xlsx_stdlib import read_sheet

rows=read_sheet("D:/Documents/WorkBuddy/MDD+CD/JPR_review/Supplementary Material 1_revised.xlsx")
# header at row 2, data from row 3; columns: SNP,chr,pos,EA,OA,Beta,Se,Freq,P,N
data=[]
for rid in sorted(rows):
    if rid<3: continue
    c=rows[rid]
    snp=c.get(0,'')
    if not str(snp).startswith('rs'): continue
    try:
        beta=float(c[5]); se=float(c[6]); p=float(c[7]); pv=float(c[8]); n=float(c[9])
    except: continue
    data.append((snp,beta,se,p,pv,n))
print("n SNPs:",len(data))

# Method A: user's observed-scale sum 2p(1-p)beta^2  (NO transformation)
sumA=sum(2*p*(1-p)*b*b for _,b,se,p,pv,n in data)
print("A) observed-scale sum 2p(1-p)b^2      =",round(sumA,6))

# Method B: liability-scale via standard factor C
# Lee et al. / Yang et al.: h2_liab = h2_obs / [K^2(1-K)^2] * ... ; for single SNPs:
# r_liab = beta_obs * C  where C relates observed log-OR to liability
# Using user's C=1.83 => each beta scaled by 1.83 -> sum scales by C^2
K=0.15
C=1.83
sumB=sumA*C*C
print("B) liability via beta*C (C=1.83), C^2 =",round(sumB,6),"  (C^2=",round(C*C,3),")")
# alternative: user says ~0.065 = sumA * C (not C^2)
print("B2) sumA * C (one power)              =",round(sumA*C,6))

# Method C: TwoSampleMR get_r_from_lor equivalent
# vg = b^2 * popaf(1-popaf); ve=pi^2/3; r2 = vg/(vg+ve); r2_exp = sum(r2_j)
ve=math.pi**2/3
def get_popaf(af, prop, OR, K):
    # TwoSampleMR get_population_allele_frequency implementation
    # solve: af_case = af*OR/(af*OR+(1-af)) ; af_ctrl = af/(af*OR...) ... iterative approximation
    # use simple formula from TwoSampleMR source
    import itertools
    af=float(af); OR=float(OR); prop=float(prop); K=float(K)
    # TwoSampleMR: q = af ; iterate from observed case/control frequencies
    # approximate population af from weighted case/control (their exact fn uses uniroot)
    # Here we just use reported Frequency as population af (it is from the GWAS, near population)
    return af
sumC=0
for snp,b,se,paf,pv,n in data:
    vg=b*b*paf*(1-paf)
    r2=vg/(vg+ve)
    sumC+=r2
print("C) TwoSampleMR-style sum[v_g/(v_g+pi^2/3)] =",round(sumC,6))

# Method D: per-SNP variance explained on observed scale with se correction removed?
# F-based R2: F=(b/se)^2 ; R2_j = F/(F+n-2)
sumD=0
for snp,b,se,paf,pv,n in data:
    F=(b/se)**2
    r2=F/(F+n-2)
    sumD+=r2
print("D) sum[F/(F+n-2)] (standard IV R2)       =",round(sumD,6))

# key ratio
print("\nRatio A/C =",round(sumA/sumC,2), " (expect ~6.6 if ve=pi^2/3 drives the gap)")
print("Ratio A/D =",round(sumA/sumD,2))
