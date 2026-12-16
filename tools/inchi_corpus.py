"""Regenerates src/inchi_corpus.tsv, the InChI reference corpus (R5-3).

The reference identifiers come from the IUPAC InChI library bundled with
RDKit (`pip install rdkit`). The Rust tests only read the TSV file, so this
script is needed only to add structures:

    python tools/inchi_corpus.py > src/inchi_corpus.tsv

Columns (tab separated):

- name
- SMILES without stereo marks, in the atom order Bondpaper's SMILES reader
  uses (Kekule form, isotopes, charges and radicals in brackets)
- stereo: space-separated items, or "-" for none.
  `t<i><+|->` is a tetrahedral centre on atom i (0-based). Its neighbours
  are taken in increasing atom index with a hydrogen last; "+" means the
  signed volume det(v0-v3, v1-v3, v2-v3) of the unit vectors from the centre
  is positive in a right-handed frame.
  `b<i>-<j><c|t>` is a double bond between atoms i and j: the
  highest-index heavy neighbours on each end are cis or trans.
- standard InChI
- standard InChIKey
"""
import sys

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")

CORPUS = r"""
# --- small molecules
methane C
ethane CC
propane CCC
butane CCCC
isobutane CC(C)C
neopentane CC(C)(C)C
hexane CCCCCC
cyclopropane C1CC1
cyclobutane C1CCC1
cyclopentane C1CCCC1
cycloheptane C1CCCCCC1
cyclooctane C1CCCCCCC1
ethene C=C
propyne CC#C
1,3-butadiene C=CC=C
isoprene CC(=C)C=C
methanol CO
1-propanol CCCO
2-propanol CC(C)O
diethyl ether CCOCC
dimethoxyethane COCCOC
acetaldehyde CC=O
butanone CCC(C)=O
cyclohexanone O=C1CCCCC1
methyl acetate COC(C)=O
gamma-butyrolactone O=C1CCCO1
acetic anhydride CC(=O)OC(C)=O
acetyl chloride CC(Cl)=O
propionic acid CCC(=O)O
acrylic acid C=CC(=O)O
succinic acid OC(=O)CCC(=O)O
malonic acid OC(=O)CC(=O)O
lactic acid CC(O)C(=O)O
methylamine CN
dimethylamine CNC
trimethylamine CN(C)C
ethylenediamine NCCN
aniline Nc1ccccc1
N,N-dimethylaniline CN(C)c1ccccc1
acetonitrile CC#N
nitromethane C[N+](=O)[O-]
DMF CN(C)C=O
DMSO CS(C)=O
sulfolane O=S1(=O)CCCC1
dimethyl sulfate COS(=O)(=O)OC
methanesulfonyl chloride CS(=O)(=O)Cl
thiophenol Sc1ccccc1
thioanisole CSc1ccccc1
chlorobenzene Clc1ccccc1
fluorobenzene Fc1ccccc1
bromoform BrC(Br)Br
iodomethane CI
dichloromethane ClCCl
carbon tetrachloride ClC(Cl)(Cl)Cl
hexafluorobenzene Fc1c(F)c(F)c(F)c(F)c1F
styrene C=Cc1ccccc1
anisole COc1ccccc1
benzaldehyde O=Cc1ccccc1
acetophenone CC(=O)c1ccccc1
benzophenone O=C(c1ccccc1)c1ccccc1
benzyl alcohol OCc1ccccc1
o-xylene Cc1ccccc1C
m-xylene Cc1cccc(C)c1
p-xylene Cc1ccc(C)cc1
mesitylene Cc1cc(C)cc(C)c1
biphenyl c1ccc(-c2ccccc2)cc1
diphenylmethane c1ccc(Cc2ccccc2)cc1
triphenylmethane c1ccc(C(c2ccccc2)c2ccccc2)cc1
tetralin C1CCc2ccccc2C1
indane C1Cc2ccccc2C1
azulene c1ccc2cccc2cc1
pyrene c1cc2ccc3cccc4ccc(c1)c2c34
phenanthrene c1ccc2c(c1)ccc1ccccc12
fluorene c1ccc2c(c1)Cc1ccccc1-2
anthraquinone O=C1c2ccccc2C(=O)c2ccccc21
p-benzoquinone O=C1C=CC(=O)C=C1
hydroquinone Oc1ccc(O)cc1
catechol Oc1ccccc1O
resorcinol Oc1cccc(O)c1
phloroglucinol Oc1cc(O)cc(O)c1
2-naphthol Oc1ccc2ccccc2c1
1-naphthylamine Nc1cccc2ccccc12
p-nitrophenol O=[N+]([O-])c1ccc(O)cc1
picric acid O=[N+]([O-])c1cc([N+](=O)[O-])c(O)c([N+](=O)[O-])c1
TNT Cc1c([N+](=O)[O-])cc([N+](=O)[O-])cc1[N+](=O)[O-]
benzoic acid methyl ester COC(=O)c1ccccc1
phthalic acid OC(=O)c1ccccc1C(=O)O
terephthalic acid OC(=O)c1ccc(C(=O)O)cc1
salicylic acid OC(=O)c1ccccc1O
cinnamaldehyde O=C/C=C/c1ccccc1
benzonitrile N#Cc1ccccc1
phenyl isocyanate O=C=Nc1ccccc1
phenyl isothiocyanate S=C=Nc1ccccc1
azobenzene c1ccc(/N=N/c2ccccc2)cc1
diazomethane C=[N+]=[N-]
phenyl azide [N-]=[N+]=Nc1ccccc1
hydrazine NN
phenylhydrazine NNc1ccccc1
hydroxylamine NO
acetone oxime CC(C)=NO
acetaldoxime E C/C=N/O
benzaldoxime Z O/N=C\c1ccccc1
semicarbazide NNC(N)=O
carbon dioxide O=C=O
carbon disulfide S=C=S
hydrogen cyanide C#N
phosgene O=C(Cl)Cl
formamide NC=O
urea NC(N)=O
thiourea NC(N)=S
guanidine NC(N)=N
biuret NC(=O)NC(N)=O
cyanamide N#CN
dicyandiamide N#CN=C(N)N
creatinine CN1CC(=O)N=C1N
hydantoin O=C1CNC(=O)N1
barbituric acid O=C1CC(=O)NC(=O)N1
isocyanuric acid O=c1[nH]c(=O)[nH]c(=O)[nH]1
melamine Nc1nc(N)nc(N)n1
tetrazole c1nnn[nH]1
5-phenyltetrazole c1ccc(-c2nnn[nH]2)cc1
1,2,4-triazole c1nc[nH]n1
1,2,3-triazole c1c[nH]nn1
2-mercaptopyridine Sc1ccccn1
2-aminothiazole Nc1nccs1
2-hydroxypyrimidine Oc1ncccn1
4-hydroxypyrimidine Oc1ccncn1
2-aminopyrimidine Nc1ncccn1
cytosine Nc1cc[nH]c(=O)n1
uracil O=c1cc[nH]c(=O)[nH]1
thymine Cc1c[nH]c(=O)[nH]c1=O
adenine Nc1ncnc2[nH]cnc12
guanine Nc1nc2[nH]cnc2c(=O)[nH]1
hypoxanthine O=c1[nH]cnc2nc[nH]c12
xanthine O=c1[nH]c(=O)c2[nH]cnc2[nH]1
uric acid O=c1[nH]c(=O)c2[nH]c(=O)[nH]c2[nH]1
theobromine Cn1cnc2c1c(=O)[nH]c(=O)n2C
theophylline Cn1c(=O)c2[nH]cnc2n(C)c1=O
caffeine Cn1cnc2c1c(=O)n(C)c(=O)n2C
2-pyridone O=c1cccc[nH]1
4-quinolone O=c1cc[nH]c2ccccc12
2-quinolinol Oc1ccc2ccccc2n1
isatin O=C1Nc2ccccc2C1=O
oxindole O=C1Cc2ccccc2N1
indazole c1ccc2[nH]ncc2c1
benzimidazole c1ccc2[nH]cnc2c1
benzotriazole c1ccc2[nH]nnc2c1
2-methylimidazole Cc1ncc[nH]1
4-methylimidazole Cc1c[nH]cn1
histamine NCCc1c[nH]cn1
pyrazole c1cn[nH]c1
3-methylpyrazole Cc1cc[nH]n1
pyrazolone CC1=NN(c2ccccc2)C(=O)C1
maleimide O=C1C=CC(=O)N1
succinimide O=C1CCC(=O)N1
phthalimide O=C1NC(=O)c2ccccc21
saccharin O=C1NS(=O)(=O)c2ccccc21
pteridine c1cnc2ncncc2n1
pterin Nc1nc2nccnc2c(=O)[nH]1
lumazine O=c1[nH]c(=O)c2nccnc2[nH]1
1H-tetrazol-5-amine Nc1nn[nH]n1
acetylacetone CC(=O)CC(C)=O
dimedone CC1(C)CC(=O)CC(=O)C1
2-aminopyridine N-oxide Nc1cccc[n+]1[O-]
pyridine N-oxide [O-][n+]1ccccc1
quinoline c1ccc2ncccc2c1
isoquinoline c1ccc2cnccc2c1
acridine c1ccc2nc3ccccc3cc2c1
phenazine c1ccc2nc3ccccc3nc2c1
carbazole c1ccc2c(c1)[nH]c1ccccc12
dibenzofuran c1ccc2c(c1)oc1ccccc12
dibenzothiophene c1ccc2c(c1)sc1ccccc12
pyrimidine c1cncnc1
pyrazine c1cnccn1
1,3,5-triazine c1ncncn1
thiazole c1cscn1
furfural O=Cc1ccco1
2-acetylthiophene CC(=O)c1cccs1
nicotinic acid OC(=O)c1cccnc1
isoniazid NNC(=O)c1ccncc1
pyridoxine Cc1ncc(CO)c(CO)c1O
quinuclidine C1CN2CCC1CC2
DABCO C1CN2CCN1CC2
DBU C1CCC2=NCCCN2CC1
morpholine C1COCCN1
piperazine C1CNCCN1
thiomorpholine C1CSCCN1
1,4-dioxane C1COCCO1
crown 18-crown-6 C1COCCOCCOCCOCCOCCO1
cubane C12C3C4C1C1C2C3C41
adamantane C1C2CC3CC1CC(C2)C3
norbornane C1CC2CCC1C2
decalin C1CCC2CCCCC2C1
spiro[4.5]decane C1CCC2(C1)CCCCC2
bicyclo[2.2.2]octane C1CC2CCC1CC2
camphor CC1(C)C2CCC1(C)C(=O)C2
# --- drugs and stereo
L-alanine C[C@H](N)C(=O)O
D-alanine C[C@@H](N)C(=O)O
L-serine N[C@@H](CO)C(=O)O
L-cysteine N[C@@H](CS)C(=O)O
L-threonine C[C@@H](O)[C@H](N)C(=O)O
L-isoleucine CC[C@H](C)[C@H](N)C(=O)O
L-valine CC(C)[C@H](N)C(=O)O
L-leucine CC(C)C[C@H](N)C(=O)O
L-proline OC(=O)[C@@H]1CCCN1
L-phenylalanine N[C@@H](Cc1ccccc1)C(=O)O
L-tyrosine N[C@@H](Cc1ccc(O)cc1)C(=O)O
L-tryptophan N[C@@H](Cc1c[nH]c2ccccc12)C(=O)O
L-histidine N[C@@H](Cc1c[nH]cn1)C(=O)O
L-lysine NCCCC[C@H](N)C(=O)O
L-arginine N[C@@H](CCCNC(=N)N)C(=O)O
L-aspartic acid N[C@@H](CC(=O)O)C(=O)O
L-glutamic acid N[C@@H](CCC(=O)O)C(=O)O
L-asparagine NC(=O)C[C@H](N)C(=O)O
L-glutamine NC(=O)CC[C@H](N)C(=O)O
L-methionine CSCC[C@H](N)C(=O)O
L-DOPA N[C@@H](Cc1ccc(O)c(O)c1)C(=O)O
glycylglycine NCC(=O)NCC(=O)O
aspartame COC(=O)[C@H](Cc1ccccc1)NC(=O)[C@@H](N)CC(=O)O
L-carnitine C[N+](C)(C)C[C@@H](O)CC(=O)[O-]
(R)-2-butanol CC[C@@H](C)O
(S)-2-butanol CC[C@H](C)O
L-lactic acid C[C@H](O)C(=O)O
(R)-glyceraldehyde O=C[C@H](O)CO
L-tartaric acid O[C@H]([C@@H](O)C(=O)O)C(=O)O
meso-tartaric acid O[C@@H]([C@@H](O)C(=O)O)C(=O)O
D-glucose (open) O=C[C@H](O)[C@@H](O)[C@H](O)[C@H](O)CO
beta-D-glucopyranose OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O
alpha-D-glucopyranose OC[C@H]1O[C@H](O)[C@H](O)[C@@H](O)[C@@H]1O
beta-D-galactopyranose OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@H]1O
alpha-D-mannopyranose OC[C@H]1O[C@H](O)[C@@H](O)[C@@H](O)[C@@H]1O
beta-D-fructofuranose OC[C@H]1O[C@](O)(CO)[C@@H](O)[C@@H]1O
beta-D-ribofuranose OC[C@H]1O[C@@H](O)[C@H](O)[C@@H]1O
2-deoxy-D-ribose OC[C@H]1OC(O)C[C@@H]1O
sucrose OC[C@H]1O[C@H](O[C@]2(CO)O[C@H](CO)[C@@H](O)[C@@H]2O)[C@H](O)[C@@H](O)[C@@H]1O
lactose OC[C@H]1O[C@@H](O[C@H]2[C@H](O)[C@@H](O)C(O)O[C@@H]2CO)[C@H](O)[C@@H](O)[C@H]1O
myo-inositol O[C@H]1[C@H](O)[C@@H](O)[C@H](O)[C@H](O)[C@@H]1O
scyllo-inositol O[C@H]1[C@H](O)[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O
ascorbic acid OC[C@H](O)[C@H]1OC(=O)C(O)=C1O
adenosine Nc1ncnc2c1ncn2[C@@H]1O[C@H](CO)[C@@H](O)[C@H]1O
thymidine Cc1cn([C@H]2C[C@H](O)[C@@H](CO)O2)c(=O)[nH]c1=O
cytidine Nc1ccn([C@@H]2O[C@H](CO)[C@@H](O)[C@H]2O)c(=O)n1
guanosine Nc1nc2c(ncn2[C@@H]2O[C@H](CO)[C@@H](O)[C@H]2O)c(=O)[nH]1
uridine O=c1ccn([C@@H]2O[C@H](CO)[C@@H](O)[C@H]2O)c(=O)[nH]1
AZT Cc1cn([C@H]2C[C@H](N=[N+]=[N-])[C@@H](CO)O2)c(=O)[nH]c1=O
AMP Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)(O)O)[C@@H](O)[C@H]1O
aspirin CC(=O)Oc1ccccc1C(=O)O
paracetamol CC(=O)Nc1ccc(O)cc1
ibuprofen CC(C)Cc1ccc([C@H](C)C(=O)O)cc1
(S)-naproxen COc1ccc2cc([C@H](C)C(=O)O)ccc2c1
diclofenac OC(=O)Cc1ccccc1Nc1c(Cl)cccc1Cl
indomethacin COc1ccc2c(c1)c(CC(=O)O)c(C)n2C(=O)c1ccc(Cl)cc1
celecoxib Cc1ccc(-c2cc(C(F)(F)F)nn2-c2ccc(S(N)(=O)=O)cc2)cc1
phenacetin CCOc1ccc(NC(C)=O)cc1
salbutamol CC(C)(C)NCC(O)c1ccc(O)c(CO)c1
(R)-salbutamol CC(C)(C)NC[C@H](O)c1ccc(O)c(CO)c1
(S)-propranolol CC(C)NC[C@H](O)COc1cccc2ccccc12
atenolol CC(C)NCC(O)COc1ccc(CC(N)=O)cc1
metoprolol COCCc1ccc(OCC(O)CNC(C)C)cc1
(R)-epinephrine CNC[C@H](O)c1ccc(O)c(O)c1
norepinephrine NC[C@H](O)c1ccc(O)c(O)c1
dopamine NCCc1ccc(O)c(O)c1
serotonin NCCc1c[nH]c2ccc(O)cc12
melatonin COc1ccc2[nH]cc(CCNC(C)=O)c2c1
(S)-amphetamine C[C@H](N)Cc1ccccc1
(S)-methamphetamine CN[C@@H](C)Cc1ccccc1
(1R,2S)-ephedrine CN[C@@H](C)[C@H](O)c1ccccc1
pseudoephedrine CN[C@@H](C)[C@@H](O)c1ccccc1
mescaline COc1cc(CCN)cc(OC)c1OC
caffeine citrate component Cn1c(=O)c2c(ncn2C)n(C)c1=O
nicotine CN1CCC[C@H]1c1cccnc1
cotinine CN1C(=O)CC[C@H]1c1cccnc1
lidocaine CCN(CC)CC(=O)Nc1c(C)cccc1C
procaine CCN(CC)CCOC(=O)c1ccc(N)cc1
benzocaine CCOC(=O)c1ccc(N)cc1
diphenhydramine CN(C)CCOC(c1ccccc1)c1ccccc1
chlorpromazine CN(C)CCCN1c2ccccc2Sc2ccc(Cl)cc21
haloperidol O=C(CCCN1CCC(O)(c2ccc(Cl)cc2)CC1)c1ccc(F)cc1
fluoxetine CNCCC(Oc1ccc(C(F)(F)F)cc1)c1ccccc1
(S)-citalopram CN(C)CCC[C@@]1(c2ccc(F)cc2)OCc2cc(C#N)ccc21
sertraline CN[C@H]1CC[C@@H](c2ccc(Cl)c(Cl)c2)c2ccccc21
venlafaxine COc1ccc(C(CN(C)C)C2(O)CCCCC2)cc1
bupropion CC(NC(C)(C)C)C(=O)c1cccc(Cl)c1
diazepam CN1C(=O)CN=C(c2ccccc2)c2cc(Cl)ccc21
alprazolam Cc1nnc2n1-c1ccc(Cl)cc1C(c1ccccc1)=NC2
carbamazepine NC(=O)N1c2ccccc2C=Cc2ccccc21
phenytoin O=C1NC(=O)C(c2ccccc2)(c2ccccc2)N1
phenobarbital CCC1(c2ccccc2)C(=O)NC(=O)NC1=O
valproic acid CCCC(CCC)C(=O)O
gabapentin NCC1(CC(=O)O)CCCCC1
(S)-pregabalin CC(C)C[C@H](CN)CC(=O)O
levetiracetam CC[C@@H](C(N)=O)N1CCCC1=O
metformin CN(C)C(=N)N=C(N)N
glibenclamide COc1ccc(Cl)cc1C(=O)NCCc1ccc(S(=O)(=O)NC(=O)NC2CCCCC2)cc1
tolbutamide CCCCNC(=O)NS(=O)(=O)c1ccc(C)cc1
furosemide NS(=O)(=O)c1cc(C(=O)O)c(NCc2ccco2)cc1Cl
hydrochlorothiazide NS(=O)(=O)c1cc2c(cc1Cl)NCNS2(=O)=O
acetazolamide CC(=O)Nc1nnc(S(N)(=O)=O)s1
captopril C[C@@H](CS)C(=O)N1CCC[C@H]1C(=O)O
enalapril CCOC(=O)[C@H](CCc1ccccc1)N[C@@H](C)C(=O)N1CCC[C@H]1C(=O)O
lisinopril NCCCC[C@H](N[C@@H](CCc1ccccc1)C(=O)O)C(=O)N1CCC[C@H]1C(=O)O
losartan CCCCc1nc(Cl)c(CO)n1Cc1ccc(-c2ccccc2-c2nn[nH]n2)cc1
valsartan CCCCC(=O)N(Cc1ccc(-c2ccccc2-c2nn[nH]n2)cc1)[C@@H](C(C)C)C(=O)O
amlodipine CCOC(=O)C1=C(COCCN)NC(C)=C(C(=O)OC)C1c1ccccc1Cl
nifedipine COC(=O)C1=C(C)NC(C)=C(C(=O)OC)C1c1ccccc1[N+](=O)[O-]
verapamil COc1ccc(CCN(C)CCCC(C#N)(C(C)C)c2ccc(OC)c(OC)c2)cc1OC
diltiazem COc1ccc([C@@H]2Sc3ccccc3N(CCN(C)C)C(=O)[C@@H]2OC(C)=O)cc1
warfarin CC(=O)CC(c1ccccc1)c1c(O)c2ccccc2oc1=O
clopidogrel COC(=O)[C@@H](c1ccccc1Cl)N1CCc2sccc2C1
atorvastatin CC(C)c1c(C(=O)Nc2ccccc2)c(-c2ccccc2)c(-c2ccc(F)cc2)n1CC[C@@H](O)C[C@@H](O)CC(=O)O
simvastatin CCC(C)(C)C(=O)O[C@H]1C[C@@H](C)C=C2C=C[C@H](C)[C@H](CC[C@@H]3C[C@@H](O)CC(=O)O3)[C@@H]21
rosuvastatin CC(C)c1nc(N(C)S(C)(=O)=O)nc(-c2ccc(F)cc2)c1/C=C/[C@@H](O)C[C@@H](O)CC(=O)O
omeprazole COc1ccc2[nH]c(S(=O)Cc3ncc(C)c(OC)c3C)nc2c1
ranitidine CN/C(=C\[N+](=O)[O-])NCCSCc1ccc(CN(C)C)o1
cimetidine CN=C(NC#N)NCCSCc1nc[nH]c1C
loratadine CCOC(=O)N1CCC(=C2c3ccc(Cl)cc3CCc3cccnc32)CC1
cetirizine OC(=O)COCCN1CCN(C(c2ccccc2)c2ccc(Cl)cc2)CC1
sildenafil CCCc1nn(C)c2c(=O)[nH]c(-c3cc(S(=O)(=O)N4CCN(C)CC4)ccc3OCC)nc12
tadalafil CN1CC(=O)N2[C@H](Cc3c([nH]c4ccccc34)[C@H]2c2ccc3c(c2)OCO3)C1=O
imatinib Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1
gefitinib COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1
erlotinib COCCOc1cc2ncnc(Nc3cccc(C#C)c3)c2cc1OCCOC
methotrexate CN(Cc1cnc2nc(N)nc(N)c2n1)c1ccc(C(=O)N[C@@H](CCC(=O)O)C(=O)O)cc1
5-fluorouracil O=c1[nH]cc(F)c(=O)[nH]1
cyclophosphamide ClCCN(CCCl)P1(=O)NCCCO1
tamoxifen CC/C(=C(\c1ccccc1)c1ccc(OCCN(C)C)cc1)c1ccccc1
ciprofloxacin O=C(O)c1cn(C2CC2)c2cc(N3CCNCC3)c(F)cc2c1=O
levofloxacin C[C@H]1COc2c(N3CCN(C)CC3)c(F)cc3c(=O)c(C(=O)O)cn1c23
amoxicillin CC1(C)S[C@@H]2[C@H](NC(=O)[C@H](N)c3ccc(O)cc3)C(=O)N2[C@H]1C(=O)O
penicillin G CC1(C)S[C@@H]2[C@H](NC(=O)Cc3ccccc3)C(=O)N2[C@H]1C(=O)O
cefalexin CC1=C(C(=O)O)N2C(=O)[C@@H](NC(=O)[C@H](N)c3ccccc3)[C@H]2SC1
chloramphenicol O=C(N[C@H](CO)[C@H](O)c1ccc([N+](=O)[O-])cc1)C(Cl)Cl
sulfamethoxazole Cc1cc(NS(=O)(=O)c2ccc(N)cc2)no1
trimethoprim COc1cc(Cc2cnc(N)nc2N)cc(OC)c1OC
metronidazole Cc1ncc([N+](=O)[O-])n1CCO
fluconazole OC(Cn1cncn1)(Cn1cncn1)c1ccc(F)cc1F
acyclovir Nc1nc2c(ncn2COCCO)c(=O)[nH]1
oseltamivir CCOC(=O)C1=C[C@@H](OC(CC)CC)[C@H](NC(C)=O)[C@@H](N)C1
zidovudine-like stavudine Cc1cn([C@@H]2C=C[C@H](CO)O2)c(=O)[nH]c1=O
lamivudine Nc1ccn([C@@H]2CS[C@H](CO)O2)c(=O)n1
isoniazid acetyl CC(=O)NNC(=O)c1ccncc1
ethambutol CC[C@@H](CO)NCCN[C@@H](CC)CO
morphine CN1CC[C@]23c4c5ccc(O)c4O[C@H]2[C@@H](O)C=C[C@H]3[C@H]1C5
codeine COc1ccc2C[C@H]3N(C)CC[C@@]45[C@@H](Oc1c24)[C@@H](O)C=C[C@@H]35
naloxone C=CCN1CC[C@]23c4c5ccc(O)c4O[C@H]2C(=O)CC[C@@]3(O)[C@H]1C5
fentanyl CCC(=O)N(c1ccccc1)C1CCN(CCc2ccccc2)CC1
methadone CCC(=O)C(CC(C)N(C)C)(c1ccccc1)c1ccccc1
tramadol COc1cccc([C@@]2(O)CCCC[C@@H]2CN(C)C)c1
ketamine CNC1(c2ccccc2Cl)CCCCC1=O
cocaine COC(=O)[C@H]1[C@@H](OC(=O)c2ccccc2)C[C@@H]2CC[C@H]1N2C
atropine CN1[C@@H]2CC[C@H]1CC(OC(=O)C(CO)c1ccccc1)C2
scopolamine CN1[C@@H]2C[C@@H](OC(=O)[C@H](CO)c3ccccc3)C[C@H]1[C@H]1O[C@@H]21
quinine COc1ccc2nccc([C@@H](O)[C@@H]3C[C@@H]4CCN3C[C@@H]4C=C)c2c1
strychnine O=C1C[C@H]2OCC=C3CN4CC[C@]56[C@@H]4C[C@H]3[C@H]2[C@H]6N1c1ccccc15
reserpine-core yohimbine COC(=O)[C@H]1[C@@H](O)CC[C@H]2CN3CCc4c([nH]c5ccccc45)[C@@H]3C[C@@H]21
ergotamine-core lysergic acid CN1C[C@H](C(=O)O)C=C2c3cccc4[nH]cc(c34)C[C@@H]21
LSD CCN(CC)C(=O)[C@H]1C=C2c3cccc4[nH]cc(c34)C[C@@H]2N(C)C1
psilocybin CN(C)CCc1c[nH]c2cccc(OP(=O)(O)O)c12
capsaicin COc1cc(CNC(=O)CCCC/C=C/C(C)C)ccc1O
resveratrol Oc1ccc(/C=C/c2cc(O)cc(O)c2)cc1
curcumin COc1cc(/C=C/C(=O)CC(=O)/C=C/c2ccc(O)c(OC)c2)ccc1O
quercetin O=c1c(O)c(-c2ccc(O)c(O)c2)oc2cc(O)cc(O)c12
(-)-epicatechin Oc1cc(O)c2c(c1)O[C@H](c1ccc(O)c(O)c1)[C@H](O)C2
coumarin O=c1ccc2ccccc2o1
vanillin COc1cc(C=O)ccc1O
eugenol C=CCc1ccc(O)c(OC)c1
(R)-carvone C=C(C)[C@@H]1CC=C(C)C(=O)C1
(R)-limonene CC1=CC[C@@H](C(C)=C)CC1
(-)-menthol CC(C)[C@@H]1CC[C@@H](C)C[C@H]1O
(+)-camphor CC1(C)[C@@H]2CC[C@@]1(C)C(=O)C2
alpha-pinene CC1=CC[C@@H]2C[C@H]1C2(C)C
geraniol CC(C)=CCC/C(C)=C/CO
nerol CC(C)=CCC/C(C)=C\CO
citral E CC(C)=CCC/C(C)=C/C=O
farnesol CC(C)=CCC/C(C)=C/CC/C(C)=C/CO
retinol CC1=C(/C=C/C(C)=C/C=C/C(C)=C/CO)C(C)(C)CCC1
beta-carotene CC1=C(/C=C/C(C)=C/C=C/C(C)=C/C=C/C=C(C)/C=C/C=C(C)/C=C/C2=C(C)CCCC2(C)C)C(C)(C)CCC1
squalene CC(C)=CCC/C(C)=C/CC/C(C)=C/CC/C=C(C)/CC/C=C(C)/CCC=C(C)C
oleic acid CCCCCCCC/C=C\CCCCCCCC(=O)O
elaidic acid CCCCCCCC/C=C/CCCCCCCC(=O)O
linoleic acid CCCCC/C=C\C/C=C\CCCCCCCC(=O)O
arachidonic acid CCCCC/C=C\C/C=C\C/C=C\C/C=C\CCCC(=O)O
PGE2 CCCCC[C@H](O)/C=C/[C@H]1[C@H](O)CC(=O)[C@@H]1C/C=C\CCCC(=O)O
fumaric acid OC(=O)/C=C/C(=O)O
maleic acid OC(=O)/C=C\C(=O)O
trans-stilbene c1ccc(/C=C/c2ccccc2)cc1
cis-stilbene c1ccc(/C=C\c2ccccc2)cc1
E-2-pentene CC/C=C/C
Z-2-pentene CC/C=C\C
E-1,2-dichloroethene Cl/C=C/Cl
Z-1,2-dichloroethene Cl/C=C\Cl
E-crotonaldehyde C/C=C/C=O
methyl E-cinnamate COC(=O)/C=C/c1ccccc1
E,E-2,4-hexadienoic acid C/C=C/C=C/C(=O)O
E-but-2-enenitrile C/C=C/C#N
tiglic acid C/C=C(\C)C(=O)O
angelic acid C/C=C(/C)C(=O)O
E-3-methylpent-2-ene CC/C(C)=C/C
Z-cyclooctene C1=C\CCCCCC/1
cholesterol CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2[C@@H]3CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C
testosterone C[C@]12CC[C@H]3[C@@H](CCC4=CC(=O)CC[C@@]43C)[C@@H]1CC[C@@H]2O
estradiol C[C@]12CC[C@H]3c4ccc(O)cc4CC[C@@H]3[C@@H]1CC[C@@H]2O
progesterone CC(=O)[C@H]1CC[C@H]2[C@@H]3CCC4=CC(=O)CC[C@]4(C)[C@H]3CC[C@]12C
cortisol C[C@]12CCC(=O)C=C1CC[C@@H]1[C@@H]2[C@@H](O)C[C@@]2(C)[C@H]1CC[C@]2(O)C(=O)CO
dexamethasone C[C@@H]1C[C@H]2[C@@H]3CCC4=CC(=O)C=C[C@]4(C)[C@@]3(F)[C@@H](O)C[C@]2(C)[C@@]1(O)C(=O)CO
ethinylestradiol C#C[C@]1(O)CC[C@H]2[C@@H]3CCc4cc(O)ccc4[C@H]3CC[C@@]21C
cholic acid C[C@H](CCC(=O)O)[C@H]1CC[C@H]2[C@@H]3[C@H](O)C[C@@H]4C[C@H](O)CC[C@]4(C)[C@H]3C[C@H](O)[C@]12C
digitoxigenin C[C@]12CC[C@H](O)C[C@H]1CC[C@@H]1[C@@H]2CC[C@]2(C)[C@H](C3=CC(=O)OC3)CC[C@]12O
paclitaxel-core baccatin CC(=O)O[C@@H]1C(=O)[C@]2(C)[C@@H](O)C[C@H]3OC[C@@]3(OC(C)=O)[C@H]2[C@H](OC(=O)c2ccccc2)[C@]2(O)C[C@H](O)C(C)=C1C2(C)C
artemisinin C[C@@H]1CC[C@H]2[C@@H](C)C(=O)O[C@@H]3O[C@@]4(C)CC[C@@H]1[C@]32OO4
erythronolide-like macrolide core C[C@@H]1C[C@@](C)(O)[C@H](O)[C@@H](C)C(=O)[C@H](C)[C@@H](O)[C@H](C)C(=O)O[C@@H]1C
tetrodotoxin-like cyclitol O[C@@H]1[C@H](O)[C@@H](O)[C@H](N)[C@@H](O)[C@@H]1O
shikimic acid O[C@@H]1C=C(C(=O)O)C[C@@H](O)[C@H]1O
quinic acid O[C@@H]1C[C@](O)(C(=O)O)C[C@@H](O)[C@H]1O
biotin O=C(O)CCCC[C@@H]1SC[C@@H]2NC(=O)N[C@H]12
thiamine-like Cc1ncc(C[n+]2csc(CCO)c2C)c(N)n1
riboflavin Cc1cc2nc3c(=O)[nH]c(=O)nc-3n(C[C@H](O)[C@H](O)[C@H](O)CO)c2cc1C
folic acid Nc1nc2ncc(CNc3ccc(C(=O)N[C@@H](CCC(=O)O)C(=O)O)cc3)nc2c(=O)[nH]1
penicillamine CC(C)(S)[C@@H](N)C(=O)O
thalidomide O=C1CCC(N2C(=O)c3ccccc3C2=O)C(=O)N1
(S)-thalidomide O=C1CC[C@H](N2C(=O)c3ccccc3C2=O)C(=O)N1
mandelic acid (R) O[C@@H](C(=O)O)c1ccccc1
1,2-dimethylcyclohexane cis C[C@@H]1CCCC[C@@H]1C
1,2-dimethylcyclohexane trans C[C@@H]1CCCC[C@H]1C
1,4-dimethylcyclohexane cis C[C@H]1CC[C@@H](C)CC1
1,4-dimethylcyclohexane trans C[C@H]1CC[C@H](C)CC1
1,3-dimethylcyclopentane cis C[C@@H]1CC[C@H](C)C1
cis-decalin C1CC[C@H]2CCCC[C@H]2C1
trans-decalin C1CC[C@@H]2CCCC[C@H]2C1
2-chlorobutane (R) CC[C@@H](C)Cl
bromochlorofluoromethane F[C@H](Cl)Br
1-phenylethanol (S) C[C@H](O)c1ccccc1
1-phenylethylamine (R) C[C@@H](N)c1ccccc1
3-methylcyclohexanone (R) C[C@@H]1CCCC(=O)C1
2-methylbutanoic acid (S) CC[C@H](C)C(=O)O
glycidol (R) OC[C@@H]1CO1
propylene oxide (S) C[C@H]1CO1
BINOL-free 2,3-butanediol (R,R) C[C@@H](O)[C@@H](C)O
meso-2,3-butanediol C[C@@H](O)[C@H](C)O
2,4-pentanediol (R,R) C[C@@H](O)C[C@@H](C)O
meso-2,4-pentanediol C[C@@H](O)C[C@H](C)O
2,3,4-trihydroxyglutaric acid meso r O=C(O)[C@H](O)C(O)[C@@H](O)C(=O)O
xylitol OC[C@@H](O)C(O)[C@H](O)CO
ribitol OC[C@H](O)[C@H](O)[C@H](O)CO
D-arabitol OC[C@@H](O)[C@@H](O)[C@H](O)CO
# --- charged and zwitterions
ammonium [NH4+]
tetramethylammonium C[N+](C)(C)C
tetrabutylammonium CCCC[N+](CCCC)(CCCC)CCCC
pyridinium [nH+]1ccccc1
N-methylpyridinium C[n+]1ccccc1
imidazolium Cn1cc[n+](C)c1
acetate CC(=O)[O-]
benzoate [O-]C(=O)c1ccccc1
phenoxide [O-]c1ccccc1
methoxide C[O-]
ethylthiolate CC[S-]
hydroxide [OH-]
chloride [Cl-]
bromide [Br-]
fluoride [F-]
iodide [I-]
hydronium [OH3+]
glycine zwitterion [NH3+]CC(=O)[O-]
betaine C[N+](C)(C)CC(=O)[O-]
alanine zwitterion C[C@H]([NH3+])C(=O)[O-]
choline C[N+](C)(C)CCO
acetylcholine CC(=O)OCC[N+](C)(C)C
anilinium [NH3+]c1ccccc1
guanidinium NC(N)=[NH2+]
tropylium [cH+]1cccccc1
cyclopentadienide [cH-]1cccc1
triphenylcarbenium c1ccc([C+](c2ccccc2)c2ccccc2)cc1
tert-butyl cation C[C+](C)C
sulfate O=S(=O)([O-])[O-]
hydrogen sulfate O=S(=O)([O-])O
phosphate O=P([O-])([O-])[O-]
nitrate O=[N+]([O-])[O-]
carbonate O=C([O-])[O-]
bicarbonate O=C([O-])O
perchlorate [O-][Cl+3]([O-])([O-])[O-]
tetrafluoroborate F[B-](F)(F)F
cyanide [C-]#N
azide [N-]=[N+]=[N-]
thiocyanate [S-]C#N
oxalate dianion O=C([O-])C(=O)[O-]
citrate trianion O=C([O-])CC(O)(CC(=O)[O-])C(=O)[O-]
EDTA OC(=O)CN(CCN(CC(=O)O)CC(=O)O)CC(=O)O
pyridinium ylide C[N+]1=CC=CC=C1
trimethylsulfonium C[S+](C)C
trimethylsulfoxonium C[S+](C)(C)=O
tetraphenylphosphonium c1ccc([P+](c2ccccc2)(c2ccccc2)c2ccccc2)cc1
nitronium O=[N+]=O
diazonium N#[N+]c1ccccc1
# --- mixtures and salts
sodium acetate CC(=O)[O-].[Na+]
sodium chloride [Cl-].[Na+]
potassium bromide [Br-].[K+]
calcium chloride [Cl-].[Cl-].[Ca+2]
magnesium sulfate O=S(=O)([O-])[O-].[Mg+2]
sodium benzoate O=C([O-])c1ccccc1.[Na+]
sodium phenoxide [O-]c1ccccc1.[Na+]
sodium methoxide C[O-].[Na+]
lithium chloride [Cl-].[Li+]
ammonium chloride [Cl-].[NH4+]
triethylamine hydrochloride CCN(CC)CC.Cl
triethylammonium chloride CC[NH+](CC)CC.[Cl-]
pyridine hydrochloride Cl.c1ccncc1
methylamine hydrochloride CN.Cl
metformin hydrochloride CN(C)C(=N)N=C(N)N.Cl
sertraline hydrochloride CN[C@H]1CC[C@@H](c2ccc(Cl)c(Cl)c2)c2ccccc21.Cl
morphine sulfate CN1CC[C@]23c4c5ccc(O)c4O[C@H]2[C@@H](O)C=C[C@H]3[C@H]1C5.CN1CC[C@]23c4c5ccc(O)c4O[C@H]2[C@@H](O)C=C[C@H]3[C@H]1C5.O=S(=O)(O)O
sodium dodecyl sulfate CCCCCCCCCCCCOS(=O)(=O)[O-].[Na+]
potassium hydrogen phthalate O=C([O-])c1ccccc1C(=O)O.[K+]
disodium succinate O=C([O-])CCC(=O)[O-].[Na+].[Na+]
tetrabutylammonium bromide CCCC[N+](CCCC)(CCCC)CCCC.[Br-]
benzyltriethylammonium chloride CC[N+](CC)(CC)Cc1ccccc1.[Cl-]
trisodium citrate O=C([O-])CC(O)(CC(=O)[O-])C(=O)[O-].[Na+].[Na+].[Na+]
ethanol water CCO.O
benzene toluene c1ccccc1.Cc1ccccc1
acetic acid ethanol CC(=O)O.CCO
aspirin caffeine CC(=O)Oc1ccccc1C(=O)O.Cn1cnc2c1c(=O)n(C)c(=O)n2C
hydrate CuSO4 pentahydrate O.O.O.O.O.O=S(=O)([O-])[O-].[Cu+2]
pyridinium tosylate Cc1ccc(S(=O)(=O)[O-])cc1.c1cc[nH+]cc1
ammonium acetate CC(=O)[O-].[NH4+]
sodium hydroxide [OH-].[Na+]
HCl Cl
HBr Br
water O
hydrogen peroxide OO
ammonia N
hydrogen sulfide S
phosphine P
silane [SiH4]
borane-THF B.C1CCOC1
lithium aluminium hydride [AlH4-].[Li+]
sodium borohydride [BH4-].[Na+]
sodium hydride [H-].[Na+]
# --- isotopes
deuterium oxide [2H]O[2H]
CD3OD [2H]OC([2H])([2H])[2H]
CDCl3 [2H]C(Cl)(Cl)Cl
d6-DMSO [2H]C([2H])([2H])S(=O)C([2H])([2H])[2H]
d6-benzene [2H]c1c([2H])c([2H])c([2H])c([2H])c1[2H]
d5-phenyl toluene Cc1c([2H])c([2H])c([2H])c([2H])c1[2H]
13C-methanol [13CH3]O
13C-acetic acid 1 C[13C](=O)O
13C-acetic acid 2 [13CH3]C(=O)O
14C-glucose OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[13C@@H]1O
15N-ammonia [15NH3]
15N-aniline [15NH2]c1ccccc1
18O-water [18OH2]
tritiated water [3H]O
d3-methyl iodide [2H]C([2H])([2H])I
monodeuterio ethanol [2H]C(C)O
37Cl chlorobenzene [37Cl]c1ccccc1
18F-fluorobenzene [18F]c1ccccc1
11C-methyl choline [11CH3][N+](C)(C)CCO
d4-acetic acid [2H]OC(=O)C([2H])([2H])[2H]
deuterated amine [2H]N([2H])C
13C2 ethanol [13CH3][13CH2]O
13C6 benzene [13cH]1[13cH][13cH][13cH][13cH][13cH]1
2H-chloroform-like CD2Cl2 [2H]C([2H])(Cl)Cl
d8-toluene [2H]c1c([2H])c([2H])c(C([2H])([2H])[2H])c([2H])c1[2H]
N-15 glycine [15NH2]CC(=O)O
deuterated phenol OD [2H]Oc1ccccc1
13C urea N[13C](N)=O
# --- radicals
methyl radical [CH3]
ethyl radical C[CH2]
tert-butyl radical C[C](C)C
benzyl radical [CH2]c1ccccc1
hydroxyl radical [OH]
TEMPO CC1(C)CCCC(C)(C)N1[O]
nitric oxide [N]=O
nitrogen dioxide O=[N][O]
methoxy radical C[O]
phenoxy radical [O]c1ccccc1
allyl radical C=C[CH2]
chlorine atom [Cl]
# --- metals
methylmagnesium bromide C[Mg]Br
phenylmagnesium bromide Br[Mg]c1ccccc1
n-butyllithium CCCC[Li]
phenyllithium [Li]c1ccccc1
dimethylzinc C[Zn]C
diethylzinc CC[Zn]CC
trimethylaluminium C[Al](C)C
tetraethyllead CC[Pb](CC)(CC)CC
tributyltin chloride CCCC[Sn](Cl)(CCCC)CCCC
dimethylmercury C[Hg]C
methylmercury chloride C[Hg]Cl
sodium methoxide covalent CO[Na]
potassium tert-butoxide covalent CC(C)(C)O[K]
lithium diisopropylamide CC(C)N([Li])C(C)C
sodium acetate covalent CC(=O)O[Na]
zinc chloride Cl[Zn]Cl
iron(III) chloride Cl[Fe](Cl)Cl
titanium tetrachloride Cl[Ti](Cl)(Cl)Cl
copper(II) acetate CC(=O)O[Cu]OC(C)=O
magnesium oxide-free magnesium ethoxide CCO[Mg]OCC
silver nitrate O=[N+]([O-])O[Ag]
trimethylsilyl chloride C[Si](C)(C)Cl
tetramethyltin C[Sn](C)(C)C
triphenylbismuth c1ccc([Bi](c2ccccc2)c2ccccc2)cc1
sodium cyanide covalent N#C[Na]
lithium chloride covalent Cl[Li]
calcium chloride covalent Cl[Ca]Cl
aluminium chloride Cl[Al](Cl)Cl
boron trifluoride FB(F)F
trimethylborate COB(OC)OC
phenylboronic acid OB(O)c1ccccc1
germane-tetramethyl C[Ge](C)(C)C
triphenylarsine c1ccc([As](c2ccccc2)c2ccccc2)cc1
diphenyl diselenide c1ccc([Se][Se]c2ccccc2)cc1
""".strip()


def stereo_spec(m):
    """The stereo column for `m`, and `m` with every stereogenic double bond
    given the geometry of a 3D embedding (a drawing always shows one).
    Tetrahedral centres keep the configuration (or lack of it) of the SMILES."""
    centres = [
        a.GetIdx()
        for a in m.GetAtoms()
        if a.GetChiralTag() in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
    ]
    has_double = any(b.GetBondType() == Chem.BondType.DOUBLE for b in m.GetBonds())
    if not centres and not has_double:
        return "-", m
    mh = Chem.AddHs(m)
    ok = False
    for seed in (42, 7, 99, 1234):
        ps = AllChem.ETKDGv3()
        ps.randomSeed = seed
        if AllChem.EmbedMolecule(mh, ps) == 0:
            ok = True
            break
        ps.useRandomCoords = True
        if AllChem.EmbedMolecule(mh, ps) == 0:
            ok = True
            break
    if not ok:
        raise ValueError("embedding failed")
    chk = Chem.Mol(mh)
    Chem.AssignStereochemistryFrom3D(chk)
    n = m.GetNumAtoms()
    fin = Chem.Mol(m)
    for b in fin.GetBonds():
        b2 = chk.GetBondBetweenAtoms(b.GetBeginAtomIdx(), b.GetEndAtomIdx())
        if b.GetBondType() == Chem.BondType.DOUBLE and b2.GetStereo() != Chem.BondStereo.STEREONONE:
            sa = [x for x in b2.GetStereoAtoms()]
            if all(x < n for x in sa):
                b.SetStereoAtoms(sa[0], sa[1])
                b.SetStereo(b2.GetStereo())
    Chem.AssignStereochemistry(fin, cleanIt=True, force=True)
    want = Chem.FindMolChiralCenters(m, includeUnassigned=False, useLegacyImplementation=False)
    got = Chem.FindMolChiralCenters(chk, includeUnassigned=False, useLegacyImplementation=False)
    if want != [c for c in got if c[0] < n and c[0] in dict(want)]:
        raise ValueError("embedding lost stereo")
    conf = mh.GetConformer()
    pos = lambda i: conf.GetAtomPosition(i)
    items = []
    for c in centres:
        a = mh.GetAtomWithIdx(c)
        heavy = sorted(x.GetIdx() for x in a.GetNeighbors() if x.GetIdx() < n)
        hs = [x.GetIdx() for x in a.GetNeighbors() if x.GetIdx() >= n]
        order = heavy + hs
        if len(order) != 4:
            continue
        p0 = pos(c)
        v = []
        for j in order:
            d = pos(j) - p0
            d.Normalize()
            v.append(d)
        r = [v[k] - v[3] for k in range(3)]
        vol = r[0].DotProduct(r[1].CrossProduct(r[2]))
        items.append(f"t{c}{'+' if vol > 0 else '-'}")
    for b in fin.GetBonds():
        if b.GetBondType() != Chem.BondType.DOUBLE or b.GetStereo() == Chem.BondStereo.STEREONONE:
            continue
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        ai, aj = fin.GetAtomWithIdx(i), fin.GetAtomWithIdx(j)
        if ai.GetDegree() < 2 or aj.GetDegree() < 2:
            continue
        ti = max(x.GetIdx() for x in ai.GetNeighbors() if x.GetIdx() != j)
        tj = max(x.GetIdx() for x in aj.GetNeighbors() if x.GetIdx() != i)
        di = pos(ti) - pos(i)
        dj = pos(tj) - pos(j)
        axis = pos(j) - pos(i)
        axis.Normalize()
        di = di - axis * di.DotProduct(axis)
        dj = dj - axis * dj.DotProduct(axis)
        items.append(f"b{min(i, j)}-{max(i, j)}{'c' if di.DotProduct(dj) > 0 else 't'}")
    return (" ".join(items) if items else "-"), fin


def main():
    out = []
    seen = set()
    for line in CORPUS.splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        name, smi = line.rsplit(" ", 1)
        m0 = Chem.MolFromSmiles(smi)
        if m0 is None:
            print(f"bad SMILES {name}: {smi}", file=sys.stderr)
            continue
        # Atom order of the written SMILES becomes the atom order.
        flat = Chem.Mol(m0)
        Chem.Kekulize(flat, clearAromaticFlags=True)
        tmp = Chem.Mol(flat)
        Chem.RemoveStereochemistry(tmp)
        bare = Chem.MolToSmiles(tmp, kekuleSmiles=True, canonical=True)
        order = list(tmp.GetPropsAsDict(True, True)["_smilesAtomOutputOrder"])
        ren = Chem.RenumberAtoms(flat, order)
        Chem.AssignStereochemistry(ren, cleanIt=True, force=True)
        chk = Chem.Mol(ren)
        Chem.SanitizeMol(chk)
        if Chem.MolToSmiles(chk) != Chem.MolToSmiles(m0):
            print(f"renumbering changed {name}", file=sys.stderr)
            continue
        try:
            st, fin = stereo_spec(ren)
        except ValueError as e:
            print(f"{name}: {e}", file=sys.stderr)
            continue
        inchi = Chem.MolToInchi(fin)
        key = Chem.InchiToInchiKey(inchi)
        if (inchi, bare) in seen:
            print(f"duplicate {name}", file=sys.stderr)
            continue
        seen.add((inchi, bare))
        out.append(f"{name}\t{bare}\t{st}\t{inchi}\t{key}")
    # The repository keeps LF line endings, also on Windows.
    sys.stdout.reconfigure(newline="\n")
    sys.stdout.write("# InChI reference corpus (R5-3). Generated by tools/inchi_corpus.py with the IUPAC InChI library bundled in RDKit.\n")
    sys.stdout.write("# name\tSMILES (no stereo, Bondpaper atom order)\tstereo\tstandard InChI\tInChIKey\n")
    for o in out:
        sys.stdout.write(o + "\n")
    print(f"{len(out)} entries", file=sys.stderr)


if __name__ == "__main__":
    main()
