"""Chronologer's own predictions for the peptides in chronologer_published_percent_acn.tsv.

Run once, outside this repository's build, to produce that file; the tests never run it. See
PROVENANCE_chronologer_published.txt for the commit, the weights and their checksums.

    python make_chronologer_reference.py <Chronologer_20220601193755.pt> <out.tsv>

It rebuilds the architecture of searlelab/chronologer (src/chronologer/model.py and
chronologer_utils/core_layers.py) rather than importing that package, and loads the published state
dict with strict=True, so every parameter name and shape has to match what it rebuilds. The token
table below is that repository's chronologer_utils/tensorize.py, residues and aa_to_int.
"""
import sys, torch, torch.nn as nn
weights, out = sys.argv[1], sys.argv[2]

residues = list('ACDEFGHIKLMNPQRSTVWY') + list('cmdestyabunopqrxz') + ['-','^','(',')','&','*','_'] + list('0123456789')
aa_to_int = dict(zip(residues, range(1, len(residues)+1)))

def conv_unit(i,o,k,d):
    return nn.Sequential(nn.Conv1d(i,o,k,dilation=d,padding='same'), nn.BatchNorm1d(o))
def resnet_unit(i,o,k,d):
    return nn.Sequential(conv_unit(i,o,k,d), nn.ReLU(inplace=True))
class resnet_block(nn.Module):
    def __init__(self, i, o, k, d):
        super().__init__()
        self.in_channels, self.out_channels = i, o
        self.process_blocks = nn.Sequential(resnet_unit(i,o,1,d), resnet_unit(o,o,k,d))
        self.activate = nn.ReLU(inplace=True)
        self.shortcut = conv_unit(i,o,1,d)
        self.term_block = nn.Identity()
    def forward(self, x):
        residual = x
        if self.in_channels != self.out_channels: residual = self.shortcut(x)
        x = self.process_blocks(x); x = self.term_block(x); x = x + residual
        return self.activate(x)
class chronologer_model(nn.Module):
    def __init__(self, vec_length, n_states, embed_dim, n_blocks, kernel, drop_rate):
        super().__init__()
        self.seq_embed = nn.Embedding(n_states, embed_dim, padding_idx=0)
        self.resnet_blocks = nn.Sequential(*[resnet_block(embed_dim, embed_dim, kernel, d+1) for d in range(n_blocks)])
        self.dropout = nn.Dropout(drop_rate); self.flatten = nn.Flatten()
        self.output = nn.Linear(vec_length*embed_dim, 1)
    def forward(self, x):
        x = self.seq_embed(x).transpose(1,-1)
        x = self.resnet_blocks(x); x = self.dropout(x); x = self.flatten(x)
        return self.output(x)

model = chronologer_model(52, len(residues)+1, 64, 3, 7, 0.1)
sd = torch.load(weights, map_location='cpu')
model.load_state_dict(sd, strict=True)   # strict: names and shapes must match exactly
model.eval()

coded = ["-PEPTIDE_","-SAMPLER_","-ELVISLIVESK_","-PEPTIDEK_","-ACDEFGHIKLMNPQRSTVWY_",
 "-PEPmTIDE_","-PEPcTIDE_","-PEPsTIDER_","-PEPtTIDER_","-PEPyTIDER_",
 "-PEPTIDEa_","-PEPTIDEb_","-PEPTIDEu_","-PEPTIDEn_","-PEPTIDEo_",
 "-PEPTIDEp_","-PEPTIDEq_","-PEPTIDEr_","-PEPTIDEx_","-PEPTIDEz_",
 "^SAMPLER_","(ePTIDEK_",")dAMPLER_","&SAMPLERK_","*SAMPLERK_",
 "-"+"A"*50+"_",
 "-LGEYGFQNALIVR_","-YICDNQDTISSK_","-HLVDEPQNLIK_","-DLGEEHFK_",
 "-LVNELTEFAK_","-YLYEIAR_","-TCVADESHAGCEK_","-SLHTLFGDELCK_",
 "-0AMPLER_","-1AMPLER_","-PEPTIDE5_","-PEPTIDE9_"]

def arr(s):
    v = [aa_to_int[c] for c in s]
    return v + [0]*(52-len(v))

import numpy as np
x = torch.tensor(np.asarray([arr(s) for s in coded], 'int64'))
with torch.no_grad():
    one = [float(model(x[i:i+1])[0,0]) for i in range(len(coded))]   # batch 1, as mzLib's PredictCore
    batched = model(x).T[0].tolist()
with open(out, 'w', newline='\n') as f:
    f.write("CodedPeptideSeq\tPred_HI\n")          # the column names Chronologer's own Predict_RT.py writes
    for coded_seq, value in zip(coded, one):
        f.write("%s\t%.7g\n" % (coded_seq, value))  # float32 carries about 7 significant digits
print("rows", len(coded), "torch", torch.__version__,
      "| batch-1 vs batched, max abs difference:", max(abs(a - b) for a, b in zip(one, batched)))
