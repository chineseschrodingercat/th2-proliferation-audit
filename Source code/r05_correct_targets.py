"""Apply the documented pDC nomenclature correction to the immutable preregistered map."""
import pandas as pd
from r05_metadata import P
def main():
    old=pd.read_csv(P/"r05_signature_targets.tsv",sep="\t")
    subset=old.signature.eq("Charoentong_S6|Plasmacytoid dendritic cell")
    assert subset.sum()==1 and old.loc[subset,"target"].item()=="BP"
    old.loc[subset,"target"]="MY"
    assert set(old.loc[old.cell_type.str.contains("dendritic|^pDC$",case=False,regex=True),"target"])=={"MY"}
    old.to_csv(P/"r05_signature_targets_corrected.tsv",sep="\t",index=False)
if __name__=="__main__":main()
