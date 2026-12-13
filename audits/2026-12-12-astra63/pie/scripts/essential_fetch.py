"""Auxiliary day-6 file for identity and duplicate checks only."""
import gwps_fetch as source
from common import *
source.name='ReplogleWeissman2022_K562_essential.h5ad'
source.u='https://zenodo.org/records/7041849/files/'+source.name
source.path=work/source.name
source.md5='d8cba17576d1a8afc0f7d71b79cad0f7'
source.size=1546729675
source.tag='essential'
os.environ['GWPS_STREAMS']='3'
if __name__=='__main__':source.main()
