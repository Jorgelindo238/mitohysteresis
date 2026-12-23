from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent))
from supplement import render
if __name__=='__main__':
    render((here/'supplement_final.html').read_text(encoding='utf8'),Path('Supplementary_Information.pdf'),'Supplementary Information')
