"""Compatibility entrypoint: rebuild figures from the canonical CSV tables."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'plotting'/'code'))
from figure_plot import main
if __name__=='__main__':main()
