"""Rebuild the six Communications Biology main figures at manuscript width."""
from pathlib import Path
import subprocess
import sys
from journal_figures import OUT, configure_type, figure2, figure3, figure4, figure5, figure6

if __name__ == "__main__":
    configure_type()
    OUT.mkdir(parents=True, exist_ok=True)
    subprocess.run([sys.executable, str(Path(__file__).with_name("draw_figure1_v18.py"))],check=True)
    for draw in (figure2, figure3, figure4, figure5, figure6):
        draw()
