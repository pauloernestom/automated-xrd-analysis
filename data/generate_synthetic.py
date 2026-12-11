from pathlib import Path
import numpy as np
from xrd_analysis import synthetic_pattern

if __name__ == "__main__":
    x, y, truth = synthetic_pattern()
    np.savetxt(Path(__file__).with_name("synthetic.csv"), np.c_[x,y], delimiter=",", header="two_theta_deg,intensity", comments="")
