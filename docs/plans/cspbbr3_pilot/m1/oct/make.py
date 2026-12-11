import os
import kristyx as k
here = os.path.dirname(os.path.abspath(__file__))
for n in ["Cs4PbBr6_oct_Td_4.0", "Cs4PbBr6_latticecut", "Cs3PbBr5_sqpyr_dropHigh_4.0_r1", "Cs3PbBr5_sqpyr_dropLow_4.0"]:
    k.load(os.path.join(here, n + ".xyz")); k.clear_reps()
    k.add_rep("all", style="ballstick", color="type")
    k.save_session(os.path.join(here, n + ".kristyx"))
