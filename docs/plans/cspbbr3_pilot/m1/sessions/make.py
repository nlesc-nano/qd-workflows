import glob, os
import kristyx as k
here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
for f in sorted(glob.glob(os.path.join(here, "out", "*_best.xyz"))):
    k.load(f); k.clear_reps()
    k.add_rep("all", style="ballstick", color="type")
    k.save_session(os.path.join(here, "sessions", os.path.basename(f)[:-9] + ".kristyx"))
