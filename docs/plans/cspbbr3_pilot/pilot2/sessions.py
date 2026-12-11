import glob, os
import kristyx as k
here = os.path.dirname(os.path.abspath(__file__))
os.makedirs(os.path.join(here, "built_sessions"), exist_ok=True)
for f in sorted(glob.glob(os.path.join(here, "in", "*.xyz"))):
    k.load(f); k.clear_reps()
    k.add_rep("element Pb", style="polyhedra", color="type", opacity=0.45)
    k.add_rep("all", style="ballstick", color="type")
    k.add_rep("element Cl", style="spheres", rgb=(0.1, 0.9, 0.2), scale=0.5, opacity=0.9)
    k.save_session(os.path.join(here, "built_sessions", os.path.basename(f)[:-4] + ".kristyx"))
