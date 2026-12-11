import glob, os
import kristyx as k
here = os.path.dirname(os.path.abspath(__file__))
for f in sorted(glob.glob(os.path.join(here, "..", "traj", "*.extxyz"))):
    name = os.path.basename(f)[:-7]
    k.load(os.path.abspath(f))
    k.clear_reps()
    k.add_rep("element Pb", style="polyhedra", color="type", opacity=0.45)
    k.add_rep("all", style="ballstick", color="type")
    k.add_rep("off_site == 1", style="spheres", rgb=(0.1, 0.9, 0.2), scale=0.45, opacity=0.9)
    k.save_session(os.path.join(here, name + ".kristyx"))
    print(name, k.nframes(), k.reps() if name == "cut_m27_k27" else "")
