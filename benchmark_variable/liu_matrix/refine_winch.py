"""Separate integration, linkage inertia and differencing errors on a shared grid."""
import csv
import json

import numpy as np

from compare_mujoco import OUT, ConstrainedCrane, derivatives, high_order_derivatives


def main():
    case = json.loads((OUT/"winch_comparison_input.json").read_text(encoding="utf-8-sig"))
    matlab = np.genfromtxt(OUT/"variable_trajectory.csv", delimiter=",", names=True)
    case["sampling"] = 0.01
    fields = ("px","py","pz","a_px","a_py","a_pz","T1","T2","alpha1","alpha2","alpha3","chi")
    reference = np.column_stack([matlab[key][::2] for key in fields])
    groups = {"position":slice(0,3),"acceleration":slice(3,6),"tension":slice(6,8),"angles":slice(8,12)}
    rows = []
    for label, method, scale in (("original",derivatives,1.0),
                                 ("five_point",high_order_derivatives,1.0),
                                 ("reduced_inertia",high_order_derivatives,0.001)):
        crane = ConstrainedCrane(case,method,scale)
        previous = None
        for ms in (10,5,2.5,1.25,.625,.3125):
            data = crane.run(ms/1000)
            np.testing.assert_allclose(data[:,0],matlab["t"][::2],atol=1e-12,rtol=0)
            assert data[:,28:30].min()>0
            assert np.max(np.abs(data[:,6:8]-data[:,-3:-1]))<1e-12
            values = data[:,[30,31,32,36,37,38,28,29,5,39,40,41]]
            for key, selection in groups.items():
                delta = values[:,selection]-reference[:,selection]
                change = "" if previous is None else np.max(np.abs(values[:,selection]-previous[:,selection]))
                rows.append([label,ms,key,np.max(np.abs(delta)),np.sqrt(np.mean(delta**2)),change])
            previous = values
            print(label,ms,*(f"{r[3]:.4g}" for r in rows[-4:]),flush=True)
    with (OUT/"winch_refinement.csv").open("w",newline="") as file:
        writer = csv.writer(file)
        writer.writerow(["variant","step_ms","group","max_abs","rmse","difference_from_2h"])
        writer.writerows(rows)


if __name__ == "__main__":
    main()
