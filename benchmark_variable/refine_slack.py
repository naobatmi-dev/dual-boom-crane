"""Refine timestep and energy sampling through the cable catch events."""

import json

import numpy as np

from variable_mujoco import FIELDS, OUT, P, Simulator, build_xml
from verify_variable import csv_file, energy_error, read


def main():
    suite=json.loads((OUT/"inputs.json").read_text())
    xml=build_xml()
    rows=[]
    for case in suite["cases"]:
        name=case["name"]
        if name not in ("one_slack","both_slack"):
            continue
        ref=read(name,"matlab")
        dense_dt=P["mj_dt"][-1]/2
        sample_dt=P["sample_dt"]/10
        trace=Simulator(xml,suite,case,dense_dt).run(sample_dt)
        data=dict(zip(FIELDS,trace.T))
        np.testing.assert_allclose(ref["time"],data["time"][::10],atol=1e-9)
        peak=lambda fields:max(np.max(np.abs(ref[f]-data[f][::10])) for f in fields)
        duration=energy_error(data)
        rows.append([name,dense_dt,sample_dt,duration,peak(("T1","T2")),peak(("a_px","a_py","a_pz")),
                     energy_error(read(name,"mj2"))])
        fields=("time","l1","l2","r1","r2","T1","T2","a_pz","energy","power")
        np.savetxt(OUT/f"{name}_dense.csv",np.column_stack([data[f] for f in fields]),delimiter=",",
                   header=",".join(fields),comments="",fmt="%.13g")
        print(name,"dense energy residual",duration)
    csv_file(OUT/"refinement.csv",
             ["case","mj_dt_s","output_dt_s","energy_residual_J","max_tension_error_N",
              "max_load_acc_error_m_s2","energy_residual_5ms_J"],rows)


if __name__=="__main__":
    main()
