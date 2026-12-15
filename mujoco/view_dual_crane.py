"""Interactive MuJoCo viewer for the dual-crane models."""

import argparse
import math
import os
from pathlib import Path
from queue import SimpleQueue
import sys
import time

if os.name == "nt":
    runtime = Path(os.environ["LOCALAPPDATA"]) / "MuJoCo" / "dualcrane-runtime"
    if runtime.is_dir():
        sys.path.insert(0, str(runtime))

import glfw
import mujoco as mj
from mujoco import viewer
import numpy as np


class CraneModel:
    def __init__(self, path):
        self.model = mj.MjModel.from_xml_path(str(path))
        self.data = mj.MjData(self.model)
        m = self.model
        self.beam_id = m.body("suspended_beam").id
        self.initial_mass = float(m.body_mass[self.beam_id])
        self.initial_inertia = m.body_inertia[self.beam_id].copy()
        # Per-crane order: theta (degrees), phi (degrees), cable length (metres).
        self.control_speed = np.tile([10.0, 7.0, 0.55], 2)
        self.control_acceleration = np.tile([25.0, 16.0, 0.8], 2)
        self.applied_ctrl = self.data.ctrl.copy()
        self.control_velocity = np.zeros_like(self.applied_ctrl)
        self.cables = {}
        for index in (1, 2):
            crane = f"c{index}"
            actuator = m.actuator(f"l{index}").id
            nominal_length = m.actuator_biasprm[actuator, 0] / m.actuator_gainprm[actuator, 0]
            self.cables[actuator] = (
                nominal_length, m.site(f"{crane}_tip").id, m.site(f"{crane}_beam_end").id
            )
            m.actuator_biastype[actuator] = mj.mjtBias.mjBIAS_USER
        mj.set_mjcb_act_bias(self.cable_bias)
        self.forward()

    def close(self):
        mj.set_mjcb_act_bias(None)

    def sync_controls(self):
        self.applied_ctrl[:] = self.data.ctrl
        self.control_velocity.fill(0)

    def step(self):
        dt = self.model.opt.timestep
        lower, upper = self.model.actuator_ctrlrange.T
        target = np.clip(self.data.ctrl, lower, upper)
        error = target - self.applied_ctrl
        desired_velocity = np.clip(2.0 * error, -self.control_speed, self.control_speed)
        acceleration = np.clip(
            8.0 * (desired_velocity - self.control_velocity),
            -self.control_acceleration, self.control_acceleration,
        )
        self.control_velocity += dt * acceleration
        next_ctrl = self.applied_ctrl + dt * self.control_velocity
        np.clip(next_ctrl, lower, upper, out=self.applied_ctrl)
        self.control_velocity[next_ctrl != self.applied_ctrl] = 0.0
        self.evaluate(mj.mj_step)

    def forward(self):
        self.evaluate(mj.mj_forward)

    def evaluate(self, dynamics):
        # Keep the sliders at their targets while MuJoCo applies the ramped commands.
        target = self.data.ctrl.copy()
        self.data.ctrl[:] = self.applied_ctrl
        try:
            dynamics(self.model, self.data)
        finally:
            self.data.ctrl[:] = target

    def paid_length(self, actuator):
        return self.cables[actuator][0] + self.applied_ctrl[actuator]

    def cable_bias(self, m, d, actuator):
        rest_bias, spring_bias = m.actuator_biasprm[actuator, :2]
        stretch = d.actuator_length[actuator] - self.paid_length(actuator)
        # Ramp in damping after the slack is taken up.
        damping_factor = min(1.0, max(0.0, stretch / 0.001))
        return (rest_bias + spring_bias * d.actuator_length[actuator]
                - 17000.0 * damping_factor * d.actuator_velocity[actuator])

    def set_payload_mass(self, mass):
        if not math.isfinite(mass) or mass <= 0:
            raise ValueError("Payload mass must be positive and finite.")
        m, d = self.model, self.data
        state_type = mj.mjtState.mjSTATE_INTEGRATION
        state = np.empty(mj.mj_stateSize(m, state_type))
        mj.mj_getState(m, d, state, state_type)
        m.body_mass[self.beam_id] = mass
        m.body_inertia[self.beam_id] = self.initial_inertia * (mass / self.initial_mass)
        mj.mj_setConst(m, d)
        mj.mj_setState(m, d, state, state_type)
        d.qacc_warmstart.fill(0)
        self.forward()


def cable_points(tip, end, length):
    """Draw slack as a bowed line with the paid-out length, for display."""
    chord = end - tip
    distance = np.linalg.norm(chord)
    if length <= distance + 1e-5 or distance < 1e-9:
        return np.array([tip, end])

    axis = chord / distance
    down = np.array([0.0, 0.0, -1.0])
    sag = down - np.dot(down, axis) * axis
    if np.linalg.norm(sag) < 0.15:
        # Show the bend from the overview camera even for a vertical span.
        side = np.array([1.0, 0.0, 0.0])
        sag = side - np.dot(side, axis) * axis
    sag /= np.linalg.norm(sag)
    u = np.linspace(0.0, 1.0, 25)[:, None]
    straight = tip + u * chord
    bend = 4 * u * (1 - u) * sag
    low, high = 0.0, length / 2
    for _ in range(16):
        midpoint = (low + high) / 2
        points = straight + midpoint * bend
        arc_length = np.linalg.norm(np.diff(points, axis=0), axis=1).sum()
        if arc_length < length:
            low = midpoint
        else:
            high = midpoint
    return straight + (low + high) / 2 * bend


def draw_cables(crane, scene):
    m, d = crane.model, crane.data
    scene.ngeom = 0
    labels = []
    for actuator, (_, tip, end) in crane.cables.items():
        length = crane.paid_length(actuator)
        distance = float(d.actuator_length[actuator])
        tension = max(0.0, -float(d.actuator_force[actuator]))
        points = cable_points(d.site_xpos[tip], d.site_xpos[end], length)
        slack = length > distance + 1e-5
        color = np.array([1.0, 0.65, 0.18, 1.0] if slack else [0.92, 0.96, 1.0, 1.0])
        for start, finish in zip(points[:-1], points[1:]):
            geom = scene.geoms[scene.ngeom]
            mj.mjv_initGeom(geom, mj.mjtGeom.mjGEOM_CAPSULE,
                            np.zeros(3), np.zeros(3), np.eye(3).ravel(), color)
            mj.mjv_connector(geom, mj.mjtGeom.mjGEOM_CAPSULE, 0.035, start, finish)
            scene.ngeom += 1
        label = "CHUNG" if slack else ("CANG" if tension > 1.0 else "HET CHUNG")
        labels.append(f"{label}  {tension / 1000:.2f} kN")
    return labels


def ask_payload_mass(current_mass):
    import tkinter as tk
    from tkinter import simpledialog

    window = tk.Tk()
    window.withdraw()
    window.attributes("-topmost", True)
    try:
        return simpledialog.askfloat(
            "Khoi luong tai", "Nhap khoi luong dam (kg)",
            initialvalue=current_mass, minvalue=0.001, parent=window,
        )
    finally:
        window.destroy()


def demo_length(elapsed):
    def smoothstep(value):
        value = max(0.0, min(value, 1.0))
        return value * value * (3.0 - 2.0 * value)

    if elapsed <= 4.0:
        return 1.25 * smoothstep(elapsed / 2.0)
    return 1.25 - 2.5 * smoothstep((elapsed - 4.0) / 4.0)


def reset_overview(camera, model, data, overview_id):
    camera.type = mj.mjtCamera.mjCAMERA_FREE
    camera.fixedcamid = -1
    camera.trackbodyid = -1
    camera.lookat[:] = model.stat.center
    direction = camera.lookat - data.cam_xpos[overview_id]
    camera.distance = np.linalg.norm(direction)
    camera.azimuth = math.degrees(math.atan2(direction[1], direction[0]))
    camera.elevation = math.degrees(math.atan2(direction[2], np.linalg.norm(direction[:2])))


def run(crane):
    m, d = crane.model, crane.data
    keys = SimpleQueue()
    paused = False
    demo = False
    frame_period = 1 / 60
    overview_id = m.camera("overview").id
    m.vis.global_.fovy = m.cam_fovy[overview_id]
    with viewer.launch_passive(m, d, key_callback=keys.put,
                               show_left_ui=False, show_right_ui=True) as window:
        with window.lock():
            window.opt.flags[mj.mjtVisFlag.mjVIS_TENDON] = False
            reset_overview(window.cam, m, d, overview_id)
        while window.is_running():
            frame_start = time.monotonic()
            while not keys.empty():
                key = keys.get_nowait()
                if key == glfw.KEY_SPACE:
                    paused = not paused
                elif key in (glfw.KEY_D, glfw.KEY_R):
                    mj.mj_resetDataKeyframe(m, d, m.key("start").id)
                    crane.sync_controls()
                    demo = key == glfw.KEY_D
                    paused = False
                elif key == glfw.KEY_M:
                    mass = ask_payload_mass(float(m.body_mass[crane.beam_id]))
                    if mass is not None:
                        with window.lock():
                            crane.set_payload_mass(mass)
                elif key == glfw.KEY_V:
                    with window.lock():
                        reset_overview(window.cam, m, d, overview_id)
            if not paused:
                for _ in range(round(frame_period / m.opt.timestep)):
                    if demo:
                        for actuator in crane.cables:
                            d.ctrl[actuator] = demo_length(d.time)
                        demo = d.time < 8.0
                    crane.step()

            crane.forward()
            with window.lock():
                labels = draw_cables(crane, window.user_scn)
            window.set_texts((
                None, mj.mjtGridPos.mjGRID_TOPLEFT,
                "Tai (M de doi)\nCap 1\nCap 2\nControl: gia tri dich\nD: chay thu | R: ve dau | V: goc tong quan",
                f"{m.body_mass[crane.beam_id]:g} kg\n{labels[0]}\n{labels[1]}",
            ))
            simulation_time = d.time
            window.sync()
            if d.time < simulation_time:
                crane.sync_controls()
            time.sleep(max(0.0, frame_period - (time.monotonic() - frame_start)))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("model", type=Path)
    args = parser.parse_args()
    crane = CraneModel(args.model)
    try:
        run(crane)
    finally:
        crane.close()


if __name__ == "__main__":
    main()
