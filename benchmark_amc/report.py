"""Create numerical acceptance tables, figures and the Vietnamese report."""

import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


ROOT = Path(__file__).resolve().parent
OUT = ROOT / "output"
P = json.loads((ROOT/"config.json").read_text())
GROUPS = {
    "angle": ("rad", ["theta1","phi1","theta2","phi2"], "Góc khớp"),
    "angle_rate": ("rad/s", ["dtheta1","dphi1","dtheta2","dphi2"], "Vận tốc góc khớp"),
    "angle_accel": ("rad/s²", ["ddtheta1","ddphi1","ddtheta2","ddphi2"], "Gia tốc góc khớp"),
    "pos": ("m", ["px","py","pz"], "Tâm tải"),
    "vel": ("m/s", ["vx","vy","vz"], "Vận tốc tâm tải"),
    "acc": ("m/s²", ["ax","ay","az"], "Gia tốc tâm tải"),
    "hook": ("m", ["c1x","c1y","c1z","c2x","c2y","c2z"], "Điểm móc"),
    "attitude": ("rad", ["sway1","sway2","tilt","yaw"], "Góc cáp và tải"),
    "tension": ("N", ["T1","T2"], "Lực căng cáp"),
    "length": ("m", ["length1","length2"], "Khoảng cách hai đầu cáp"),
}
MODES = ("baseline","matched","fine","torque","step_delta")
COLORS = ("#226287","#c77928","#248873","#8360a1","#a44948","#5f6c7c")


def read(path):
    with path.open(encoding="utf-8-sig") as file:
        fields = next(csv.reader(file))
    data = np.loadtxt(path,delimiter=",",skiprows=1)
    return {col:data[:,i] for i,col in enumerate(fields)}


def put_csv(path, header, rows):
    with path.open("w",encoding="utf-8-sig",newline="") as file:
        writer = csv.writer(file)
        writer.writerow(header)
        writer.writerows(rows)


def interval_string(time, active):
    idx = np.flatnonzero(np.diff(np.r_[False,active,False]))
    return " | ".join(f"{time[a]:.3f}–{time[b-1]:.3f}" for a,b in idx.reshape(-1,2))


def split(case):
    if case.startswith("seed_"):
        return "independent" if int(case[5:]) in P["independent_seeds"] else "diagnostic"
    return "static_or_single_axis"


def errors(truth, observed, field):
    diff = observed[field]-truth[field]
    if field in ("yaw","tilt","sway1","sway2"):
        diff = np.arctan2(np.sin(diff),np.cos(diff))
    return diff


def plot_case(case, reference, data, torque_reference):
    fig, axes = plt.subplots(len(GROUPS),2,figsize=(13,19),
                             gridspec_kw={"width_ratios":[1.3,1]},layout="constrained")
    time = reference["t"]
    for row,(key,(unit,names,title)) in enumerate(GROUPS.items()):
        ax, err = axes[row]
        for j,field in enumerate(names):
            color = COLORS[j]
            ax.plot(time,reference[field],color=color,lw=1.35,label=field)
            ax.plot(time,data["matched"][field],color=color,lw=.9,ls="--",alpha=.85)
            ax.plot(time,data["baseline"][field],color=color,lw=.9,ls=":",alpha=.65)
        for mode, actual, truth, color in (
            ("Đàn hồi",data["baseline"],reference,"#c77928"),
            ("Chiều dài cứng",data["matched"],reference,"#226287"),
            ("Cấp mô-men",data["torque"],torque_reference,"#248873"),
        ):
            peak = np.max(np.abs([errors(truth,actual,f) for f in names]),axis=0)
            err.plot(time,peak,color=color,lw=1,label=mode)
        err.axhline(P["max_error"][key],color="#666",lw=.75,ls="--",label="Ngưỡng max")
        err.set_yscale("symlog",linthresh=1e-9)
        ax.set_ylabel(unit)
        ax.set_title(title,loc="left",fontsize=10)
        ax.legend(loc="best",ncols=min(len(names),6),fontsize=7,frameon=False)
        for panel in (ax,err):
            panel.set_xlim(time[0],time[-1])
            panel.grid(alpha=.15)
        if row == 0:
            err.set_title("Sai số tuyệt đối lớn nhất giữa các thành phần",loc="left",fontsize=10)
            err.legend(loc="upper right",fontsize=7,ncols=2,frameon=False)
    for ax in axes[-1]:
        ax.set_xlabel("Thời gian (s)")
    fig.suptitle(f"{case}   ·   MATLAB liền   ·   MuJoCo cứng gạch   ·   MuJoCo đàn hồi chấm",
                 fontsize=14)
    fig.savefig(OUT/"plots"/f"{case}.png",dpi=135)
    plt.close(fig)


def draw_workflow():
    fig,ax = plt.subplots(figsize=(11,3.6),layout="constrained")
    ax.set_axis_off()
    labels = [
        (.09,.5,"Quỹ đạo 4 góc\nl1 = l2 = 0,4 m"),
        (.36,.77,"MATLAB R2025a\nLagrange và ràng buộc"),
        (.36,.23,"MuJoCo 4.0.1\nCáp đàn hồi / chiều dài cứng"),
        (.66,.5,"Đồng bộ thời gian,\nhệ trục và đơn vị"),
        (.91,.5,"RMSE, max,\nđồ thị và hội tụ"),
    ]
    edges = [((.168,.54),(.265,.73)),((.168,.46),(.251,.27)),
             ((.465,.73),(.565,.54)),((.487,.28),(.565,.46)),((.756,.5),(.828,.5))]
    for start,end in edges:
        ax.annotate("",end,start,arrowprops={"arrowstyle":"->","color":"#64808f","lw":1.5})
    for x,y,label in labels:
        ax.text(x,y,label,ha="center",va="center",fontsize=10,color="#173a50",
                bbox={"boxstyle":"round,pad=.65","fc":"#eef5f8","ec":"#acc6d3"})
    fig.savefig(OUT/"workflow.png",dpi=165)
    plt.close(fig)


def plot_torque(case, matlab, mujoco):
    fig, axes = plt.subplots(3,2,figsize=(11,8),layout="constrained")
    for (ax,err), key in zip(axes,("angle","pos","tension")):
        unit,fields,title = GROUPS[key]
        for i,field in enumerate(fields):
            ax.plot(matlab["t"],matlab[field],color=COLORS[i],label=field)
            ax.plot(mujoco["t"],mujoco[field],color=COLORS[i],ls="--",lw=1)
            err.plot(matlab["t"],errors(matlab,mujoco,field),color=COLORS[i],lw=1)
        ax.set_title(title,loc="left")
        ax.set_ylabel(unit)
        ax.legend(ncols=len(fields),fontsize=8,frameon=False)
        err.set_title(f"Sai số ({unit})",loc="left")
        for panel in (ax,err):
            panel.grid(alpha=.2)
            panel.set_xlabel("Thời gian (s)")
    fig.suptitle(f"Cấp cùng mô-men · {case} · MATLAB liền, MuJoCo gạch")
    fig.savefig(OUT/"plots"/f"{case}_torque.png",dpi=140)
    plt.close(fig)


def pair_summary(reference, observed, field):
    a,b = reference[field], observed[field]
    amplitude_a = np.ptp(a)/2
    amplitude_b = np.ptp(b)/2
    if min(amplitude_a,amplitude_b) < 1e-6:
        return amplitude_a,amplitude_b,""
    lag_limit = round(.25/P["sample_dt_s"])
    scores = []
    n = len(a)
    for lag in range(-lag_limit,lag_limit+1):
        left,right = a[max(0,-lag):min(n,n-lag)], b[max(0,lag):min(n,n+lag)]
        scores.append(np.corrcoef(left,right)[0,1])
    return amplitude_a,amplitude_b,(np.argmax(scores)-lag_limit)*P["sample_dt_s"]


def static_balance(mode):
    data = read(OUT/f"static_{mode}.csv")
    theta1,theta2 = data["phi1"][0],data["phi2"][0]
    left = P["L"]*np.array([np.cos(theta1),0,np.sin(theta1)])
    right = [P["s"],0,0]+P["L"]*np.array([-np.cos(theta2),0,np.sin(theta2)])
    hooks = np.array([[data[f"c{i}{axis}"][0] for axis in "xyz"] for i in (1,2)])
    center = np.array([data[f"p{axis}"][0] for axis in "xyz"])
    ropes = np.array([left,right])-hooks
    forces = ropes/np.linalg.norm(ropes,axis=1)[:,None]*np.array([data["T1"][0],data["T2"][0]])[:,None]
    force_residual = np.linalg.norm(forces.sum(axis=0)-[0,0,P["m"]*P["g"]])
    moment_residual = np.linalg.norm(np.cross(hooks-center,forces).sum(axis=0))
    return mode,data["T1"][0],data["T2"][0],force_residual,moment_residual


def main():
    (OUT/"plots").mkdir(exist_ok=True)
    metrics,violations,oscillations = [],[],[]
    for path in sorted(OUT.glob("*_matlab.csv")):
        case = path.name.removesuffix("_matlab.csv")
        reference = read(path)
        oracle_torque = read(OUT/f"{case}_matlab_torque.csv")
        data = {mode:read(OUT/f"{case}_{mode}.csv") for mode in MODES[:-1]}
        data["step_delta"] = data["matched"]
        for mode,actual in data.items():
            truth = {"torque":oracle_torque,"step_delta":data["fine"]}.get(mode,reference)
            np.testing.assert_allclose(actual["t"],truth["t"],atol=1e-12)
            for group,(unit,fields,_) in GROUPS.items():
                peak_limit = P["max_error"][group]
                for field in fields:
                    err = errors(truth,actual,field)
                    assert np.isfinite(err).all(), (case,mode,field)
                    peak = float(np.max(np.abs(err)))
                    rms = float(np.sqrt(np.mean(err**2)))
                    violates = np.flatnonzero(np.abs(err) > peak_limit)
                    when = "" if not len(violates) else actual["t"][violates[0]]
                    metrics.append((case,split(case),mode,group,field,unit,rms,peak,
                                    peak_limit/2,peak_limit,rms<=peak_limit/2 and peak<=peak_limit,when))
            if mode in ("baseline","matched","fine","torque"):
                for field,unit in (("px","m"),("py","m"),("pz","m"),("sway1","rad"),("tilt","rad")):
                    oscillations.append((case,mode,field,unit,*pair_summary(truth,actual,field)))
        for mode,actual in [("matlab",reference),("matlab_torque",oracle_torque),*data.items()]:
            if mode == "step_delta":
                continue
            violation_row(case,mode,actual,violations)
        plot_case(case,reference,data,oracle_torque)
        plot_torque(case,oracle_torque,data["torque"])
    for path in sorted(OUT.glob("*_original.csv")):
        violation_row(path.name.removesuffix("_original.csv"),"original_viewer",read(path),violations)
    put_csv(OUT/"metrics.csv",["case","split","mode","group","quantity","unit","rmse","max_abs",
                               "rmse_limit","max_limit","pass","first_max_violation_s"],metrics)
    put_csv(OUT/"violations.csv",["case","mode","min_T_N","slack_T1_intervals_s","slack_T2_intervals_s",
                                  "contact_intervals_s","max_abs_length_error_m","max_plane_reaction_N"],violations)
    put_csv(OUT/"amplitude_lag.csv",["case","mode","quantity","unit","matlab_half_range",
                                    "mujoco_half_range","lag_s"],oscillations)
    put_csv(OUT/"equilibrium.csv",["mode","T1_N","T2_N","force_residual_N","moment_residual_Nm"],
            [static_balance(mode) for mode in ("matlab","baseline","matched")])
    draw_workflow()
    write_report(metrics,violations)
    print(f"Report completed: {len(metrics)} metric rows and {len(list((OUT/'plots').glob('*.png')))} plots")


def violation_row(case,mode,data,output):
    time = data["t"]
    targets = (data["paid1"],data["paid2"]) if mode=="original_viewer" else (P["l"],P["l"])
    length = (data["distance1"],data["distance2"]) if mode=="original_viewer" else (data["length1"],data["length2"])
    output.append((case,mode,min(np.min(data["T1"]),np.min(data["T2"])),
                   interval_string(time,data["T1"]<=1e-8),interval_string(time,data["T2"]<=1e-8),
                   interval_string(time,data["contacts"]>0),max(np.max(np.abs(x-y)) for x,y in zip(length,targets)),
                   np.max(data["reaction_N"]) if "reaction_N" in data else ""))


def write_report(metrics, violations):
    matched = [r for r in violations if r[1]=="matched"]
    torque = [r for r in violations if r[1]=="torque"]
    report = f"""# Kiểm chứng hệ hai cần cẩu theo Liu và cộng sự

Nguồn mô hình là *Dynamic Modeling for 3-Dimensional Cooperative Dual Boom Cranes*, IEEE AMC 2024, Hình 1 và phương trình (1)–(20). Mô hình phòng thí nghiệm dùng cáp cố định và tải treo tự do. Mã MATLAB xây lại phương trình Lagrange từ hình học và năng lượng. Mã MuJoCo dùng cơ cấu liên kết chạy bằng ma trận khối lượng, lực thiên lệch và Jacobian của MuJoCo 4.0.1. [Bài báo](https://doi.org/10.1109/AMC58169.2024.10505706)

## Điều kiện và quy ước

| Tham số | Giá trị | Nguồn |
|---|---:|---|
| Trọng lực g | 9,8 m/s² | Mục III |
| Khoảng cách gốc s | 1,46 m | Mục III |
| Chiều dài mỗi cần L | 0,62 m | Mục III |
| Chiều dài mỗi cáp l | 0,40 m | Mục III |
| Khối lượng mỗi cần M | 0,50 kg | Mục III |
| Quán tính mỗi tọa độ góc cần J | M L²/3 | (13) |
| Khối lượng tải m | 0,50 kg | Giả định dùng chung |
| Nửa khoảng cách móc w | 0,22 m | Giả định dùng chung |
| Khoảng cách trọng tâm dưới đường móc d | 0,06 m | Giả định dùng chung |

Bài báo định nghĩa m, w, d nhưng Mục III chỉ cho số của g, s, l, L, M. Ba giả định dùng để xác lập một benchmark số và được chốt trước khi chạy. Mô hình gốc bỏ động năng quay của tải và dùng quán tính hằng cho hai góc mỗi cần. Bản MuJoCo chiều dài cứng dùng các khối lượng và quán tính số rất nhỏ từ 1e-10 đến 1e-9 để MuJoCo biên dịch cơ cấu. Trọng lực tác dụng theo −Z.

Trục +X đi từ O1 đến O2, +Y theo Hình 1, +Z hướng lên. Bài báo gọi θ là góc nâng và φ là góc quay ngang. Trong CSV, quy ước dự án là `theta1 = phi_paper1 - pi/2`, `theta2 = pi/2 - phi_paper2`, `phi1 = theta_paper1`, `phi2 = theta_paper2` trong hệ toàn cục dùng cùng hướng trục. Các góc tuyệt đối xuất theo radian. Hai cột l luôn là 0,40 m, đạo hàm bậc một và hai bằng 0. Góc tải pitch là độ dốc C1→C2 so với mặt ngang. Yaw đo từ +X về +Y. Góc cáp có dấu dương về phía hình chiếu của B2 nhìn từ B1.

Quy trình dùng (1)–(3) để khép hình học trong mặt phẳng đứng qua hai đầu cần. Tọa độ trọng tâm tách từ (14)–(17). Tính đạo hàm hình học trực tiếp thay cho chép tay (9)–(10), rồi dùng (11)–(13) và (18) để lắp dạng (19)–(20). Ví dụ, từ (13) và (14)–(16), hạng quán tính riêng của góc quay cần 2 phụ thuộc góc nâng cần 2, trong khi biểu thức a44 in ở trang 4 dùng góc nâng cần 1. Lực căng T1, T2 được suy lại từ cân bằng động lực theo hai hướng cáp, có theo dõi phần phản lực ngoài mặt phẳng. Đây là đại lượng dẫn xuất. Lực ở bản đàn hồi lấy trực tiếp từ động cơ cáp của MuJoCo.

## Cấu hình phép thử

- Ca tĩnh bắt đầu ở góc nâng 20°, hai cần hướng vào nhau, mọi vận tốc ban đầu bằng 0. Hai mô hình khởi tạo cùng tư thế. Bốn ca tiếp theo chỉ đổi một góc.
- Ba seed tìm lỗi là {P['diagnostic_seeds']}. Ba seed kiểm chứng là {P['independent_seeds']}. Mỗi ca dài 6 s, chọn hai nút ngẫu nhiên trong ±3° và nối bằng đa thức bậc năm với vận tốc và gia tốc liên tục.
- Bản **đàn hồi** giữ luật cáp kéo một phía và giảm chấn theo độ giãn từ chương trình hiện tại, với hình học bài báo và tải cứng tự do. Bước MuJoCo 0,25 ms. Đầu cần được cấp chuyển động, tải chạy bằng tích phân MuJoCo.
- Bản **chiều dài cứng** là cấu hình MuJoCo đối chiếu đã sửa cho đúng giả thiết bài báo. Dùng cơ cấu bản lề phẳng chuyển động trong 3D, khép cáp thứ hai bằng giao hai đường tròn, rồi chiếu phương trình động lực học từ MuJoCo lên tọa độ độc lập. Tải chỉ có động năng tịnh tiến đến sai số quán tính số. Bản này áp chuyển động khớp trực tiếp nên sai số góc là kiểm tra đồng bộ đầu vào. Bước chính 5 ms và bước kiểm tra 2,5 ms đều lấy mẫu xuất 5 ms.
- Trong ca **cấp mô-men**, MATLAB giải động lực học thuận và MuJoCo dùng cùng chuỗi bốn mô-men, nội suy tuyến tính, trong các cửa sổ {P['torque_window_s']} s. Mỗi cửa sổ khởi tạo lại từ cùng ảnh chụp trạng thái. Phép thử đo đáp ứng các phương trình của toàn hệ trong từng cửa sổ. Thử ban đầu chạy mô-men bù vòng hở 6 s cho một số ca đơn góc đã trôi mạnh so với quỹ đạo đặt. Vì thế phép thử theo cửa sổ có tiêu chí phạm vi ngắn và báo riêng với thử bám chuyển động khớp.
- Ba CSV `*_original.csv` chạy trực tiếp mã giao diện của dự án ở kích thước công trường với cùng nhiễu góc từ seed {P['independent_seeds'][0]}. Chúng ghi lệnh đặt, lệnh làm mượt, góc thực, vận tốc, gia tốc, lực căng và tiếp xúc. Các trục lệnh UI đo độ lệch bằng độ và mét. Ca phòng thí nghiệm cấp trực tiếp giá trị đã biết nên cột `target_delta` và `applied_delta` trùng nhau. Không có lệnh demo hoặc thu nhả tời trong hai phép thử.

![Sơ đồ đối chiếu](workflow.png)

## Kết quả đo

Các ngưỡng nằm trong `config.json`. RMSE phải nhỏ hơn hoặc bằng nửa ngưỡng max. Bảng dưới lấy sai số lớn nhất theo thành phần và theo ca trên toàn bộ 11 ca. Góc phát sinh từ lệnh được phân biệt theo chế độ thử trong CSV.

| Đại lượng | Đơn vị | Max bản đàn hồi | Max chiều dài cứng | Max cấp mô-men | Max khi giảm bước 5 xuống 2,5 ms | Ngưỡng max |
|---|---|---:|---:|---:|---:|---:|
"""
    for group,(unit,_,title) in GROUPS.items():
        values = [max(r[7] for r in metrics if r[2]==mode and r[3]==group)
                  for mode in ("baseline","matched","torque","step_delta")]
        report += f"| {title} | {unit} | "+" | ".join(f"{v:.4g}" for v in values)+f" | {P['max_error'][group]:.4g} |\n"
    report += "\n"
    display = {"baseline":"Đàn hồi","matched":"Chiều dài cứng","fine":"Chiều dài cứng bước 2,5 ms",
               "torque":"Cấp mô-men","step_delta":"Chênh lệch khi giảm bước"}
    for mode in MODES:
        rows = [r for r in metrics if r[2]==mode]
        independent = [r for r in rows if r[1]=="independent"]
        fails = sorted({r[3] for r in rows if not r[10]})
        report += f"- **{display[mode]}** đạt {sum(r[10] for r in rows)}/{len(rows)} chỉ tiêu theo ca và thành phần. Bộ seed kiểm chứng đạt {sum(r[10] for r in independent)}/{len(independent)}."
        report += (" Nhóm vượt ngưỡng gồm "+", ".join(GROUPS[k][2].lower() for k in fails)+"." if fails else "")+"\n"
    report += f"""
Bản chiều dài cứng có lực căng nhỏ nhất {min(r[2] for r in matched):.4f} N khi cấp chuyển động và {min(r[2] for r in torque):.4f} N khi cấp mô-men. Độ lệch hình học của khoảng cách hai đầu cáp so với 0,40 m ở bản chiều dài cứng tối đa {max(r[6] for r in matched):.3g} m ở độ phân giải CSV. Danh sách khoảng chùng và tiếp xúc theo mẫu nằm trong `violations.csv`. Phần phản lực ngoài mặt phẳng được theo dõi trong các CSV MuJoCo. Cơ cấu phẳng benchmark chỉ dùng với tải treo và hai lực căng dương.

Bản đàn hồi cùng tư thế ban đầu có 0 N tại thời điểm 0 vì chiều dài tự nhiên bằng khoảng cách hai đầu dây. MATLAB có tải trước khoảng 2,49 N mỗi dây ở cân bằng. Gia tốc ban đầu và lực căng vì thế lệch trước khi vị trí kịp đổi. Chuyển động quay ngang cũng mở thêm chuyển động 3D của dầm cứng tự do. Ràng buộc chiều dài, mặt phẳng và mô hình quán tính bài báo giải quyết những khác biệt này trong cấu hình đối chiếu. Dữ liệu công trường của chương trình hiện tại có phạm vi mô hình riêng.

## Tệp và tái lập

- [RMSE, sai số max, ngưỡng, thời điểm vượt ngưỡng](metrics.csv)
- [Các khoảng dây chùng và tiếp xúc](violations.csv)
- [Cân bằng lực và mô-men lúc khởi tạo ca tĩnh](equilibrium.csv)
- [Biên độ và độ trễ](amplitude_lag.csv). Biên độ là nửa khoảng đỉnh–đỉnh. Độ trễ là cực đại tương quan trong ±0,25 s. Ô trống biểu thị tín hiệu gần hằng.
- [Đồ thị ca kiểm chứng 19709](plots/seed_19709.png), [6203](plots/seed_6203.png), [8101](plots/seed_8101.png). Thư mục `plots` có hình của cả 11 ca, gồm cả đồ thị riêng khi cấp cùng mô-men.
- Các CSV theo ca lưu mốc thời gian, đầu vào, phản ứng, chiều dài cáp và các trạng thái đầu của phép cấp mô-men. `manifest.json` lưu phiên bản MuJoCo và SHA-256 của các file mô phỏng công trường.

Chạy từ thư mục dự án trong PowerShell với MATLAB R2025a, Python có NumPy và Matplotlib, cùng MuJoCo 4.0.1 đã cài.

```powershell
powershell -NoProfile -ExecutionPolicy Bypass -File .\benchmark_amc\run.ps1
```

Kết luận áp dụng cho bài toán phòng thí nghiệm, hai cáp 0,40 m, các thông số dùng chung trên và miền chuyển động thử. Dữ liệu thí nghiệm gốc, thông số m/w/d đã đo, cáp thay đổi chiều dài, tiếp xúc thực và kích thước công trường cần các phép kiểm chứng tương ứng.
"""
    (OUT/"BAO_CAO.md").write_text(report,encoding="utf-8")


if __name__ == "__main__":
    main()
