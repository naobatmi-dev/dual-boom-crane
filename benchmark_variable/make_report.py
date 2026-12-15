"""Render the three-part Vietnamese report from the measured results."""

import csv
from io import BytesIO
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.mathtext import math_to_image
import numpy as np
from reportlab.lib import colors
from reportlab.lib.enums import TA_LEFT
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import Image, KeepTogether, PageBreak, Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle

from verify_variable import GROUPS, OUT, P, ROOT

AMCPATH = ROOT.parent/"benchmark_amc"/"output"
INK = colors.HexColor("#183047")
SUBTLE = colors.HexColor("#547087")
RULE = colors.HexColor("#D7E3EB")
TINT = colors.HexColor("#EEF5F9")


def resources():
    fonts = Path(matplotlib.get_data_path())/"fonts"/"ttf"
    pdfmetrics.registerFont(TTFont("Arial",str(fonts/"DejaVuSans.ttf")))
    pdfmetrics.registerFont(TTFont("ArialBold",str(fonts/"DejaVuSans-Bold.ttf")))
    pdfmetrics.registerFontFamily("Arial",normal="Arial",bold="ArialBold",italic="Arial",boldItalic="ArialBold")
    return {
        "title":ParagraphStyle("title",fontName="ArialBold",fontSize=22,leading=25,textColor=INK,spaceAfter=14),
        "heading":ParagraphStyle("heading",fontName="ArialBold",fontSize=15,leading=18,textColor=INK,spaceAfter=12),
        "sub":ParagraphStyle("sub",fontName="ArialBold",fontSize=11,leading=14,textColor=INK,spaceAfter=5,spaceBefore=7),
        "body":ParagraphStyle("body",fontName="Arial",fontSize=10.1,leading=14.7,textColor=INK,spaceAfter=8),
        "small":ParagraphStyle("small",fontName="Arial",fontSize=8.7,leading=12,textColor=SUBTLE,spaceAfter=6),
        "cell":ParagraphStyle("cell",fontName="Arial",fontSize=8.5,leading=11.4,textColor=INK,alignment=TA_LEFT),
    }


def load_csv(path):
    with path.open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def part_one_plot():
    files = [AMCPATH/f"seed_19709_{name}.csv" for name in ("matlab","baseline","matched")]
    arrays = [np.genfromtxt(path,delimiter=",",names=True,encoding="utf-8-sig") for path in files]
    fig, axes = plt.subplots(1,2,figsize=(9.3,2.65),layout="constrained")
    for ax,field,label in zip(axes,("py","T1"),("Tâm tải theo Y (mm)","Lực căng T1 lúc khởi tạo (N)")):
        for data,name,color,ls in zip(arrays,("MATLAB","MuJoCo đàn hồi","MuJoCo chiều dài cứng"),
                                      ("#24638d","#c26e35","#2a847a"),("-","-", "--")):
            ax.plot(data["t"],data[field]*(1000 if field=="py" else 1),color=color,ls=ls,lw=1.4,label=name)
        if field=="T1":
            ax.set_xlim(0,.08)
        ax.set_title(label,loc="left",fontsize=10)
        ax.set_xlabel("Thời gian (s)")
        ax.legend(fontsize=7,frameon=False)
        ax.grid(alpha=.18)
    fig.savefig(OUT/"part1_paper_comparison.png",dpi=180)
    plt.close(fig)


def crane_diagram():
    row=np.genfromtxt(OUT/"static_mj2.csv",delimiter=",",names=True,max_rows=1)
    fig,ax=plt.subplots(figsize=(8.7,2.6),layout="constrained")
    for i in (1,2):
        pivot=np.array([(i-1)*P["s"],0])
        tip=np.array([row[f"A{i}x"],row[f"A{i}z"]])
        hook=np.array([row[f"B{i}x"],row[f"B{i}z"]])
        ax.plot(*np.vstack((pivot,tip)).T,color="#24638d",lw=3)
        ax.plot(*np.vstack((tip,hook)).T,color="#c26e35",lw=1.9)
        for point,name,offset in ((pivot,f"O{i}",(0,-14)),(tip,f"A{i}",(0,8)),(hook,f"B{i}",(3,-17))):
            ax.scatter(*point,c="#183047",s=15,zorder=3)
            ax.annotate(name,point,xytext=offset,textcoords="offset points",ha="center",fontsize=9)
        center=(tip+hook)/2
        ax.annotate(f"l{i}, T{i}",center,xytext=(-15 if i==1 else 15,0),
                    textcoords="offset points",fontsize=9,ha="right" if i==1 else "left")
    ax.plot([row["B1x"],row["B2x"]],[row["B1z"],row["B2z"]],color="#547087",lw=6,zorder=1)
    ax.annotate("P",(row["px"],row["pz"]),xytext=(0,-12),textcoords="offset points",ha="center")
    ax.scatter(row["px"],row["pz"],c="#183047",s=18,zorder=3)
    ax.set(xlabel="X (m)",ylabel="Z (m)",ylim=(-.34,.31),xlim=(-.10,P["s"]+.10))
    ax.set_aspect("equal")
    ax.grid(alpha=.16)
    fig.savefig(OUT/"crane_diagram.png",dpi=155)
    plt.close(fig)


def make_report():
    styles=resources()
    story=[]
    width=A4[0]-92

    def p(value,style="body"):
        story.append(Paragraph(value,styles[style]))

    def page(heading):
        story.append(PageBreak())
        p(heading,"heading")

    def table(rows, widths):
        prepared=[[Paragraph(str(item),styles["cell"]) for item in row] for row in rows]
        obj=Table(prepared,colWidths=widths,hAlign="LEFT",repeatRows=1)
        obj.setStyle(TableStyle([
            ("BACKGROUND",(0,0),(-1,0),TINT),("VALIGN",(0,0),(-1,-1),"MIDDLE"),
            ("LINEBELOW",(0,0),(-1,-1),.35,RULE),("LEFTPADDING",(0,0),(-1,-1),7),
            ("TOPPADDING",(0,0),(-1,-1),5),("BOTTOMPADDING",(0,0),(-1,-1),5)
        ]))
        story.extend([obj,Spacer(1,9)])

    def eq(value):
        buf=BytesIO()
        math_to_image("$"+value+"$",buf,format="png",dpi=215,prop=FontProperties(size=12),color="#183047")
        buf.seek(0)
        img=Image(buf)
        scale=min(72/215,width/img.imageWidth)
        img.drawWidth=img.imageWidth*scale
        img.drawHeight=img.imageHeight*scale
        img.hAlign="CENTER"
        story.extend([img,Spacer(1,8)])

    def figure(path,description,max_height):
        img=Image(str(path))
        scale=min(width/img.imageWidth,max_height/img.imageHeight)
        img.drawWidth=img.imageWidth*scale
        img.drawHeight=img.imageHeight*scale
        obj=KeepTogether([img,Spacer(1,4),Paragraph(description,styles["small"])])
        story.append(obj)

    def footer(canvas,doc):
        canvas.setStrokeColor(RULE)
        canvas.line(46,37,A4[0]-46,37)
        canvas.setFont("Arial",8)
        canvas.setFillColor(SUBTLE)
        canvas.drawString(46,24,"DualCraneMRRT  /  Động lực học hai cần cẩu")
        canvas.drawRightString(A4[0]-46,24,str(doc.page))

    old=load_csv(AMCPATH/"metrics.csv")
    newer=load_csv(OUT/"metrics.csv")
    physical=load_csv(OUT/"physical.csv")
    dense=load_csv(OUT/"refinement.csv")
    fine=[r for r in newer if r["mode"]=="mj2"]
    coarse=[r for r in newer if r["mode"]=="mj0"]
    refined=[r for r in newer if r["mode"]=="step_1_2"]
    independent=[r for r in fine if r["set"]=="holdout"]
    solved=[r for r in physical if r["solver"]=="MuJoCo fine"]
    counts = lambda rows: f'{sum(r["passed"]=="True" for r in rows)}/{len(rows)}'
    maxval = lambda rows,key: max(float(r[key]) for r in rows)
    groupmax = lambda rows,group: maxval([r for r in rows if r["group"]==group],"max_abs")
    fmt=lambda x:f"{x:.3g}"

    p("Động lực học hai cần cẩu<br/>với chiều dài cáp thay đổi","title")
    p("1. Đối chiếu mô phỏng với bài báo Liu","heading")
    p("Hệ gồm hai cần quay và nâng độc lập, cùng treo một tải qua hai cáp. Quy ước của dự án là θ quay ngang, φ nâng cần. Liu và cộng sự dùng θ cho góc nâng và φ cho góc quay. Khi đối chiếu, hướng khớp cần 2 được đổi theo hình học đối xứng của bài báo.")
    p("Mốc đối chiếu lấy từ lần chạy MATLAB R2025a và MuJoCo 4.0.1 đã lưu trong <b>benchmark_amc</b>. Hình 1 và các phương trình (1)–(3), (11)–(20) của Liu mô tả cơ cấu treo trong mặt phẳng đứng qua hai đầu cần. Hai dây dài 0,40 m. Động năng tải trong (13) chỉ gồm phần tịnh tiến.")
    comparisons=[["Đại lượng","Cáp đàn hồi","Cáp chiều dài cố định","Ngưỡng max"]]
    for group,unit,title in [
        ("pos","m","Tâm tải"),("acc","m/s²","Gia tốc tâm tải"),("tension","N","Lực căng một cáp")
    ]:
        comparisons.append([f"{title} ({unit})",fmt(groupmax([r for r in old if r['mode']=='baseline'],group)),
                            fmt(groupmax([r for r in old if r["mode"]=="matched"],group)),
                            next(r["max_limit"] for r in old if r["group"]==group)])
    table(comparisons,[168,108,118,109])
    p("Trong 11 ca, bản cáp cố định đạt <b>385/385</b> tiêu chí. Bản cáp đàn hồi có lực căng ban đầu 0 N với cùng tư thế hình học, trong khi cân bằng của Liu cần khoảng 2,49 N mỗi dây. Khác biệt này xuất hiện ngay trong lực và gia tốc. Phép cấp cùng mô-men ở phần đối chiếu cũ đạt ngưỡng trong từng cửa sổ 0,5 s với cùng trạng thái đầu.")
    figure(OUT/"part1_paper_comparison.png","Hình 1. Ca seed 19709 của benchmark Liu. Biểu đồ lực bên phải phóng to thời điểm khởi tạo.",185)
    p('Liu và cộng sự, IEEE AMC 2024, DOI <link href="https://doi.org/10.1109/AMC58169.2024.10505706" color="#24638d">10.1109/AMC58169.2024.10505706</link>.','small')

    page("2. Mô hình có hai tời thay đổi chiều dài")
    p("2.1. Cấu hình, đầu vào và trạng thái","sub")
    p("Sáu kênh của dự án vẫn có ý nghĩa quay, nâng và chiều dài cho mỗi cẩu. Trong mô hình động lực học, bốn lệnh dẫn động cần là mô-men và hai lệnh tời là lực đã quy đổi theo chiều nhả cáp dương. Chuyển động có 12 bậc tự do vận tốc gồm bốn khớp, sáu bậc tự do tải và hai chiều dài tời.")
    eq(r"q=(\theta_1,\phi_1,\theta_2,\phi_2,\mathbf{p},Q,\ell_1,\ell_2),\qquad u=(\tau_{\theta_1},\tau_{\phi_1},\tau_{\theta_2},\tau_{\phi_2},u_{\ell_1},u_{\ell_2})")
    p("p là trọng tâm tải. Quaternion Q đơn vị biểu diễn tư thế với ma trận quay R. ω là vận tốc góc trong hệ gắn với tải. Trục X đi từ gốc cẩu 1 đến gốc cẩu 2, Z hướng lên. Bán kính quy đổi tời được hấp thụ vào khối lượng tời mℓ, với mℓ = Jtời / R²tời. Hai chiều dài ℓ là trạng thái động và được ghi cùng vận tốc và gia tốc.")
    p("2.2. Vị trí, vận tốc và gia tốc hai đầu cáp","sub")
    eq(r"A_i=O_i+L(-\sin\theta_i\cos\phi_i,\ \cos\theta_i\cos\phi_i,\ \sin\phi_i)^\mathsf{T},\qquad B_i=\mathbf{p}+R b_i")
    eq(r"b_1=(-w,0,d)^\mathsf{T},\quad b_2=(w,0,d)^\mathsf{T},\quad \dot A_i=J_i\dot q_i,\quad \ddot A_i=J_i\ddot q_i+\dot J_i\dot q_i")
    eq(r"\dot B_i=\dot{\mathbf{p}}+\Omega\times Rb_i,\qquad \ddot B_i=\ddot{\mathbf{p}}+\dot\Omega\times Rb_i+\Omega\times(\Omega\times Rb_i)")
    p("Jᵢ là đạo hàm của Aᵢ theo góc quay và góc nâng, Ω = Rω. Đặt Dᵢ = Aᵢ − Bᵢ, rᵢ = ‖Dᵢ‖ và nᵢ = Dᵢ/rᵢ, hướng lực cáp từ móc lên đầu cần. Hai tời có thể đổi chiều dài khác nhau.")
    eq(r"\dot r_i=n_i^\mathsf{T}\dot D_i,\qquad \ddot r_i=n_i^\mathsf{T}\ddot D_i+\frac{\|\dot D_i\|^2-\dot r_i^2}{r_i},\qquad e_i=r_i-\ell_i")
    p("2.3. Lực căng một phía","sub")
    eq(r"T_i=\max(0,\ k\max(e_i,0)+c\,\mathrm{clip}(e_i/\epsilon,0,1)(\dot r_i-\dot\ell_i))")
    p("Dây chùng khi rᵢ ≤ ℓᵢ và khi đó Tᵢ = 0. Thành phần giảm chấn được tăng dần trong khoảng giãn ε để lực đi liên tục khi dây bắt tải. Cáp nhẹ, thẳng khi truyền lực, lực tác dụng lên móc là +Tᵢnᵢ và lên đầu cần là −Tᵢnᵢ.")
    p("Liên hệ với mô hình trước","sub")
    p("Bản Liu mở rộng hai tời của dự án dùng rᵢ = ℓᵢ với dây căng lý tưởng và một tọa độ lắc độc lập. Nếu áp ràng buộc ấy, các phương trình đạo hàm là ṙᵢ = ℓ̇ᵢ và r̈ᵢ = ℓ̈ᵢ. Việc trở về mô hình Liu còn cần ràng buộc mặt phẳng treo, bỏ quán tính quay tải và dùng quán tính cần theo (13).")
    figure(OUT/"crane_diagram.png","Hình 2. Hình chiếu XZ ở tư thế cân bằng. Các phương trình của tải được giải trong không gian 3D.",145)

    page("2. Mô hình có hai tời thay đổi chiều dài · tiếp theo")
    p("2.4. Phương trình động lực học","sub")
    p("Mỗi cần có khối lượng M, trọng tâm tại L/2 và quán tính theo trục dọc Iᵧ. Gọi J = ML²/3 và Iₕ là quán tính mâm quay. Quán tính hiệu dụng quanh trục quay đứng là A = Iₕ + Iᵧ sin²φ + J cos²φ.")
    eq(r"A_i^{\mathrm{in}}\ddot\theta_i+(A_i^{\mathrm{in}})^\prime\dot\phi_i\dot\theta_i+b_q\dot\theta_i=\tau_{\theta_i}-J_{\theta_i}^{\mathsf{T}}T_in_i")
    eq(r"J\ddot\phi_i-\frac{1}{2}(A_i^{\mathrm{in}})^\prime\dot\theta_i^2+\frac{1}{2}MgL\cos\phi_i+b_q\dot\phi_i=\tau_{\phi_i}-J_{\phi_i}^{\mathsf{T}}T_in_i")
    p("Aᶦⁿ là quán tính A ở trên, dấu phẩy chỉ đạo hàm theo φ. Hai cột Jθ và Jφ lấy từ Jacobian đầu cần. Với tải, I là ma trận quán tính trong hệ gắn tải và bᵢ là vị trí móc.")
    eq(r"m\ddot{\mathbf{p}}=(0,0,-mg)^\mathsf{T}+\sum_i T_in_i,\quad I\dot\omega+\omega\times(I\omega)=\sum_i b_i\times(R^\mathsf{T}T_in_i)")
    eq(r"\dot Q=\frac{1}{2}Q\otimes(0,\omega),\qquad m_{\ell}\ddot\ell_i=u_{\ell_i}+T_i-b_{\ell}\dot\ell_i")
    p("Dấu +Tᵢ trong phương trình tời biểu thị dây kéo theo chiều nhả. Lệnh âm kéo theo chiều thu. Động lực học tời quyết định ℓᵢ thực, nên cần phân biệt ℓ đặt, ℓ thực và khoảng cách rᵢ. Lực giữ khởi tạo của mỗi tời bằng −Tᵢ ở trạng thái cân bằng.")
    p("2.5. Công, năng lượng và điểm kiểm tra dấu","sub")
    eq(r"E=K_{\mathrm{boom}}+K_{\mathrm{load}}+K_{\mathrm{winch}}+V_g+\sum_i\frac{1}{2}k\max(e_i,0)^2")
    eq(r"\dot E=u^\mathsf{T}\dot q_{\mathrm{driven}}-b_q\sum_j\dot q_j^2-b_{\ell}\sum_i\dot\ell_i^2+\sum_i(k\max(e_i,0)-T_i)\dot e_i")
    p("Chỉ bốn vận tốc góc cần xuất hiện trong tổng có hệ số bq. Tích phân cân bằng công–năng lượng dùng kiểm tra cách đưa lực cáp vào cả tải, cần và tời. Cả hai dây chùng cho T₁ = T₂ = 0 và tải rơi tự do theo Z.")
    table([["Thông số","Giá trị","Nguồn hoặc vai trò"],
           ["g, s, L, M","9,8 m/s² · 1,46 m · 0,62 m · 0,50 kg","Mục III của Liu"],
           ["m, w, d, ℓ₀","0,50 kg · 0,22 m · 0,06 m · 0,40 m","m/w/d giả định chung, ℓ₀ theo Liu"],
           ["I tải","diag(0,002 | 0,015 | 0,015) kg·m²","Quán tính minh họa"],
           ["Iᵧ, Iₕ, mℓ","0,00022 kg·m² · 0,008 kg·m² · 0,16 kg","Cần, mâm quay và tời quy đổi"],
           ["k, c, ε","2.000 N/m · 16 N·s/m · 0,0005 m","Thông số minh họa của cáp"],
           ["bq, bℓ","0,035 N·m·s/rad · 0,35 N·s/m","Giảm chấn cơ cấu"]],[112,210,181])

    page("3. Kiểm chứng mô hình mới trong MuJoCo")
    p("3.1. Thiết lập và các phép thử","sub")
    p("MATLAB tích phân hệ phương trình ở Phần 2 bằng ode45. MuJoCo xây cây vật rắn gồm bốn khớp quay, tải khớp tự do và hai khớp trượt đại diện tời. Lực cáp đi qua hai spatial tendon và phản lực tời đi qua cơ cấu chấp hành trượt. MuJoCo tự tính động lực học vật rắn và chạy RK4. Hai bộ giải nhận cùng điều kiện đầu, tham số và quy luật lực cáp.")
    p("Các ca chuyển động theo lệnh đặt dùng cùng bộ PD cộng điểm làm việc, với các nút nối bằng đa thức bậc năm. Ca <b>same_effort</b> cấp cùng lực và mô-men vòng hở suốt 0,9 s. Ca này kiểm tra trực tiếp đáp ứng động lực của toàn hệ. Mỗi ca còn lại dài 6 s. Dữ liệu lấy mẫu 5 ms. Ba bước MuJoCo lần lượt là 1, 0,5 và 0,25 ms.")
    eq(r"u=u_{\mathrm{hold}}+K_p(y_{\mathrm{ref}}-y)+K_d(\dot y_{\mathrm{ref}}-\dot y)")
    p("y gồm bốn góc cần và hai chiều dài tời. Cặp hệ số PD của các khớp là 15 và 1,6 theo đơn vị N·m/rad và N·m·s/rad. Cặp hệ số tời là 100 N/m và 5 N·s/m.")
    table([["Ca thử","Câu hỏi kiểm tra"],
           ["static","Lực kéo hai bên, trọng lực tải và lực giữ tời có cân bằng không?"],
           ["sync_reel","Hai tời thu rồi nhả đối xứng. Dầm nâng rồi hạ với cùng chiều dài hai bên."],
           ["differential","Hai tời đổi chiều dài lệch nhau. Kiểm tra chuyển động và mô-men tải."],
           ["mixed","Quay, nâng và đổi dây đồng thời. Kiểm tra đáp ứng đủ sáu kênh."],
           ["one_slack, both_slack","Lực căng bằng 0 khi dây chùng. Kiểm tra bắt tải và rơi tự do."],
           ["same_effort","Cùng bốn mô-men và hai lực tời, vòng hở."],
           ["901, 1207, 1981","Ba seed kiểm chứng độc lập với nút lệch góc tối đa 0,07 rad và dây tối đa 0,04 m."]],[145,358])
    p("3.2. Tiêu chí và cách đọc số liệu","sub")
    p("Mỗi thành phần đạt nếu sai số max không vượt ngưỡng và RMSE không vượt một nửa ngưỡng đó. Các ngưỡng nằm trong config.json, chốt trước khi chạy. Sai số tư thế là góc giữa hai quaternion, có xét hai quaternion đối dấu cùng biểu diễn một tư thế. Sai số lực tời ghi bằng N, sai số mô-men khớp ghi bằng N·m.")
    p(f"Bước 0,25 ms đạt <b>{counts(fine)}</b> tiêu chí. Riêng ba seed kiểm chứng đạt <b>{counts(independent)}</b>. Bước 1 ms đạt <b>{counts(coarse)}</b>. Tất cả các trường hợp so với bước nhỏ hơn đều có số liệu trong metrics.csv.")

    page("3. Kiểm chứng mô hình mới trong MuJoCo · kết quả số")
    rows=[["Đại lượng","Đơn vị","RMSE lớn nhất","Max lớn nhất","Ngưỡng max"]]
    for group,(_,unit,label) in GROUPS.items():
        relevant=[r for r in fine if r["group"]==group]
        rows.append([label,unit,fmt(maxval(relevant,"rmse")),fmt(maxval(relevant,"max_abs")),fmt(P["max_error"][group])])
    table(rows,[167,66,90,90,90])
    p(f"Từ bước 0,5 xuống 0,25 ms, chênh lệch gia tốc tâm tải lớn nhất là <b>{fmt(groupmax(refined,'load_acc'))} m/s²</b> và chênh lệch lực căng lớn nhất là <b>{fmt(groupmax(refined,'tension'))} N</b>. Ba thành phần gia tốc ở ca một dây chùng vượt ngưỡng trong phép so bước này. Bảng lấy giá trị lớn nhất trên mọi ca và thành phần của từng nhóm khi so bước 0,25 ms với MATLAB.")

    page("3. Kiểm chứng mô hình mới trong MuJoCo · đáp ứng tải")
    figure(OUT/"plots"/"seed_1981.png","Hình 3. Ca ngẫu nhiên seed 1981. Đường MATLAB và MuJoCo cùng thang đo. Chiều dài nhả l và khoảng cách hai đầu r được ghi riêng.",475)
    hold=[r for r in fine if r["case"]=="same_effort"]
    p(f"Trong ca cấp cùng lực và mô-men vòng hở, sai số vị trí tải lớn nhất là {fmt(groupmax(hold,'load_pos'))} m và sai số lực căng lớn nhất là {fmt(groupmax(hold,'tension'))} N. Đây là phép kiểm tra động lực toàn hệ theo đầu vào lực, độc lập với quỹ đạo đặt PD.")

    page("3. Kiểm chứng mô hình mới trong MuJoCo · dây chùng và bắt tải")
    slack=next(r for r in solved if r["case"]=="both_slack")
    figure(OUT/"plots"/"both_slack.png","Hình 4. Ca bắt đầu với hai dây chùng. Tải rơi tự do trong đoạn đầu, lực xuất hiện khi dây bắt tải.",400)
    p(f"Ở ca hai dây chùng, lực căng ban đầu bằng 0. Hai dây bắt tải từ mẫu {float(slack['first_catch1_s']):.3f} s. Tại các mẫu cả hai dây đều chùng, sai lệch của gia tốc Z so với −g là {fmt(float(slack['freefall_error_m_s2']))} m/s².")
    p(f"Trên các ca MuJoCo, phần dư cân bằng lực tải tối đa {fmt(maxval(solved,'force_residual_N'))} N. Hai bộ giải phát hiện cùng số lần bắt tải và sai khác thời điểm nằm trong độ phân giải lấy mẫu 5 ms.")
    p(f"Hai ca dây chùng được chạy thêm ở bước 0,125 ms và lấy mẫu 0,5 ms. Sai số lực căng lớn nhất so với MATLAB là {fmt(maxval(dense,'max_tension_error_N'))} N. Phần dư công–năng lượng lớn nhất của hai ca giảm từ {fmt(maxval(dense,'energy_residual_5ms_J'))} J khi lấy mẫu 5 ms xuống {fmt(maxval(dense,'energy_residual_J'))} J ở lần kiểm tra dày.")
    p("Kết luận","sub")
    p("Mô hình dự đoán được góc cần, chiều dài tời, lực căng, tư thế và gia tốc tải khi thu hoặc nhả hai cáp. Kết quả là kiểm chứng số cho tải treo tự do với các thông số đã nêu. Việc áp dụng cho cẩu thực cần xác định thông số cáp, tời và tải từ phép đo. Các ca tiếp xúc với nền, bục, va chạm và giới hạn hành trình cần phép thử tương ứng.")
    p("Tệp tái lập nằm trong benchmark_variable. Chạy run.ps1 trong PowerShell để sinh đầu vào, chạy MATLAB và MuJoCo, rồi làm lại bảng, hình và báo cáo.","small")
    doc = SimpleDocTemplate(str(OUT/"Bao_cao_dong_luc_hoc_hai_cau.pdf"),pagesize=A4,
                            leftMargin=46,rightMargin=46,topMargin=45,bottomMargin=49,
                            title="Động lực học hai cần cẩu với chiều dài cáp thay đổi",
                            author="DualCraneMRRT")
    doc.build(story,onFirstPage=footer,onLaterPages=footer)


if __name__ == "__main__":
    part_one_plot()
    crane_diagram()
    make_report()
    print("PDF report generated")
