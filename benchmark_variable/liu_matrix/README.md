# Mô hình Liu mở rộng hai tời độc lập

Từ thư mục này trong MATLAB, chạy:

    run_liu_matrix

Các tệp M_7x7.csv, C_7x7.csv, G_7x1.csv và H_10x7.csv được lưu trong output. Ở cấu hình minh họa, hai chiều dài lần lượt là 0,418 m và 0,388 m, với vận tốc nhả 0,041 m/s và −0,027 m/s. state_example.csv chứa trạng thái và gia tốc. variable_trajectory.csv chứa phép tích phân thuận khi cấp bốn mô-men và hai lực tời.

Để tính các ma trận tại trạng thái khác:

    p = LiuDualBoom.parameters();
    q = [pi/4+.08; pi/4-.03; .06; -.05; .13; .418; .388];
    qd = [.12; -.17; .22; -.08; .14; .041; -.027];
    dynamics = LiuDualBoom.assemble(q, qd, p);
    M = dynamics.M;
    C = dynamics.C;
    G = dynamics.G;

Quy ước Liu dùng theta là góc nâng và phi là góc quay ngang. Thứ tự trạng thái là [theta1,theta2,phi1,phi2,alpha1,l1,l2]. Đầu vào gồm bốn mô-men theo thứ tự bốn góc cần và hai lực tời quy đổi, dương theo chiều nhả. Cáp nhẹ, không giãn và luôn căng trong miền áp dụng. Tệp checks.csv ghi kiểm tra MATLAB với mô hình Liu khi khóa hai tời, cùng kiểm tra quỹ đạo khi hai chiều dài biến thiên.

Tệp check_mcg_expanded.m tính lại các thành phần vô hướng của phần khai triển trong báo cáo. Kết quả so với ma trận từ LiuDualBoom.assemble được ghi trong output/expansion_checks.csv.

Từ thư mục gốc của dự án, chạy hai lệnh để tái lập phép đối chiếu:

    matlab -batch "addpath('benchmark_variable/liu_matrix'); run_liu_matrix"
    python -B benchmark_variable/liu_matrix/compare_mujoco.py

Cả hai chương trình bắt đầu từ trạng thái và lịch lực lưu trong
output/winch_comparison_input.json. MATLAB lưu variable_trajectory.csv.
MuJoCo tính ma trận quán tính và lực của cơ cấu khớp, rồi Python chiếu
lên bảy tọa độ và tích phân RK4. Kết quả hai bước thời gian lưu trong
winch_mujoco_1000us.csv và winch_mujoco_500us.csv. Bảng
winch_comparison_metrics.csv ghi RMSE, sai số cực đại, thời điểm và ngưỡng
của từng thành phần. Hình winch_matlab_vs_mujoco.pdf chồng hai nghiệm và
vẽ sai số theo thời gian.
