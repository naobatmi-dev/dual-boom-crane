# Mô hình hai cần cẩu có chiều dài cáp thay đổi

Chạy từ thư mục DualCraneMRRT trong PowerShell.

```powershell
powershell -NoProfile -ExecutionPolicy Bypass -File .\benchmark_variable\run.ps1
```

Cần MATLAB R2025a, Python có NumPy, Matplotlib và ReportLab, cùng MuJoCo 4.0.1. Mã tự dùng bản MuJoCo trong `%LOCALAPPDATA%\MuJoCo\dualcrane-runtime` nếu thư mục đó có sẵn.

- `variable_reference.m` tích phân phương trình động lực học giải tích.
- `variable_mujoco.py` tạo MJCF và chạy bộ giải MuJoCo. Hàm điều khiển trong tệp này cấp lực cáp và phản lực tời cho mô hình `output/variable_crane.xml`.
- `verify_variable.py` so sánh dữ liệu MATLAB và MuJoCo. `refine_slack.py` giảm bước và lấy mẫu dày quanh các ca bắt tải.
- `output/inputs.json` lưu trạng thái ban đầu, lệnh lực giữ, các nút quỹ đạo và seed. Các CSV dùng đơn vị SI, góc theo radian, tốc độ góc của tải trong hệ gắn tải, quaternion thứ tự w, x, y, z.
- `output/metrics.csv` ghi RMSE và sai số max theo ca, thành phần và bước thời gian. `physical.csv` ghi khoảng dây chùng và phần dư cân bằng lực. `refinement.csv` ghi phép kiểm tra dày cho hai ca dây chùng.
- `output/Bao_cao_dong_luc_hoc_hai_cau.pdf` tổng hợp đối chiếu với bài báo Liu, mô hình có hai tời và kết quả kiểm chứng mới. Phần đầu báo cáo đọc dữ liệu đã chạy trong `benchmark_amc/output`.

Quy ước theta là góc quay ngang, phi là góc nâng. Lực dương của tời theo chiều nhả. `l1,l2` là chiều dài nhả và `r1,r2` là khoảng cách giữa hai đầu cáp.
