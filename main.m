% MAIN - Điểm khởi chạy mặc định của dự án A* + CHOMP.
% Đổi scenarioId thành 1, 2 hoặc 3 để chọn môi trường.
% Kết quả: path là đường N x 6; info là thống kê; figures là bốn cửa sổ.
% Chương trình chỉ kiểm tra hình học, chưa mô phỏng động lực học.
%
% fileparts(mfilename('fullpath')) tìm thư mục chứa chính file đang chạy.
% addpath đặt thư mục dự án lên đầu đường dẫn tìm hàm của MATLAB.
projectRoot=fileparts(mfilename('fullpath'));
addpath(projectRoot,'-begin');
scenarioId=1;
[path,info,figures]=run_case(scenarioId);
