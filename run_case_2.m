% RUN_CASE_2 - Chạy riêng kịch bản 2 bằng A* + CHOMP.
% Gõ run_case_2 trong cửa sổ lệnh MATLAB khi đang mở thư mục dự án.
% path: đường cuối; info.raw_path: đường A* trước CHOMP.
% info.chomp.history: mỗi hàng là [U, F_smooth, F_obs].
% figures: bốn cửa sổ (hai cẩu trong XYZ, C-space từng cẩu, chi phí CHOMP).
projectRoot=fileparts(mfilename('fullpath'));
addpath(projectRoot,'-begin');
[path,info,figures]=run_case(2);
