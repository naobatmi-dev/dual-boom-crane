% RUN_ALL_CASES - Chạy lần lượt cả ba môi trường hình học.
% cell(3,1) tạo ba ô chứa kết quả; dấu {} lấy nội dung từng ô.
% Ví dụ sau khi chạy:
%   allResults{3}.path                  : đường của trường hợp 3
%   allResults{3}.info.chomp.history    : lịch sử chi phí của trường hợp 3
%   size(allResults{3}.path,1)          : số NODE, khác số lượt CHOMP.
% Mỗi trường hợp mở bốn cửa sổ: XYZ, hai C-space và chi phí CHOMP.
% Kết quả số cũng được lưu ở output/results.
projectRoot=fileparts(mfilename('fullpath'));addpath(projectRoot,'-begin');
allResults=cell(3,1);
for scenarioId=1:3
    [casePath,caseInfo,caseFigures]=run_case(scenarioId);
    allResults{scenarioId}=struct('path',casePath,'info',caseInfo,'figures',caseFigures);
end
