% FORWARDKINEMATICS - Đổi góc boom thành vị trí đầu boom A1,A2 trong XYZ.
% Đầu vào C=[theta1,phi1,lh1,theta2,phi2,lh2], góc radian.
% A_i = base_i + [-lb*cos(phi)*sin(theta); lb*cos(phi)*cos(theta); lb*sin(phi)].
% Quy ước theta đo từ +Y; theta2_sign hỗ trợ hệ tọa độ đối xứng của cẩu 2.
% Chiều dài cáp không ảnh hưởng vị trí đầu BOOM; nó được dùng ở bước tìm điểm B.
% compute2DPlaneCoords tạo mặt phẳng đứng để giải hình học cáp/dầm.

classdef ForwardKinematics
    methods (Static)
        % 1. HÀM TÍNH TỌA ĐỘ 3D ĐỈNH CẦN CẨU (A1, A2) (computeBoomEnds)
        function [A1, A2] = computeBoomEnds(config, craneSystem)
            % Lấy góc quay theta1 và góc nâng phi1 của cẩu 1 (rad)
            % Các chỉ số cột rất quan trọng: [1,2,3] của cẩu 1 và [4,5,6] của cẩu 2.
            theta1 = config(1);
            phi1   = config(2);
            
            % Lấy góc quay theta2 (nhân hệ số theta2_sign để hỗ trợ đối xứng gương) và góc nâng phi2
            theta2 = craneSystem.theta2_sign * config(4);
            phi2   = config(5);
            
            % Tính tọa độ 3D [X, Y, Z] của Đỉnh cần cẩu 1 (A1):
            % A1_x: Tọa độ X của đỉnh cần 1 (mét)
            A1_x = craneSystem.base1(1) - craneSystem.lb1 * cos(phi1) * sin(theta1);
            % A1_y: Tọa độ Y của đỉnh cần 1 (mét)
            A1_y = craneSystem.base1(2) + craneSystem.lb1 * cos(phi1) * cos(theta1);
            % A1_z: Tọa độ Z (độ cao) của đỉnh cần 1 (mét)
            A1_z = craneSystem.base1(3) + craneSystem.lb1 * sin(phi1);
            % Gom thành vector cột 3x1
            % Mỗi đầu boom là vector CỘT 3 x 1, khác một hàng cấu hình 1 x 6.
            A1 = [A1_x; A1_y; A1_z];
            
            % Tính tọa độ 3D [X, Y, Z] của Đỉnh cần cẩu 2 (A2):
            A2_x = craneSystem.base2(1) - craneSystem.lb2 * cos(phi2) * sin(theta2);
            A2_y = craneSystem.base2(2) + craneSystem.lb2 * cos(phi2) * cos(theta2);
            A2_z = craneSystem.base2(3) + craneSystem.lb2 * sin(phi2);
            % Gom thành vector cột 3x1
            A2 = [A2_x; A2_y; A2_z];
        end
        
        % 2. HÀM CHIẾU VỀ MẶT PHẲNG ĐỨNG 2D CÁP TREO (compute2DPlaneCoords)
        % MỤC ĐÍCH: Đưa 2 đỉnh cần A1, A2 về hệ tọa độ 2D phẳng đi qua A1 và A2
        %           để SuspensionSolver giải hệ phương trình lượng giác.
        function [x1, z1, x2, z2] = compute2DPlaneCoords(A1, A2)
            % Đặt gốc trục 1D nằm ngang x1 = 0 tại vị trí A1 trên mặt phẳng XY
            x1 = 0;
            z1 = A1(3); % Độ cao Z của đỉnh cần 1
            
            % Tính khoảng cách nằm ngang (Horizontal Distance) trên mặt phẳng XY giữa A1 và A2
            % Khoảng cách chiếu xuống XY là tọa độ x2 của mặt phẳng đứng mới.
            % Các tọa độ z vẫn giữ là độ cao toàn cục.
            horizontal_dist = norm([A1(1) - A2(1), A1(2) - A2(2)]);
            
            % Tọa độ x2 bằng đúng khoảng cách nằm ngang giữa 2 đỉnh cần
            x2 = horizontal_dist;
            z2 = A2(3); % Độ cao Z của đỉnh cần 2
        end
    end
end
