% EDGEVALIDATOR - Kiểm tra một CẠNH giữa hai cấu hình C1,C2.
% Hai mút hợp lệ vẫn có thể có cấu hình ở giữa xuyên vật cản.
% Chia cạnh theo bước góc, bước chiều dài cáp và dịch chuyển đầu dầm.
% Mỗi mẫu nội suy C=C1+t*(C2-C1) được gửi qua FeasibilityChecker.
% t là tham số đoạn, không phải thời gian. Đây là kiểm tra lấy mẫu, không phải
% chứng minh va chạm liên tục chính xác. interpNodes chứa các mẫu bên trong.
% getB1B2 đổi nghiệm treo tĩnh thành hai điểm gắn cáp trên dầm trong XYZ.

classdef EdgeValidator
    methods (Static)
        % 1. HÀM KIỂM TRA ĐOẠN NỐI CẠNH (validateEdge)
        function [isValid, interpNodes] = validateEdge(C1, C2, craneSystem, plannerConfig)
            isValid = false;
            interpNodes = [];
            
            % 1. Kiểm tra feasibility của điểm đầu C1
            [isFeasible1, state1] = validation.FeasibilityChecker.check(C1, craneSystem, plannerConfig);
            if ~isFeasible1
                return;
            end
            
            % 2. Kiểm tra feasibility của điểm cuối C2
            [isFeasible2, state2] = validation.FeasibilityChecker.check(C2, craneSystem, plannerConfig);
            if ~isFeasible2
                return;
            end
            
            % 3. Tính toán vị trí 3D hai đầu dầm thép (B1, B2) tại C1 và C2
            [B1_1, B2_1] = validation.EdgeValidator.getB1B2(C1, state1, craneSystem);
            [B1_2, B2_2] = validation.EdgeValidator.getB1B2(C2, state2, craneSystem);
            
            % 4. Tính quãng đường dịch chuyển 3D của đầu dầm 1 và đầu dầm 2
            distB1 = norm(B1_1 - B1_2);
            distB2 = norm(B2_1 - B2_2);
            avg_dist = (distB1 + distB2) / 2; % Quãng đường dịch chuyển 3D trung bình
            
            % 5. Tách riêng độ thay đổi góc và chiều dài cáp (không trộn radian với mét).
            % Tách góc và chiều dài để không dùng một ngưỡng duy nhất cho cả radian và mét.
            angleDelta=max(abs(C2([1 2 4 5])-C1([1 2 4 5])));
            hoistDelta=max(abs(C2([3 6])-C1([3 6])));
            
            % 6. Chọn mật độ nội suy từ ba ngưỡng hình học cấu hình.
            % Lấy số đoạn lớn nhất do ba yêu cầu bước đặt ra; ceil làm tròn lên.
            n_interp=max([1,ceil(avg_dist/plannerConfig.d_step), ...
                ceil(angleDelta/plannerConfig.edge_angle_step), ...
                ceil(hoistDelta/plannerConfig.edge_hoist_step)]);
            
            % Khởi tạo ma trận lưu các điểm nội suy
            interpNodes = zeros(max(0, n_interp - 1), 6);
            
            % 7. VÒNG LẶP NỘI SUY VÀ KIỂM TRA TẤT CẢ CÁC ĐIỂM TRUNG GIAN (Phương trình 21)
            % Bỏ hai mút vì đã kiểm tra; xét tất cả các mẫu bên trong.
            for m = 1:(n_interp - 1)
                % Nội suy tuyến tính C-space theo Phương trình 21
                C_m = C1 + (C2 - C1) * (m / n_interp);
                
                interpNodes(m, :) = C_m;
                
                % Thẩm định an toàn tại điểm trung gian C_m
                isFeasible = validation.FeasibilityChecker.check(C_m, craneSystem, plannerConfig);
                if ~isFeasible
                    return; % Chỉ cần 1 điểm trung gian va chạm -> Loại bỏ cả cạnh!
                end
            end
            
            % Toàn bộ các điểm trung gian đều đạt kiểm tra tại các mẫu đã xét!
            isValid = true;
        end
        
        % 2. HÀM TÍNH TỌA ĐỘ 3D HAI ĐẦU DẦM THÉP B1, B2 (getB1B2)
        function [B1, B2] = getB1B2(config, state, craneSystem)
            % Lấy tọa độ 3D đỉnh cần A1, A2
            [A1, A2] = kinematics.ForwardKinematics.computeBoomEnds(config, craneSystem);
            
            % Tính vector hướng nằm ngang u_horiz nối từ A1 sang A2 trên mặt phẳng XY
            dir_A1_A2 = A2 - A1;
            dir_A1_A2(3) = 0; % Khóa thành phần Z bằng 0 để lấy hướng nằm ngang
            dist_horiz = norm(dir_A1_A2);
            if dist_horiz > 1e-4
                u_horiz = dir_A1_A2 / dist_horiz;
            else
                u_horiz = [1; 0; 0];
            end
            
            % Tính tọa độ 3D của Đầu dầm 1 (B1) và Đầu dầm 2 (B2) theo góc nghiêng cáp ph1, ph2
            % Cáp 1 lệch theo hướng ngang A1->A2 và đi xuống theo Z.
            B1 = A1 + u_horiz * config(3) * sin(state.phi_h1) - [0; 0; config(3) * cos(state.phi_h1)];
            % Cáp 2 dùng dấu ngang đối xứng; cùng dùng nghiệm phi_h2 do bộ giải trả về.
            B2 = A2 - u_horiz * config(6) * sin(state.phi_h2) - [0; 0; config(6) * cos(state.phi_h2)];
        end
    end
end
