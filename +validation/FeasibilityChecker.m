% FEASIBILITYCHECKER - Kiểm tra MỘT cấu hình hình học.
% Đầu vào config 1 x 6, sys hình học và cfg tham số; đầu ra isFeasible và state.
% Thứ tự: dữ liệu hữu hạn -> giới hạn biến -> đầu boom -> tư thế treo tĩnh
% -> góc nghiêng tĩnh -> va chạm. Sai ở đâu trả false ngay để tiết kiệm tính.
% Hàm này không kiểm tra chuyển động giữa hai node; việc đó thuộc EdgeValidator.
% Góc tĩnh không đồng nghĩa góc swing động; không giải phương trình lực trong hàm này.

classdef FeasibilityChecker
    methods (Static)
        function [isFeasible, suspensionState] = check(config, craneSystem, plannerConfig)
            isFeasible = false;
            suspensionState = [];
            % Chặn dữ liệu sai kích thước/NaN/Inf trước khi dùng lượng giác và so sánh giới hạn.
            if ~isnumeric(config) || ~isreal(config) || numel(config)~=6 || ...
                    any(~isfinite(config(:)))
                return;
            end
            config=config(:)';
            
            % BƯỚC 1: KIỂM TRA GIỚI HẠN BIẾN (Bounds Check - Hình 4, Dòng 2)
            lims = craneSystem.limits;
            
            % Check góc quay theta1 và theta2
            if config(1) < lims.theta_min || config(1) > lims.theta_max || ...
               config(4) < lims.theta_min || config(4) > lims.theta_max
                return;
            end
            
            % Check góc nâng phi1 và phi2
            if config(2) < lims.phi_min || config(2) > lims.phi_max || ...
               config(5) < lims.phi_min || config(5) > lims.phi_max
                return;
            end
            
            % Check chiều dài cáp tời lh1 và lh2
            if config(3) < lims.lh_min || config(3) > lims.lh_max1 || ...
               config(6) < lims.lh_min || config(6) > lims.lh_max2
                return;
            end
            
            % BƯỚC 2: TÍNH ĐỘNG HỌC THUẬN 3D VỊ TRÍ ĐỈNH CẦN A1, A2
            % Đổi sáu biến cấu hình sang tọa độ đầu boom trước khi giải tư thế treo.
            [A1, A2] = kinematics.ForwardKinematics.computeBoomEnds(config, craneSystem);
            
            % BƯỚC 3: BÁC BỎ NHANH (Fast Rejection - Hình 4, Dòng 4)
            % Nếu khoảng cách 2 đỉnh cần > (lh1 + lh2 + lobj), 2 cẩu quá xa không thể treo dầm
            distA1A2 = norm(A1 - A2);
            if distA1A2 > (config(3) + config(6) + craneSystem.lobj)
                return; % Bác bỏ ngay lập tức để tiết kiệm thời gian tính toán
            end
            
            % BƯỚC 4: GIẢI CÂN BẰNG TĨNH CÁP TREO (Suspension Solver)
            % Chiếu về mặt phẳng 2D đứng
            [x1, z1, x2, z2] = kinematics.ForwardKinematics.compute2DPlaneCoords(A1, A2);
            
            % Giải thế năng tối thiểu tìm góc nghiêng cáp và dầm
            % Nếu hai chiều dài cáp và dầm không thể khép kín theo mô hình thì loại node.
            [valid, state] = kinematics.SuspensionSolver.solve(...
                x1, z1, x2, z2, config(3), config(6), craneSystem.lobj, plannerConfig.phi_h_max);
            
            if ~valid
                return; % Không tồn tại trạng thái cân bằng vật lý -> Loại bỏ
            end
            
            % BƯỚC 5: KIỂM TRA GIỚI HẠN GÓC NGHIÊNG CÁP & DẦM (Tilt Check - Hình 4, Dòng 6)
            % Góc nghiêng cáp 1, cáp 2 và dầm không được vượt quá ngưỡng phi_h_max, phi_obj_max (10 độ)
            if abs(state.phi_h1) > plannerConfig.phi_h_max || ...
               abs(state.phi_h2) > plannerConfig.phi_h_max || ...
               abs(state.phi_obj) > plannerConfig.phi_obj_max
                return;
            end
            
            % BƯỚC 6: KIỂM TRA VA CHẠM HÌNH HỌC 3D (Collision Check - Hình 4, Dòng 8)
            % Kiểm tra va chạm xuyên đất, va chạm cẩu-cẩu và va chạm 3D với vật cản AABB
            % Kiểm tra các đoạn thân cẩu với nhau, với nền và vật cản; dùng đệm cấu hình.
            % Chi phí F_obs thấp không thay thế phép kiểm tra bắt buộc này.
            collision = validation.CollisionDetector.check(config, A1, A2, state, craneSystem, plannerConfig);
            if collision
                return; % Phát hiện va chạm -> Bác bỏ
            end
            
            % Cấu hình vượt qua tất cả 6 bước -> đạt các phép kiểm tra hình học đã định nghĩa.
            isFeasible = true;
            suspensionState = state;
        end
    end
end
