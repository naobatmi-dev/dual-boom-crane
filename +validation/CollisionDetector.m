% COLLISIONDETECTOR - Kiểm tra va chạm của mô hình ĐƯỜNG TÂM 3D.
% Năm đoạn: base1-A1, base2-A2, A1-B1, A2-B2, B1-B2.
% Kiểm tra nền z=0, các cặp đoạn không chung khớp và giao với hộp AABB.
% Mô hình cũ có dung sai thu nhỏ hộp 0.25 m để đặt dầm lên bục.
% Đệm phụ clearance giảm mức thu nhỏ: mặc định 0.25-0.10=0.15 m.
% Vì vậy đệm phụ không phải khoảng hở so với bề mặt hộp gốc và mô hình
% đường tâm chưa biểu diễn đầy đủ thể tích cơ khí của thiết bị thật.

classdef CollisionDetector
    methods (Static)
        % 1. HÀM CHECK VA CHẠM TỔNG THỂ (check)
        function isColliding = check(config, A1, A2, state, craneSystem, cfg)
            % Khi không truyền cfg, dùng hình học gốc; truyền cfg thì bổ sung đệm lập kế hoạch.
            clearance=0;
            if nargin>=6,clearance=cfg.collision_clearance;end
            base1 = craneSystem.base1(:);
            base2 = craneSystem.base2(:);
            [B1, B2] = validation.EdgeValidator.getB1B2(config, state, craneSystem);

            % Tập hợp 5 đoạn đường tâm 3D của hệ thống
            lines = {
                [base1, A1]; ... % Đoạn 1: Cần cẩu 1 (Gốc 1 -> Đỉnh A1)
                [base2, A2]; ... % Đoạn 2: Cần cẩu 2 (Gốc 2 -> Đỉnh A2)
                [A1, B1]; ...    % Đoạn 3: Cáp tời 1 (Đỉnh A1 -> Đầu dầm B1)
                [A2, B2]; ...    % Đoạn 4: Cáp tời 2 (Đỉnh A2 -> Đầu dầm B2)
                [B1, B2] ...     % Đoạn 5: Thanh dầm thép (Đầu B1 -> Đầu B2)
            };

            % KIỂM TRA 1: VA CHẠM XUYÊN ĐẤT (Z < 0)
            for i = 1:numel(lines)
                if min(lines{i}(3, :)) < -1e-6
                    isColliding = true; % Có điểm bị chìm xuống dưới mặt đất -> Va chạm!
                    return;
                end
            end

            % KIỂM TRA 2: VA CHẠM GIỮA CÁC BỘ PHẬN CẨU VỚI NHAU (Line-Line Distance)
            % Các cặp đoạn không chung khớp nối thiết kế
            % Không kiểm tra các bộ phận phải tiếp xúc tại cùng một khớp thiết kế.
            pairs = [1 2; 1 4; 1 5; 2 3; 2 5; 3 4];
            for i = 1:size(pairs, 1)
                % Nếu khoảng cách ngắn nhất giữa 2 đoạn thẳng < 0.05m -> Va chạm cẩu-cẩu!
                if validation.CollisionDetector.lineLineDist(lines{pairs(i, 1)}, ...
                        lines{pairs(i, 2)}) < 0.05+clearance
                    isColliding = true;
                    return;
                end
            end

            % KIỂM TRA 3: VA CHẠM VỚI CÁC KHỐI HỘP VẬT CẢN AABB (Slabs Test)
            for i = 1:size(craneSystem.obstacles, 1)
                box = craneSystem.obstacles(i, :);
                % Trừ 0.25m dung sai biên để dầm có thể gác sát mặt bục mà không bị báo lỗi đâm xuyên
                % Thu biên dưới vào và biên trên vào theo dung sai gốc trừ đệm phụ.
                % Đệm phụ tăng thì lòng hộp cấm lớn hơn, kiểm tra trở nên thận trọng hơn.
                box(1:3) = box(1:3) + 0.25-clearance;
                box(4:6) = box(4:6) - 0.25+clearance;
                if any(box(1:3) >= box(4:6))
                    continue;
                end
                
                % Kiểm tra giao cắt giữa từng đoạn thẳng trong 5 đoạn với khối vật cản box
                for j = 1:numel(lines)
                    if validation.CollisionDetector.lineBoxIntersect(lines{j}, box)
                        isColliding = true; % Đoạn thẳng đâm xuyên qua tường cản -> Va chạm!
                        return;
                    end
                end
            end
            
            % Không phát hiện va chạm theo mô hình hiện tại.
            isColliding = false;
        end

        % 2. HÀM TÍNH KHOẢNG CÁCH NGẮN NHẤT GIỮA 2 ĐOẠN THẲNG 3D (lineLineDist)
        % Tìm khoảng cách ngắn nhất giữa hai ĐOẠN hữu hạn, không phải hai đường thẳng vô hạn.
        % Các tham số s,t bị kẹp vào [0,1] để không đi vượt hai đầu đoạn.
        function d = lineLineDist(L1, L2)
            p1 = L1(:, 1); p2 = L1(:, 2);
            p3 = L2(:, 1); p4 = L2(:, 2);
            u = p2 - p1;
            v = p4 - p3;
            w = p1 - p3;
            a = dot(u, u); b = dot(u, v); c = dot(v, v);
            d0 = dot(u, w); e = dot(v, w);
            denominator = a * c - b * b;

            % Hai hướng gần song song cần xử lý riêng để tránh chia cho số gần 0.
            if denominator < 1e-12
                s = 0;
                t = min(1, max(0, e / max(c, eps)));
            else
                s = min(1, max(0, (b * e - c * d0) / denominator));
                t = (a * e - b * d0) / denominator;
                if t < 0
                    t = 0;
                    s = min(1, max(0, -d0 / max(a, eps)));
                elseif t > 1
                    t = 1;
                    s = min(1, max(0, (b - d0) / max(a, eps)));
                end
            end
            d = norm(w + s * u - t * v);
        end

        % 3. HÀM KIỂM TRA GIAO CẮT ĐOẠN THẲNG VÀ KHỐI HỘP AABB (lineBoxIntersect - Slabs Test)
        % Kiểm tra Slabs: xét khoảng tham số t mà đoạn nằm trong hộp theo từng trục.
        % Giao của ba khoảng không rỗng nghĩa đoạn chạm/xuyên hộp.
        function hit = lineBoxIntersect(L, box)
            p = L(:, 1);
            direction = L(:, 2) - p;
            lower = box(1:3)';
            upper = box(4:6)';
            tMin = 0;
            tMax = 1;

            % Kiểm tra giao cắt lần lượt trên cả 3 trục X, Y, Z
            % Nếu đoạn song song một mặt và nằm ngoài miền trục đó thì không giao nhau.
            for axis = 1:3
                if abs(direction(axis)) < 1e-12
                    if p(axis) < lower(axis) || p(axis) > upper(axis)
                        hit = false;
                        return;
                    end
                else
                    t1 = (lower(axis) - p(axis)) / direction(axis);
                    t2 = (upper(axis) - p(axis)) / direction(axis);
                    tMin = max(tMin, min(t1, t2));
                    tMax = min(tMax, max(t1, t2));
                    if tMin > tMax
                        hit = false; % Không giao nhau
                        return;
                    end
                end
            end
            hit = true; % Có giao cắt với vật cản AABB!
        end
    end
end
