% CRANEGEOMETRY - Các điểm thân cẩu và hàm phạt mềm tránh vật cản.
% Mô hình thân gồm năm đoạn: hai boom, hai cáp, một dầm.
% bodyPoints lấy mẫu các đoạn để tính CHI PHÍ; phép kiểm tra bắt buộc
% vẫn do FeasibilityChecker/CollisionDetector thực hiện trên hình học tương ứng.
% Khoảng cách có dấu D: ngoài hộp dương, trong hộp âm, trên biên bằng 0.

classdef CraneGeometry
    methods (Static)
        % Đầu vào q là cấu hình 1 x 6; đầu ra points là (5*n) x 3 tọa độ XYZ.
        function [points,ok]=bodyPoints(q,sys,cfg)
            % Tính đầu boom từ góc, rồi giải tư thế treo tĩnh để biết hai điểm gắn dầm.
            [A1,A2]=kinematics.ForwardKinematics.computeBoomEnds(q,sys);
            [x1,z1,x2,z2]=kinematics.ForwardKinematics.compute2DPlaneCoords(A1,A2);
            [ok,state]=kinematics.SuspensionSolver.solve(x1,z1,x2,z2, ...
                q(3),q(6),sys.lobj,cfg.phi_h_max);
            points=[];
            if ~ok,return;end
            [B1,B2]=validation.EdgeValidator.getB1B2(q,state,sys);
            % Mỗi cột first/last là hai mút của một bộ phận; t nội suy trên chính đoạn đó.
            first=[sys.base1(:),sys.base2(:),A1,A2,B1];
            last=[A1,A2,B1,B2,B2];
            % Mặc định 17 mẫu mỗi bộ phận -> 85 điểm tại mỗi cấu hình.
            n=cfg.chomp_body_samples;t=linspace(0,1,n)';
            points=zeros(5*n,3);
            for part=1:5
                points((part-1)*n+(1:n),:)=first(:,part)'+t*(last(:,part)-first(:,part))';
            end
        end
        % Trả mức phạt, gradient theo XYZ và khoảng cách tới vật cản gần nhất/mặt đất.
        function [cost,gradient,distance]=obstacleCost(points,sys,cfg)
            % Khởi tạo khoảng cách tới nền z=0; gradient khoảng cách nền là [0,0,1].
            n=size(points,1);distance=points(:,3);gd=repmat([0 0 1],n,1);
            for k=1:size(sys.obstacles,1)
                box=sys.obstacles(k,:);center=(box(1:3)+box(4:6))/2;
                half=(box(4:6)-box(1:3))/2;
                % Công thức khoảng cách có dấu đến hộp: phần dương đo khoảng cách ngoài hộp;
                % phần âm đo độ sâu bên trong tới mặt gần nhất.
                offset=points-center;v=abs(offset)-half;
                positive=max(v,0);outside=sqrt(sum(positive.^2,2));
                [inside,axis]=max(v,[],2);
                d=outside+min(inside,0);
                % Tính hướng tăng khoảng cách. Ở điểm không trơn, chọn một hướng dưới gradient.
                signOffset=sign(offset);signOffset(signOffset==0)=1;
                grad=positive.*signOffset./max(outside,1e-12);
                inner=outside<1e-12;
                grad(inner,:)=0;rows=find(inner);
                linear=sub2ind(size(grad),rows,axis(inner));
                grad(linear)=signOffset(linear);
                % Chọn vật cản gần nhất cho từng điểm; không cộng lặp mọi hộp tại cùng điểm.
                use=d<distance;distance(use)=d(use);gd(use,:)=grad(use,:);
            end
            % epsilon=chomp_clearance là vùng tác dụng của chi phí mềm.
            % D<0: c=-D+epsilon/2; 0<=D<epsilon: c=(D-epsilon)^2/(2*epsilon);
            % D>=epsilon: c=0. Đây không phải điều kiện bắt buộc thay thế collision.
            clearance=cfg.chomp_clearance;
            cost=zeros(n,1);derivative=zeros(n,1);
            inside=distance<0;near=distance>=0 & distance<clearance;
            cost(inside)=-distance(inside)+clearance/2;derivative(inside)=-1;
            cost(near)=(distance(near)-clearance).^2/(2*clearance);
            derivative(near)=(distance(near)-clearance)/clearance;
            % Quy tắc chuỗi: dc/dXYZ = (dc/dD)*(dD/dXYZ).
            gradient=gd.*derivative;
        end
    end
end
