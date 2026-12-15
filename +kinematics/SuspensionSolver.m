% SUSPENSIONSOLVER - Giải hình học cáp/dầm theo mô hình treo tĩnh.
% Đầu vào là hai điểm treo trong mặt phẳng đứng, hai chiều dài cáp, chiều dài dầm.
% Đầu ra valid cho biết có nghiệm; state chứa góc hai cáp, góc dầm và tâm dầm.
% Quét 50 góc cáp 1; với mỗi góc giải hai nhánh của cáp 2 rồi thử khép kín dầm.
% Trong các nghiệm hợp lệ, chọn tâm dầm thấp nhất theo quy tắc tĩnh của mô hình.
% Đây là phép tìm tĩnh rời rạc, không phải tích phân phương trình swing theo thời gian.

classdef SuspensionSolver
    methods (Static)
        function [valid,state] = solve(x1,z1,x2,z2,lh1,lh2,lobj,phi_h_max)
            valid=false; state=[];
            % Mỗi hàng là một góc cáp 1; tính đồng thời các ứng viên bằng phép toán mảng.
            ph1=linspace(-phi_h_max,phi_h_max,50)';
            % Từ điều kiện khép kín nhận được A*sin(phi_h2)+B*cos(phi_h2)+C=0.
            A=2*(x1-x2)*lh2+2*lh1*lh2*sin(ph1);
            B=2*(z1-z2)*lh2-2*lh1*lh2*cos(ph1);
            C=(x1-x2)^2+(z1-z2)^2+lh1^2+lh2^2 ...
                +2*(x1-x2)*lh1*sin(ph1)-2*(z1-z2)*lh1*cos(ph1)-lobj^2;
            % Bình phương/khử cos để đưa về phương trình bậc hai theo sin(phi_h2).
            a=A.^2+B.^2; b=2*A.*C; c=C.^2-B.^2;
            disc=b.^2-4*a.*c;
            % Hai nhánh nghiệm bậc hai; các hàng có biệt thức âm sẽ bị mask loại bỏ.
            % max(disc,0) chỉ tránh căn phức trong tính mảng, không biến nghiệm âm thành hợp lệ.
            roots=[(-b+sqrt(max(disc,0)))./(2*a),(-b-sqrt(max(disc,0)))./(2*a)];
            % Xen kẽ hai nhánh của từng góc cáp 1 để giữ thứ tự chọn nghiệm nhất quán.
            r=reshape(roots',[],1);
            p1=repelem(ph1,2); aa=repelem(A,2); bb=repelem(B,2); cc=repelem(C,2);
            % Chỉ giữ biệt thức không âm, mẫu số đủ lớn và sin nằm trong [-1,1].
            mask=repelem(disc>=0 & a>eps,2) & abs(r)<=1;
            p2=asin(max(-1,min(1,r)));
            % oc/os là cos/sin góc dầm suy ra từ vị trí hai đầu cáp.
            oc=(x2-x1-lh1*sin(p1)-lh2*sin(p2))/lobj;
            os=(z2-z1+lh1*cos(p1)-lh2*cos(p2))/lobj;
            % Thử lại phương trình gốc để loại nghiệm ngoại lai do bình phương;
            % đồng thời kiểm tra oc^2+os^2 gần bằng 1.
            mask=mask & abs(aa.*sin(p2)+bb.*cos(p2)+cc)<=1e-2 ...
                & abs(oc.^2+os.^2-1)<=1e-2;
            po=atan2(os,oc);
            % Mô hình tĩnh chọn nghiệm có cao độ tâm thấp nhất trong tập ứng viên.
            height=z1-lh1*cos(p1)+(lobj/2)*sin(po);
            % Gán vô cùng cho nghiệm bị loại để min không thể chọn chúng.
            height(~mask)=inf;
            [height,index]=min(height);
            if ~isfinite(height),return;end
            % Các góc trong state dùng radian; Oz/Ox dùng mét trong mặt phẳng đứng.
            state=struct('phi_h1',p1(index),'phi_h2',p2(index), ...
                'phi_obj',po(index),'Oz',height, ...
                'Ox',x1+lh1*sin(p1(index))+(lobj/2)*cos(po(index)));
            valid=true;
        end
    end
end
