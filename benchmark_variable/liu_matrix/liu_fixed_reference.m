function model=liu_fixed_reference(y,yd,p)
% Mốc dây cố định, theo Eq.(13)-(20) của Liu et al., AMC 2024.
% y=[theta1 theta2 phi1 phi2 alpha1]'. Hai dây có cùng chiều dài p.ell.
% Chia sẻ phép chọn nhánh hình học; KHÔNG dùng Jacobian hay M,C,G của bản tời.
% Dùng trực tiếp các biểu thức tọa độ công bố và đạo hàm complex step.
    y=y(:); yd=yd(:);
    validateattributes(y,{'double'},{'real','finite','numel',5});
    validateattributes(yd,{'double'},{'real','finite','numel',5});
    x10=LiuDualBoom.close([y;p.ell;p.ell],p);
    x=x10(1:8);
    closure=@(q)paperClosure(q,p);
    position=@(q)paperPosition(q,p);
    D=jac(closure,x);
    H=[eye(5);-(D(:,6:8)\D(:,1:5))];
    v=H*yd;
    Jp=jac(position,x);
    % Đạo hàm theo hướng trong không gian 8 biến, không khép kín lại hai
    % điểm lệch nhỏ: Eq.(20) cần đạo hàm của các biểu thức trước khi chiếu.
    h=1e-5/max(1,norm(v,inf));
    Jpd=(jac(position,x+h*v)-jac(position,x-h*v))/(2*h);
    Dd=(jac(closure,x+h*v)-jac(closure,x-h*v))/(2*h);
    Hd=[zeros(5);-(D(:,6:8)\(Dd*H))];
    J=p.boomMass*p.L^2/3; m=p.payloadMass; L=p.L; g=p.g;
    A=diag([J J J J 0 0 0 0])+m*(Jp.'*Jp);
    B=m*(Jp.'*Jpd);
    % Vectơ trọng trường 8 chiều in trực tiếp sau phương trình (20).
    G=g*[(m+p.boomMass)*L*cos(x(1))/2; ...
         (m+p.boomMass)*L*cos(x(2))/2;0;0; ...
         m*p.ell*sin(x(5))/2;m*p.ell*sin(x(6))/2;-m*p.d*cos(x(7));0];
    model.M=H.'*A*H; model.C=H.'*(A*Hd+B*H); model.G=H.'*G;
    model.H=H; model.Hdot=Hd; model.A=A; model.B=B; model.x=x;
    model.Jp=Jp; model.P=position(x); model.closure=closure(x);
end

function pCOM=paperPosition(x,p)
% Eq.(14)-(16), giữ nguyên dấu, kể cả đoạn lệch d từ trung điểm tới COM.
    L=p.L; l=p.ell; d=p.d; s=p.s;
    t1=x(1);t2=x(2);f1=x(3);f2=x(4);a1=x(5);a2=x(6);a3=x(7);a4=x(8);
    z=l*(sin(a1)+sin(a2))/2-d*cos(a3);
    pCOM=[L*(cos(t1)*cos(f1)-cos(t2)*cos(f2))/2+z*sin(a4)+s/2; ...
          L*(cos(t1)*sin(f1)+cos(t2)*sin(f2))/2+z*cos(a4); ...
          L*(sin(t1)+sin(t2))/2-l*(cos(a1)+cos(a2))/2-d*sin(a3)];
end

function c=paperClosure(x,p)
% Eq.(1)-(3). Công thức lượng giác độc lập với kinematics của bản tời.
    L=p.L; l=p.ell; w=p.w; s=p.s;
    t1=x(1);t2=x(2);f1=x(3);f2=x(4);a1=x(5);a2=x(6);a3=x(7);a4=x(8);
    k=l*sin(a1)+2*w*sin(a3)-l*sin(a2);
    c=[L*(cos(t1)*cos(f1)+cos(t2)*cos(f2))+k*sin(a4)-s; ...
       L*(cos(t1)*sin(f1)-cos(t2)*sin(f2))+k*cos(a4); ...
       L*(sin(t1)-sin(t2))-l*cos(a1)-2*w*cos(a3)+l*cos(a2)];
end

function J=jac(fun,x)
    h=1e-25; f=fun(x);
    J=zeros(numel(f),numel(x));
    for j=1:numel(x)
        xc=x; xc(j)=xc(j)+1i*h;
        J(:,j)=imag(fun(xc))/h;
    end
end
