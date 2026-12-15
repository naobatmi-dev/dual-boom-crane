classdef LiuDualBoom
    % Tái lập Liu et al., AMC 2024 (DOI 10.1109/AMC58169.2024.10505706),
    % rồi mở rộng bằng hai tời lý tưởng. Không dùng giả thiết tải 6D của bản kia.
    %
    % Ký hiệu đúng paper: theta = nâng, phi = quay ngang; chi = alpha4.
    % x = [theta1 theta2 phi1 phi2 a1 a2 a3 chi l1 l2]'.
    % y = [theta1 theta2 phi1 phi2 a1 l1 l2]' là 7 tọa độ độc lập.
    % A1,A2 là đầu boom (B1,B2 trong paper); B1,B2 là móc tải (C1,C2).
    % u = [tau_theta1 tau_theta2 tau_phi1 tau_phi2 F_l1 F_l2]'.
    % F_l tính bằng N, dương theo chiều thả dây. Cáp nhẹ, không giãn, luôn căng.
    methods (Static)
        function p=parameters()
            % L, s, ell, boomMass và g lấy theo mục III. Paper không công bố
            % đủ m,d,w để tái hiện số của Fig.3/4; ba số đó dưới đây minh họa.
            p.L=.62; p.s=1.46; p.ell=.4; p.g=9.8; p.boomMass=.5;
            p.payloadMass=.65; p.d=.06;
            % Chọn 2w bằng khoảng cách hai đầu boom tại theta1=theta2=45°.
            % Nhờ vậy khởi tạo được trạng thái hai dây thẳng đứng, tải ngang.
            p.w=(p.s-2*p.L*cos(pi/4))/2;
            p.drumMass=[.06;.07]; % mu_i=J_d/r_d^2, khối lượng quy đổi [kg], minh họa.
            p.branch=+1;           % Nhánh nghiệm treo dưới ở cấu hình mặc định.
        end

        function [x,k]=close(y,p)
            % Giải ba ràng buộc, không dùng tối ưu: tìm mặt phẳng đứng từ A1,A2,
            % rồi tìm B2 bằng giao hai đường tròn trong chính mặt phẳng đó.
            y=y(:);
            validateattributes(y,{'double'},{'real','finite','numel',7});
            if any(y(6:7)<=0), error('Liu:Length','Chiều dài dây phải dương.'); end
            x=[y(1:5);zeros(3,1);y(6:7)];
            a1=LiuDualBoom.boom(x,zeros(10,1),p,1);
            a2=LiuDualBoom.boom(x,zeros(10,1),p,2);
            delta=a2-a1; h=norm(delta(1:2));
            if h<1e-9, error('Liu:Plane','Không xác định được phương ngang của mặt phẳng dây.'); end
            x(8)=atan2(delta(1),delta(2));
            cA=[h;delta(3)];
            cB=y(6)*[sin(y(5));-cos(y(5))];
            deltaCenters=cB-cA; D=norm(deltaCenters);
            if D<1e-10, error('Liu:Closure','Hai tâm đường tròn trùng nhau.'); end
            e=deltaCenters/D; eperp=[-e(2);e(1)];
            R1=y(7); R2=2*p.w;
            a=(R1^2-R2^2+D^2)/(2*D);
            rad=R1^2-a^2;
            if rad<=1e-12
                error('Liu:Closure','Cấu hình vô nghiệm hoặc hai đường tròn tiếp xúc (suy biến).');
            end
            B2=cA+a*e+p.branch*sqrt(rad)*eperp;
            v2=B2-cA; v3=B2-cB;
            x(6)=atan2(v2(1),-v2(2));
            x(7)=atan2(v3(1),-v3(2)); % Tải ngang tương ứng alpha3=90° theo paper.
            if nargout>1, k=LiuDualBoom.kinematics(x,zeros(10,1),p); end
        end

        function k=kinematics(x,v,p)
            % F=A1+l1*e1+2*w*e3-A2-l2*e2=0 là (1)-(3).
            % P lấy trung điểm hai móc rồi trừ độ lệch d theo pháp tuyến tải.
            % Với mọi điểm: vận tốc = J*v; gia tốc = J*xdd + Jdot*v.
            [k.A1,J1,J1d]=LiuDualBoom.boom(x,v,p,1);
            [k.A2,J2,J2d]=LiuDualBoom.boom(x,v,p,2);
            [r1,R1,R1d]=LiuDualBoom.offset(x,v,5,0,x(9),9);
            [r2,R2,R2d]=LiuDualBoom.offset(x,v,6,0,x(10),10);
            [beam,Q,Qd]=LiuDualBoom.offset(x,v,7,0,2*p.w,0);
            [dOff,N,Nd]=LiuDualBoom.offset(x,v,7,pi/2,p.d,0);
            k.B1=k.A1+r1; k.B2=k.A2+r2;
            JB1=J1+R1; JB2=J2+R2;
            JB1d=J1d+R1d; JB2d=J2d+R2d;
            k.F=k.B1+beam-k.B2;
            k.D=JB1+Q-JB2; k.Ddot=JB1d+Qd-JB2d;
            k.P=(k.B1+k.B2)/2-dOff;
            k.JP=(JB1+JB2)/2-N; k.JPdot=(JB1d+JB2d)/2-Nd;
            k.sumBoomZ=k.A1(3)+k.A2(3);
            k.JBoomZ=J1(3,:)+J2(3,:);
        end

        function model=assemble(y,yd,p)
            % D là Jacobian của 3 ràng buộc. H ánh xạ tốc độ độc lập sang
            % tốc độ 10 tọa độ, D*H=0. Đạo hàm D*H=0 cho Hdot.
            yd=yd(:);
            validateattributes(yd,{'double'},{'real','finite','numel',7});
            y=y(:); x=LiuDualBoom.close(y,p);
            k=LiuDualBoom.kinematics(x,zeros(10,1),p);
            independent=[1:5 9:10]; dependent=6:8;
            Ddep=k.D(:,dependent);
            if rcond(Ddep)<1e-10, error('Liu:Chart','Chart góc alpha1 suy biến.'); end
            H=zeros(10,7); H(independent,:)=eye(7);
            H(dependent,:)=-Ddep\k.D(:,independent);
            v=H*yd;
            k=LiuDualBoom.kinematics(x,v,p);
            Hd=zeros(10,7); Hd(dependent,:)=-Ddep\(k.Ddot*H);
            % Giữ Eq.(13), kể cả J hằng của boom và không có K quay tải.
            % Hai hạng mới duy nhất trong K là (1/2)*mu_i*ld_i^2 của tang.
            J=p.boomMass*p.L^2/3;
            kdiag=[repmat(J,4,1);zeros(4,1);p.drumMass(:)];
            A=diag(kdiag)+p.payloadMass*(k.JP.'*k.JP);
            B=p.payloadMass*(k.JP.'*k.JPdot);
            G=p.payloadMass*p.g*k.JP(3,:).'+p.boomMass*p.g*k.JBoomZ.'/2;
            model.M=H.'*A*H;
            model.C=H.'*(A*Hd+B*H);
            model.G=H.'*G;
            model.H=H; model.Hdot=Hd; model.A=A; model.B=B;
            model.rawGravity=G; model.x=x; model.v=v; model.k=k;
            model.kinetic=.5*v.'*A*v;
            model.potential=p.g*(p.payloadMass*k.P(3)+.5*p.boomMass*k.sumBoomZ);
            model.energy=model.kinetic+model.potential;
        end

        function [ydd,out]=forward(y,yd,u,p)
            % Sáu đầu vào, alpha1 không có dẫn động trực tiếp.
            u=u(:);
            validateattributes(u,{'double'},{'real','finite','numel',6});
            out=LiuDualBoom.assemble(y,yd,p);
            ydd=out.M\([u(1:4);0;u(5:6)]-out.C*yd(:)-out.G);
            out=LiuDualBoom.outputs(out,ydd,u,p);
        end

        function [ydd,out]=locked(y,yd,torque,p)
            % Khóa cơ khí hai tời: l_dot=l_ddot=0; lực giữ do hệ tính,
            % KHÔNG phải gán F_l=0 (đặt 0 nghĩa là cho tang quay tự do).
            y=y(:); yd=yd(:); torque=torque(:);
            validateattributes(torque,{'double'},{'real','finite','numel',4});
            if any(yd(6:7)~=0), error('Liu:Locked','Tốc độ tời phải bằng 0 khi khóa.'); end
            out=LiuDualBoom.assemble(y,yd,p);
            rhs=out.C*yd+out.G;
            ydd=[out.M(1:5,1:5)\([torque;0]-rhs(1:5));0;0];
            effort=out.M*ydd+rhs;
            out=LiuDualBoom.outputs(out,ydd,[torque;effort(6:7)],p);
        end
    end

    methods (Static,Access=private)
        function out=outputs(out,a,u,p)
            out.acceleration=a;
            out.xdd=out.H*a+out.Hdot*out.v([1:5 9:10]);
            out.tension=p.drumMass(:).*a(6:7)-u(5:6);
            out.taut=all(out.tension>0);
            out.effort=u;
            out.constraintAcceleration=out.k.D*out.xdd+out.k.Ddot*out.v;
            out.inputPower=u.'*out.v([1:4 9:10]);
        end

        function [A,J,Jd]=boom(x,v,p,i)
            th=x(i); ph=x(i+2); td=v(i); pd=v(i+2);
            sgn=3-2*i; % +1 ở cẩu 1, -1 ở cẩu 2 trên trục X của paper.
            z=[0;0;1]; e=[sgn*cos(ph);sin(ph);0]; ep=[-sgn*sin(ph);cos(ph);0];
            O=[(i-1)*p.s;0;0];
            A=O+p.L*(cos(th)*e+sin(th)*z);
            J=zeros(3,10); Jd=J;
            J(:,i)=p.L*(-sin(th)*e+cos(th)*z);
            J(:,i+2)=p.L*cos(th)*ep;
            Jd(:,i)=-p.L*((cos(th)*e+sin(th)*z)*td+sin(th)*ep*pd);
            Jd(:,i+2)=-p.L*(sin(th)*ep*td+cos(th)*e*pd);
        end

        function [r,J,Jd]=offset(x,v,col,shift,L,lenCol)
            a=x(col)+shift; chi=x(8); ad=v(col); cd=v(8);
            z=[0;0;1]; e=[sin(chi);cos(chi);0]; ep=[cos(chi);-sin(chi);0];
            u=sin(a)*e-cos(a)*z; ua=cos(a)*e+sin(a)*z; uc=sin(a)*ep;
            uad=-u*ad+cos(a)*ep*cd;
            ucd=cos(a)*ep*ad-sin(a)*e*cd;
            Ld=0; if lenCol, Ld=v(lenCol); end
            r=L*u;
            J=zeros(3,10); Jd=J;
            J(:,col)=L*ua; J(:,8)=L*uc;
            Jd(:,col)=Ld*ua+L*uad; Jd(:,8)=Ld*uc+L*ucd;
            if lenCol
                J(:,lenCol)=u;
                Jd(:,lenCol)=ua*ad+uc*cd;
            end
        end
    end
end
