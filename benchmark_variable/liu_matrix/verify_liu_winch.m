function results=verify_liu_winch()
% Chạy: results = verify_liu_winch. Không mở hình, không cần toolbox.
    p=LiuDualBoom.parameters();
    y0=[pi/4;pi/4;0;0;0;p.ell;p.ell]; zero=zeros(7,1);
    equilibrium=LiuDualBoom.assemble(y0,zero,p);
    assert(norm(equilibrium.k.F,inf)<1e-12);
    assert(abs(equilibrium.G(5))<1e-12);
    u0=equilibrium.G([1:4 6:7]);
    [astatic,static]=LiuDualBoom.forward(y0,zero,u0,p);
    assert(norm(astatic,inf)<1e-10);
    assert(norm(static.tension-p.payloadMass*p.g/2,inf)<1e-10);
    results.staticTensionN=static.tension;

    % Kiểm tra một tư thế lệch đối xứng, có cả tốc độ quay, nâng và lắc dây.
    yf=y0+[.08;-.03;.06;-.05;.13;0;0];
    vf=[.12;-.17;.22;-.08;.14;0;0];
    ref=liu_fixed_reference(yf(1:5),vf(1:5),p);
    ext=LiuDualBoom.assemble(yf,vf,p);
    results.fixedClosureError=max(norm(ref.closure,inf),norm(ext.k.F,inf));
    results.fixedPositionError=norm(ref.P-ext.k.P,inf);
    results.fixedHerror=norm(ref.H-ext.H(1:8,1:5),inf);
    results.fixedHdotError=norm(ref.Hdot-ext.Hdot(1:8,1:5),inf);
    results.fixedMerror=norm(ref.M-ext.M(1:5,1:5),inf);
    results.fixedCerror=norm(ref.C-ext.C(1:5,1:5),inf);
    results.fixedGerror=norm(ref.G-ext.G(1:5),inf);
    assert(results.fixedClosureError<1e-12 && results.fixedPositionError<1e-12);
    assert(results.fixedHerror<1e-11 && results.fixedHdotError<1e-7);
    assert(results.fixedMerror<1e-11 && results.fixedCerror<1e-8 && results.fixedGerror<1e-11);
    % Đối chiếu thêm một số phần tử IN TƯỜNG MINH, độc lập với bản đạo hàm.
    x=ref.x; m=p.payloadMass; L=p.L; l=p.ell; J=p.boomMass*L^2/3;
    cols=[ref.A(1,1);ref.A(1,2);ref.A(3,3);ref.A(5,5)];
    fromPaper=[m*L^2/4+J; ...
        m*L^2/4*(cos(x(1))*cos(x(2))-sin(x(1))*sin(x(2))*cos(x(3)+x(4))); ...
        m*L^2/4*cos(x(1))^2+J; m*l^2/4];
    paperC5=l*sin(x(5)-x(6))/(2*p.w*sin(x(6)-x(7)));
    results.publishedCoefficientError=max(norm(cols-fromPaper,inf),abs(ref.H(7,5)-paperC5));
    assert(results.publishedCoefficientError<1e-11);

    [alock,locked]=LiuDualBoom.locked(yf,vf,u0(1:4),p);
    af=ref.M\([u0(1:4);0]-ref.C*vf(1:5)-ref.G);
    [afull,out]=LiuDualBoom.forward(yf,vf,locked.effort,p);
    results.fixedAccelerationError=norm(alock(1:5)-af,inf);
    results.holdingForceError=norm(afull-alock,inf);
    results.closureAccelerationError=norm(out.constraintAcceleration,inf);
    assert(results.fixedAccelerationError<1e-7 && results.holdingForceError<1e-9);
    assert(results.closureAccelerationError<1e-10);

    % Bản biến thiên thật: hai l và hai tốc độ l khác nhau.
    yv=yf+[0;0;0;0;0;.018;-.012];
    vv=vf+[0;0;0;0;0;.041;-.027];
    var=LiuDualBoom.assemble(yv,vv,p);
    fh=2e-6;
    plus=LiuDualBoom.assemble(yv+fh*vv,vv,p);
    minus=LiuDualBoom.assemble(yv-fh*vv,vv,p);
    results.variableHdotError=norm(var.Hdot-(plus.H-minus.H)/(2*fh),inf);
    Mdot=(plus.M-minus.M)/(2*fh);
    K=Mdot-2*var.C;
    results.skewSymmetryError=norm(K+K.',inf);
    assert(results.variableHdotError<1e-7 && results.skewSymmetryError<1e-7);
    [~,flag]=chol(var.M); assert(flag==0);
    results.winchCoupling=norm(var.M(1:5,6:7),inf);
    assert(results.winchCoupling>1e-3);
    [av,var]=LiuDualBoom.forward(yv,vv,u0,p);
    Ep=LiuDualBoom.assemble(yv+fh*vv,vv+fh*av,p);
    Em=LiuDualBoom.assemble(yv-fh*vv,vv-fh*av,p);
    results.powerError=abs((Ep.energy-Em.energy)/(2*fh)-var.inputPower);
    assert(results.powerError<1e-7);
    assert(norm(var.constraintAcceleration,inf)<1e-10);
    % Kiểm tra ý nghĩa của lực tời: lực dây chiếu trong mặt phẳng treo
    % phải thỏa Newton; moment vuông góc mặt phẳng bằng 0 vì Eq.(13)
    % không có quán tính quay tải riêng. Không ép cân bằng theo pháp tuyến
    % mặt phẳng: mô hình paper ràng buộc chuyển động theo phương đó.
    f1=var.tension(1)*(var.k.A1-var.k.B1)/yv(6);
    f2=var.tension(2)*(var.k.A2-var.k.B2)/yv(7);
    e=[sin(var.x(8));cos(var.x(8));0]; ez=[0;0;1];
    pdd=var.k.JP*var.xdd+var.k.JPdot*var.v;
    results.inPlaneForceErrorN=norm([e ez].'*(f1+f2-p.payloadMass*(pdd+p.g*ez)),inf);
    moment=cross(var.k.B1-var.k.P,f1)+cross(var.k.B2-var.k.P,f2);
    results.inPlaneMomentErrorNm=abs(cross(e,ez).'*moment);
    assert(results.inPlaneForceErrorN<1e-9 && results.inPlaneMomentErrorNm<1e-9);

    % So sánh hai quỹ đạo thuận, không chỉ hai ma trận tại một điểm.
    t=(0:.01:.45).';
    torque=@(t)u0(1:4)+[.010;-.008;.004;-.003]*sin(pi*t/.45);
    base=ode45(@(tt,z)fixedRhs(tt,z,torque,p),t,[y0(1:5);zeros(5,1)], ...
        odeset('AbsTol',1e-11,'RelTol',1e-10));
    lock=ode45(@(tt,z)lockedRhs(tt,z,torque,p),t,[y0(1:5);zeros(5,1)], ...
        odeset('AbsTol',1e-11,'RelTol',1e-10));
    b=deval(base,t); j=deval(lock,t);
    results.fixedTrajectoryError=max(abs(b-j),[],'all');
    assert(results.fixedTrajectoryError<1e-7);
    results.allPassed=true;
    disp(results);
end

function dz=fixedRhs(t,z,torque,p)
    ref=liu_fixed_reference(z(1:5),z(6:10),p);
    dz=[z(6:10);ref.M\([torque(t);0]-ref.C*z(6:10)-ref.G)];
end

function dz=lockedRhs(t,z,torque,p)
    a=LiuDualBoom.locked([z(1:5);p.ell;p.ell],[z(6:10);0;0],torque(t),p);
    dz=[z(6:10);a(1:5)];
end
