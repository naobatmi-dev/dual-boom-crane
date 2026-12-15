function run_liu_matrix()
% Xuất trực tiếp ma trận mô hình 7 tọa độ, rồi kiểm tra giới hạn Liu.
root = fileparts(mfilename('fullpath'));
out = fullfile(root,'output');
if ~isfolder(out), mkdir(out); end
results = verify_liu_winch();
p = LiuDualBoom.parameters();
q = [pi/4+.08;pi/4-.03;.06;-.05;.13;p.ell+.018;p.ell-.012];
qd = [.12;-.17;.22;-.08;.14;.041;-.027];
model = LiuDualBoom.assemble(q,qd,p);
J = p.boomMass*p.L^2/3;
W = model.k.JP*model.H;
Wd = model.k.JPdot*model.H+model.k.JP*model.Hdot;
M_compact = diag([J,J,J,J,0,p.drumMass(:).'])+p.payloadMass*(W.'*W);
C_compact = p.payloadMass*(W.'*Wd);
G_compact = p.payloadMass*p.g*W(3,:).'+ ...
    [p.boomMass*p.g*p.L*cos(q(1:2))/2;zeros(5,1)];
results.compactMerror = norm(model.M-M_compact,inf);
results.compactCerror = norm(model.C-C_compact,inf);
results.compactGerror = norm(model.G-G_compact,inf);
assert(max([results.compactMerror,results.compactCerror,results.compactGerror]) < 1e-12);

% Tải treo, cả hai tời chạy độc lập với lực giữ và xung lực quy đổi khác nhau.
q0 = [pi/4;pi/4;0;0;0;p.ell;p.ell];
equilibrium = LiuDualBoom.assemble(q0,zeros(7,1),p);
u0 = equilibrium.G([1:4,6:7]);
[acc,sample] = LiuDualBoom.forward(q,qd,u0,p);
assert(sample.taut);
names = ["theta1","theta2","phi1","phi2","alpha1","l1","l2"];
write_matrix(out,'M_7x7',model.M,names,names);
write_matrix(out,'C_7x7',model.C,names,names);
write_matrix(out,'G_7x1',model.G,names,"G");
write_matrix(out,'H_10x7',model.H,["theta1","theta2","phi1","phi2","alpha1","alpha2","alpha3","chi","l1","l2"],names);
writetable(table(names.',q,qd,acc,'VariableNames',["coordinate","q","qd","qdd"]),fullfile(out,'state_example.csv'));
writetable(table(["l1";"l2"],sample.effort(5:6),sample.tension, ...
    'VariableNames',["cable","winch_effort_N","tension_N"]),fullfile(out,'tension_example.csv'));
writetable(struct2table(p,'AsArray',true),fullfile(out,'parameters.csv'));

duration = .65;
amplitude = [.008;-.005;.006;-.004;-.028;.021];
input = @(t)u0+amplitude*sin(pi*t/duration);
sampleStep = .005;
initial = [q0;zeros(7,1)];
t = (0:sampleStep:duration).';
writelines(jsonencode(struct('parameters',p,'initial',initial,'hold',u0, ...
    'amplitude',amplitude,'duration',duration,'sampling',sampleStep)), ...
    fullfile(out,'winch_comparison_input.json'));
[~,X] = ode45(@(t,y)rhs(t,y,input,p),t,initial, ...
    odeset('RelTol',1e-10,'AbsTol',1e-12,'MaxStep',sampleStep));
data = zeros(numel(t),50);
for k=1:numel(t)
    [a,m] = LiuDualBoom.forward(X(k,1:7).',X(k,8:14).',input(t(k)),p);
    assert(m.taut);
    pVelocity = m.k.JP*m.v;
    pAcceleration = m.k.JP*m.xdd+m.k.JPdot*m.v;
    data(k,:) = [t(k),X(k,:),a.',m.effort.',m.tension.',m.k.P.', ...
        norm(m.k.F,inf),norm(m.constraintAcceleration,inf), ...
        pVelocity.',pAcceleration.',m.x(6:8).',m.v(6:8).',m.xdd(6:8).'];
end
header=["t",names,"v_"+names,"a_"+names, ...
    "u_theta1","u_theta2","u_phi1","u_phi2","u_l1","u_l2", ...
    "T1","T2","px","py","pz","closure_m","closure_acc_m_s2", ...
    "v_px","v_py","v_pz","a_px","a_py","a_pz","alpha2","alpha3","chi", ...
    "v_alpha2","v_alpha3","v_chi","a_alpha2","a_alpha3","a_chi"];
writetable(array2table(data,'VariableNames',header),fullfile(out,'variable_trajectory.csv'));
results.minTrajectoryTensionN = min(data(:,29:30),[],'all');
results.maxTrajectoryClosureM = max(data(:,34));
results.maxTrajectoryAccelerationClosure = max(data(:,35));
writetable(struct2table(results,'AsArray',true),fullfile(out,'checks.csv'));
disp(results)
check_mcg_expanded();
end

function dy = rhs(t,y,input,p)
a=LiuDualBoom.forward(y(1:7),y(8:14),input(t),p);
dy=[y(8:14);a];
end

function write_matrix(out,name,data,rows,columns)
writetable(array2table(data,'RowNames',rows,'VariableNames',columns), ...
    fullfile(out,name+".csv"),'WriteRowNames',true);
end
