function checks = check_mcg_expanded()
% Compare the scalar equations printed in liu-mcg-expanded.tex against assemble.
root = fileparts(mfilename('fullpath'));
out = fullfile(root,'output');
p = LiuDualBoom.parameters();
q0 = [pi/4;pi/4;0;0;0;p.ell;p.ell];
qs = [q0, q0+[.08;-.03;.06;-.05;.13;.018;-.012]];
vs = [zeros(7,1), [.12;-.17;.22;-.08;.14;.041;-.027]];
trajectory = readmatrix(fullfile(out,'variable_trajectory.csv'));
samples = round(linspace(2,size(trajectory,1),7));
qs = [qs,trajectory(samples,2:8).'];
vs = [vs,trajectory(samples,9:15).'];
errors = zeros(size(qs,2),5);
for k = 1:size(qs,2)
    model = LiuDualBoom.assemble(qs(:,k),vs(:,k),p);
    [M,C,G,W,Wdot] = expanded(model,p);
    referenceW = model.k.JP*model.H;
    referenceWdot = model.k.JPdot*model.H+model.k.JP*model.Hdot;
    errors(k,:) = [norm(M-model.M,inf),norm(C-model.C,inf),norm(G-model.G,inf), ...
                   norm(W-referenceW,inf),norm(Wdot-referenceWdot,inf)];
end
assert(max(errors,[],'all') < 1e-12,'Scalar coefficient expansion disagrees with assemble');
checks = array2table([(1:size(errors,1)).',errors], ...
    'VariableNames',{'sample','M_error','C_error','G_error','W_error','Wdot_error'});
writetable(checks,fullfile(out,'expansion_checks.csv'));
fprintf('MCG expansion verified at %d states\n',size(errors,1));
fprintf('Max infinity norm error M=%.3g C=%.3g G=%.3g\n',max(errors(:,1:3),[],1));
end

function [M,C,G,W,Wdot] = expanded(model,p)
x = model.x;
xd = model.v;
s = sin(x);
c = cos(x);
f = model.H(6,:);
dependentC = model.H(7,:);
h = model.H(8,:);
fd = model.Hdot(6,:);
dependentCd = model.Hdot(7,:);
hd = model.Hdot(8,:);

kL = p.L/2;
direct = zeros(3,7);
directDot = zeros(3,7);
for i = 1:2
    j = 2+i;
    signX = 3-2*i;
    direct(:,i) = kL*[-signX*s(i)*c(j); -s(i)*s(j); c(i)];
    direct(:,j) = kL*[-signX*c(i)*s(j); c(i)*c(j); 0];
    directDot(:,i) = kL*[-signX*(c(i)*c(j)*xd(i)-s(i)*s(j)*xd(j)); ...
        -c(i)*s(j)*xd(i)-s(i)*c(j)*xd(j); -s(i)*xd(i)];
    directDot(:,j) = kL*[-signX*(-s(i)*s(j)*xd(i)+c(i)*c(j)*xd(j)); ...
        -s(i)*c(j)*xd(i)-c(i)*s(j)*xd(j); 0];
end

l1 = x(9); l2 = x(10);
ld1 = xd(9); ld2 = xd(10);
Rh = (l1*s(5)+l2*s(6))/2-p.d*c(7);
RhDot = (ld1*s(5)+l1*c(5)*xd(5)+ld2*s(6)+l2*c(6)*xd(6))/2+p.d*s(7)*xd(7);
af = l2*c(6)/2; ac = p.d*s(7);
bf = l2*s(6)/2; bc = -p.d*c(7);
afDot = (ld2*c(6)-l2*s(6)*xd(6))/2; acDot = p.d*c(7)*xd(7);
bfDot = (ld2*s(6)+l2*c(6)*xd(6))/2; bcDot = p.d*s(7)*xd(7);
u = [zeros(1,4), l1*c(5)/2, s(5)/2, s(6)/2];
v = [zeros(1,4), l1*s(5)/2, -c(5)/2, -c(6)/2];
ud = [zeros(1,4), (ld1*c(5)-l1*s(5)*xd(5))/2, c(5)*xd(5)/2, c(6)*xd(6)/2];
vd = [zeros(1,4), (ld1*s(5)+l1*c(5)*xd(5))/2, s(5)*xd(5)/2, s(6)*xd(6)/2];
E = af*f+ac*dependentC+u;
N = bf*f+bc*dependentC+v;
Ed = afDot*f+af*fd+acDot*dependentC+ac*dependentCd+ud;
Nd = bfDot*f+bf*fd+bcDot*dependentC+bc*dependentCd+vd;

X = direct(1,:)+E*s(8)+Rh*h*c(8);
Y = direct(2,:)+E*c(8)-Rh*h*s(8);
Z = direct(3,:)+N;
Xd = directDot(1,:)+Ed*s(8)+E*c(8)*xd(8)+ ...
     (RhDot*h+Rh*hd)*c(8)-Rh*h*s(8)*xd(8);
Yd = directDot(2,:)+Ed*c(8)-E*s(8)*xd(8)- ...
     (RhDot*h+Rh*hd)*s(8)-Rh*h*c(8)*xd(8);
Zd = directDot(3,:)+Nd;
W = [X;Y;Z];
Wdot = [Xd;Yd;Zd];

J = p.boomMass*p.L^2/3;
M = diag([J,J,J,J,0,p.drumMass(:).']);
C = zeros(7);
for i=1:7
    for j=1:7
        M(i,j) = M(i,j)+p.payloadMass*(X(i)*X(j)+Y(i)*Y(j)+Z(i)*Z(j));
        C(i,j) = p.payloadMass*(X(i)*Xd(j)+Y(i)*Yd(j)+Z(i)*Zd(j));
    end
end
G = p.payloadMass*p.g*(bf*f+bc*dependentC+v).';
G(1:2) = G(1:2)+(p.payloadMass+p.boomMass)*p.g*p.L*c(1:2)/2;
end
