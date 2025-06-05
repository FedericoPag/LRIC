clear
clc

z = tf('z');

%% Data
N = 100;

load('data_exam_2A.mat');
r = input_data';
yt = output_data';
d_eta = 0.1;

M = 0.005*z/(z^2-1.895*z+0.9);

s = lsim(minreal(M/(1-M)),r);

%% Constraints
c = 1;
n = 2;

for k=n+1:N
    support = zeros(3*n+3,2*n+N+1);
    support(2:2*n+2,1:2*n+1) = eye(2*n+1);
    support(2*n+3:3*n+3,n+1:2*n+1) = eye(n+1);
    support(2*n+3:3*n+3,n+1+k:2*n+1+k) = flip(eye(n+1));

    ineqPolySys{c}.typeCone = -1;
    ineqPolySys{c}.noTerms = 3*n+3;
    ineqPolySys{c}.degree = 2;
    ineqPolySys{c}.dimVar = 2*n+N+1;
    ineqPolySys{c}.supports = support;
    ineqPolySys{c}.coef = [s(k:-1:k-n); -yt(k:-1:k-n); ones(n+1,1)];
    c = c+1;
end

ubd = [1e10*ones(2*n+1,1); d_eta*ones(N,1)];
lbd = -ubd;
param.POPsolver = 'active-set';
param.relaxOrder = 1;

theta = zeros(2*n+1,2);
for ii=1:5
    support = zeros(1,2*n+N+1);
    support(ii) = 1;

    objPoly.typeCone = 1;
    objPoly.noTerms = 1;
    objPoly.degree = 1;
    objPoly.dimVar = 2*n+N+1;
    objPoly.supports = support;
    
    objPoly.coef = 1;
    [param,SDPobjValue,POP,cpuTime,SDPsolverInfo,SDPinfo] = sparsePOP(objPoly,ineqPolySys,lbd,ubd,param);
    theta(ii,1) = POP.objValueL;

    objPoly.coef = -1;
    [param,SDPobjValue,POP,cpuTime,SDPsolverInfo,SDPinfo] = sparsePOP(objPoly,ineqPolySys,lbd,ubd,param);
    theta(ii,2) = -POP.objValueL;
end

theta
%%
th_c = mean(theta');
KN = th_c(n+1)*z^n;
KD = z^2;
for ii=1:n
    KN = KN+th_c(n+1+ii)*z^(n-ii);
    KD = KD+th_c(ii)*z^(n-ii);
end

% K = minreal(zpk((th_c(3)*z^2+th_c(4)*z+th_c(5))/(z^2+th_c(1)*z+th_c(2))))
K = minreal(zpk(KN/KD))
