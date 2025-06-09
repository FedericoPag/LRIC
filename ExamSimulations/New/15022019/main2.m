clear
clc

z = tf('z');

%% Data
load("data_exam_2A.mat")

N = 100;
r = Input;
yt = Output;
deta = 0.1;

M = (0.7009*z-0.5005)/(z^2-1.123*z+0.3234);

s = lsim(minreal(M/(1-M)),r);

%%
c = 1;
n = 2;

for k=n+1:N
    support = zeros(3*n+3,2*n+N+1);
    support(2:2*n+2,1:2*n+1) = eye(2*n+1);
    support(2*n+3:3*n+3,n+1+k:2*n+1+k) = flip(eye(n+1));
    support(2*n+3:3*n+3,n+1:2*n+1) = eye(n+1);

    ineqPolySys{c}.typeCone = -1;
    ineqPolySys{c}.noTerms = 3*n+3;
    ineqPolySys{c}.degree = 2;
    ineqPolySys{c}.dimVar = 2*n+N+1;
    ineqPolySys{c}.supports = support;
    ineqPolySys{c}.coef = [s(k:-1:k-n); -yt(k:-1:k-n); ones(n+1,1)];
    c = c+1;
end

ubd = [1e10*ones(2*n+1,1); deta*ones(N,1)];
lbd = -ubd;
param.POPsolver = 'active-set';
param.relaxOrder = 1;

theta = zeros(2*n+1,2);

for i=1:2*n+1
    support = zeros(1,2*n+N+1);
    support(i) = 1;

    objPoly.typeCone = 1;
    objPoly.noTerms = 1;
    objPoly.degree = 1;
    objPoly.dimVar = 2*n+N+1;
    objPoly.supports = support;

    objPoly.coef = 1;
    [param,SDPobjValue,POP,cpuTime,SDPsolverInfo,SDPinfo] = ...
      sparsePOP(objPoly,ineqPolySys,lbd,ubd,param);
    theta(i,1) = POP.objValueL;

    objPoly.coef = -1;
    [param,SDPobjValue,POP,cpuTime,SDPsolverInfo,SDPinfo] = ...
      sparsePOP(objPoly,ineqPolySys,lbd,ubd,param);
    theta(i,2) = -POP.objValueL;
end

theta

%%
th = mean(theta');

KN = th(n+1)*z^n;
KD = z^n;

for i=1:n
    KN = KN + th(n+1+i)*z^(n-i);
    KD = KD + th(i)*z^(n-i);
end

K = minreal(zpk(KN/KD))



