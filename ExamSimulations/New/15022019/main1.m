clear
clc

z = tf('z');

%% Data
load("data_exam_2A_hammer.mat")
N = 20;
u = Input;
yt = Output;

%% Constraints
c = 1;
for k=2:N
    support = zeros(6,5+2*N);
    support(2:4,1:3) = eye(3);
    support(6,1) = 1;
    support(5:6,5+k-1:5+k) = flip(eye(2));

    ineqPolySys{c}.typeCone = -1;
    ineqPolySys{c}.noTerms = 6;
    ineqPolySys{c}.degree = 2;
    ineqPolySys{c}.dimVar = 5+2*N;
    ineqPolySys{c}.supports = support;
    ineqPolySys{c}.coef = [yt(k:-1:k-1); -ones(4,1)];
    c = c+1;
end

for k=1:N
    support = zeros(3,5+2*N);
    support(1,5+N+k) = 1;
    support(2:3,4:5) = eye(2);

    ineqPolySys{c}.typeCone = -1;
    ineqPolySys{c}.noTerms = 3;
    ineqPolySys{c}.degree = 1;
    ineqPolySys{c}.dimVar = 5+2*N;
    ineqPolySys{c}.supports = support;
    ineqPolySys{c}.coef = [1; -u(k); -u(k)^3];
    c = c+1;
end

support = zeros(4,5+2*N);
support(2:4,1:3) = eye(3);
ineqPolySys{c}.typeCone = -1;
ineqPolySys{c}.noTerms = 4;
ineqPolySys{c}.degree = 1;
ineqPolySys{c}.dimVar = 5+2*N;
ineqPolySys{c}.supports = support;
ineqPolySys{c}.coef = [1; 1; -1; -1];
c = c+1;

ubd = [1e10*ones(5,1); 0.02*ones(N,1); 1e10*ones(N,1)];
lbd = -ubd;
param.POPsolver = 'active-set';
param.relaxOrder = 2;

theta = zeros(5,2);
for i=1:5
    support = zeros(1,5+2*N);
    support(i) = 1;

    objPoly.typeCone = 1;
    objPoly.noTerms = 1;
    objPoly.degree = 1;
    objPoly.dimVar = 5+2*N;
    objPoly.supports = support;

    objPoly.coef = 1;
    [param,SDPobjValue,POP,cpuTime,SDPsolverInfo,SDPinfo] = sparsePOP(objPoly,ineqPolySys,lbd,ubd,param);
    theta(i,1) = POP.objValueL;

    objPoly.coef = -1;
    [param,SDPobjValue,POP,cpuTime,SDPsolverInfo,SDPinfo] = sparsePOP(objPoly,ineqPolySys,lbd,ubd,param);
    theta(i,2) = -POP.objValueL;
end

theta

%%

th = mean(theta');








