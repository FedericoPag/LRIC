clear
clc

z = tf('z');

%% Data
load("data_exam_2A_hammer.mat");

N = 20;
u = Input;
yt = Output;

d_eta = 0.02;
g = 0.25;

%% Constraints
c = 1;

for k=2:N
    support = zeros(8,4+N);
    support(2,1) = 1;
    support(3:4,2) = ones(2,1);
    support(4,4) = 1;
    support(5:6,3) = ones(2,1);
    support(6,4) = 1;
    support(8,1) = 1;
    support(7:8,4+k-1:4+k) = flip(eye(2));

    ineqPolySys{c}.typeCone = -1;
    ineqPolySys{c}.noTerms = 8;
    ineqPolySys{c}.degree = 2;
    ineqPolySys{c}.dimVar = 4+N;
    ineqPolySys{c}.supports = support;
    ineqPolySys{c}.coef = [yt(k:-1:k-1);-g*u(k);-u(k)^3;-g*u(k-1);-u(k-1)^3; -ones(2,1)];

    c = c+1;
end

ubd = [1; 1e10*ones(3,1); d_eta*ones(N,1)]; 
lbd = -ubd;
param.POPsolver = 'active-set';
param.relaxOrder = 1;

theta = zeros(4,2);

for i=1:4
    support = zeros(1,4+N);
    support(i) = 1;

    objPoly.typeCone = 1;
    objPoly.noTerms = 1;
    objPoly.dimVar = 4+N;
    objPoly.degree = 1;
    objPoly.supports = support;

    objPoly.coef = 1;
    [param,SDPobjValue,POP,cpuTime,SDPsolverInfo,SDPinfo] = sparsePOP(objPoly,ineqPolySys,lbd,ubd,param);
    theta(i,1) = POP.objValueL;
    
    objPoly.coef = -1;
    [param,SDPobjValue,POP,cpuTime,SDPsolverInfo,SDPinfo] = sparsePOP(objPoly,ineqPolySys,lbd,ubd,param);
    theta(i,2) = -POP.objValueL;
end

theta

%% Results
th = mean(theta');

G = minreal(zpk((th(2)*z+th(3))/(z+th(1))))

