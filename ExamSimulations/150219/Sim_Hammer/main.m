clear
close all
clc

%% Parameters
load("data_exam_2A_hammer.mat")
u = Input;
yt = Output;

deta = 0.02;
g1 = 0.25;
N = 20;
%%
c = 1;

for k=2:N
    support = zeros(8,4+N);
    support(2:3,1:2) = eye(2);
    support(4:5,2:3) = eye(2);
    support(6,3) = 1;
    support(8,1) = 1;
    support(4,4) = 1;
    support(6,4) = 1;
    support(7:8,4+k-1:4+k) = flip(eye(2));
    coef = [yt(k) yt(k-1) -g1*u(k) -u(k)^3 -g1*u(k-1) -u(k-1)^3 -1 -1]';

    ineqPolySys{c}.typeCone  = -1;
    ineqPolySys{c}.noTerms = 8;
    ineqPolySys{c}.degree = 2;
    ineqPolySys{c}.dimVar = 4+N;
    ineqPolySys{c}.supports = support;
    ineqPolySys{c}.coef = coef;
    c = c+1;
end

ubd = [1; 1e10*ones(3,1); deta*ones(N,1)];
lbd = -ubd;
param.relaxOrder = 1;
param.POPsolver = 'active-set';

theta = zeros(4,2);

for ii=1:4
    support = zeros(1,4+N);
    support(ii) = 1;

    objPoly.typeCone = 1;
    objPoly.noTerms = 1;
    objPoly.degree = 1;
    objPoly.dimVar = 4+N;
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
z = tf('z');
Gn = (th_c(2)*z+th_c(3))/(z+th_c(1));