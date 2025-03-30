clear
close all
clc

z = tf('z');

%% Parameters
N = 50;
load('data_exam_1A.mat');
u = Input;
yt = Output;

deta = 1;
%%
c = 1;
for k=3:N
    support = zeros(8,4+N);
    support(2:5,1:4) = eye(4);
    support(7:8,1:2) = eye(2);
    support(6:8,4+k-2:4+k) = flip(eye(3));

    ineqPolySys{c}.typeCone = -1;
    ineqPolySys{c}.noTerms = 8;
    ineqPolySys{c}.degree = 2;
    ineqPolySys{c}.dimVar = 4+N;
    ineqPolySys{c}.supports = support;
    ineqPolySys{c}.coef = [yt(k:-1:k-2); -u(k-1); -u(k-2); -ones(3,1)];
    c = c+1;
end

ubd = [1e10*ones(4,1); deta*ones(N,1)];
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
th = mean(theta');
G = minreal(zpk((th(3)*z+th(4))/(z^2+th(1)*z+th(2))))