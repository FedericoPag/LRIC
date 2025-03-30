clear
close all
clc

z = tf('z');

%%
N = 30;
load('data_exam_2A.mat');

ut = Input;
yt = Output;

delta = 0.05;

%%
c = 1;
for k=2:N
    support = zeros(8,2*N+3);
    support(2:4,1:3) = eye(3);
    support(6:8,1:3) = eye(3);
    support(5:6,3+k-1:3+k) = flip(eye(2));
    support(7:8,3+N+k-1:3+N+k) = flip(eye(2));

    ineqPolySys{c}.typeCone = -1;
    ineqPolySys{c}.noTerms = 8;
    ineqPolySys{c}.degree = 2;
    ineqPolySys{c}.dimVar = 3+2*N;
    ineqPolySys{c}.supports = support;
    ineqPolySys{c}.coef = [yt(k) yt(k-1) -ut(k) -ut(k-1) -1 -1 1 1]';
    c = c+1;
end

support = zeros(2,3+2*N);
support(:,2:3) = 2*eye(2);
ineqPolySys{c}.typeCone = 1;
ineqPolySys{c}.noTerms = 2;
ineqPolySys{c}.degree = 2;
ineqPolySys{c}.dimVar = 3+2*N;
ineqPolySys{c}.supports = support;
ineqPolySys{c}.coef = [1;-1];
c = c+1;

support = zeros(2,3+2*N);
support(2,1) = 2;
ineqPolySys{c}.typeCone = 1;
ineqPolySys{c}.noTerms = 2;
ineqPolySys{c}.degree = 2;
ineqPolySys{c}.dimVar = 3+2*N;
ineqPolySys{c}.supports = support;
ineqPolySys{c}.coef = [1;-1];
c = c+1;

support = zeros(4,3+2*N);
support(1:3,1:3) = eye(3);
ineqPolySys{c}.typeCone = 1;
ineqPolySys{c}.noTerms = 4;
ineqPolySys{c}.degree = 1;
ineqPolySys{c}.dimVar = 3+2*N;
ineqPolySys{c}.supports = support;
ineqPolySys{c}.coef = [7;-1;-1;7];
c = c+1;

support = zeros(4,3+2*N);
support(1:3,1:3) = eye(3);
ineqPolySys{c}.typeCone = 1;
ineqPolySys{c}.noTerms = 4;
ineqPolySys{c}.degree = 1;
ineqPolySys{c}.dimVar = 3+2*N;
ineqPolySys{c}.supports = support;
ineqPolySys{c}.coef = [-3;1;1;-3];
c = c+1;

ubd = [1e10*ones(3,1);delta*ones(2*N,1)];
lbd = -ubd;
param.relaxOrder = 1;
param.POPsolver = 'active-set';

theta = zeros(3,2);
for ii=1:3
    support = zeros(1,3+2*N);
    support(ii) = 1;

    objPoly.typeCone = 1;
    objPoly.noTerms = 1;
    objPoly.degree = 1;
    objPoly.dimVar = 3+2*N;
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
G = minreal(zpk((th(2)*z+th(3))/(z+th(1))))
