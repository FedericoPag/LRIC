clear
close all
clc

z = tf('z');

%%
N = 50;
load('data_exam_1A.mat');

u = input_data';
yt = output_data';
deta = 1;

%%
c = 1;

for k=3:N
    supports = zeros(9,5+N);
    supports(2:6,1:5) = eye(5);
    supports(8:9,1:2) = eye(2);
    supports(7:9,5+k-2:5+k) = flip(eye(3));

    ineqPolySys{c}.typeCone = -1;
    ineqPolySys{c}.noTerms = 9;
    ineqPolySys{c}.dimVar = 5+N;
    ineqPolySys{c}.degree = 2;
    ineqPolySys{c}.supports = supports;
    ineqPolySys{c}.coef = [yt(k:-1:k-2);-u(k:-1:k-2);-ones(3,1)];
    c = c+1;
end

ubd = [1e10*ones(5,1); deta*ones(N,1)];
lbd = -ubd;
param.POPsolver = 'active-set';
param.relaxOrder = 1;

theta = zeros(5,2);
for ii=1:5
    support = zeros(1,5+N);
    support(ii) = 1;

    objPoly.typeCone = 1;
    objPoly.noTerms = 1;
    objPoly.dimVar = 5+N;
    objPoly.degree = 1;
    objPoly.supports = support;
    
    objPoly.coef = 1;
    [param,SDPobjValue,POP,cpuTime,SDPsolverInfo,SDPinfo] = sparsePOP(objPoly,ineqPolySys,lbd,ubd,param);
    theta(ii,1) = POP.objValueL;

    objPoly.coef = -1;
    [param,SDPobjValue,POP,cpuTime,SDPsolverInfo,SDPinfo] = sparsePOP(objPoly,ineqPolySys,lbd,ubd,param);
    theta(ii,2) = -POP.objValueL;
end

%%
theta
th = mean(theta');

G = minreal(zpk((th(3)*z^2+th(4)*z+th(5))/(z^2+th(1)*z+th(2))))