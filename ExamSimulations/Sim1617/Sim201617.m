%% Simulation 2016/17
clear
close all
clc

z = tf('z');

%% Params
u = unifrnd(0,1,100,1);
yt = unifrand(0,1,100,1);
deta = 0.05;

N = 100;

%% 

c = 1;

for k=3:N
    support = zeros(8,4+N);
    support(2:5,1:4) = eye(4);
    support(7:8,1:2) = eye(2);
    support(6:8,4+k-2:4+k) = flip(eye(3));
    coef = [yt(k) yt(k-1) yt(k-2) -u(k-1) -u(k-2) -1 -1 -1]';

    ineqPolySys{c}.typeCone = -1;
    ineqPolySys{c}.noTerms = 8;
    ineqPolySys{c}.degree = 2;
    ineqPolySys{c}.dimVar = 4+N;
    ineqPolySys{c}.supports = support;
    ineqPolySys{c}.coef = coef;
    c = c+1;
end

ubd = [1e10*ones(4,1); deta*ones(N,1)];
lbd = -ubd;
param.POPsolver = 'active-set';
param.relaxOrder = 1;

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
    theta(ii,1) = POP.xVectL;

    objPoly.coef = -1;
    [param,SDPobjValue,POP,cpuTime,SDPsolverInfo,SDPinfo] = sparsePOP(objPoly,ineqPolySys,lbd,ubd,param);
    theta(ii,2) = POP.xVectL;
end

theta

%%
th_c = zeros(4,1);
for jj=1:4
    th_c(jj) = mean(theta(jj,:));
end

th_c