clear
close all
clc

%% Parameters
s = tf('s');
z = tf('z');
Ts = 1/200;
N = 100;

G = 4500/(s^2+16*s+4500);
Gd = c2d(G,Ts,'zoh');

M = (51.54*s+861.8)/(s^2+56.97*s+861.8);
Md = c2d(M,Ts,'zoh');

% input
r = unifrnd(-1,2,N,1);

% output
y = lsim(Gd,r);
d_eta = 0.01;
eta = unifrnd(-d_eta,d_eta);
yt = y+eta;

S = lsim(Md/(1-Md),r);

c = 1;
n0 = 7;

%% Compute PUIs
theta = zeros(n0,2); 

for k=4:N
    support = zeros(12,N+n0);
    support(2:4,1:3) = eye(3);
    support(5:6,4) = ones(2,1);
    support(6,n0+k) = 1;
    support(7:8,5) = ones(2,1);
    support(8,n0+k-1) = 1;
    support(9:10,6) = ones(2,1);
    support(10,n0+k-2) = 1;
    support(11:12,7) = ones(2,1);
    support(12,n0+k-3) = 1;

    coef = [S(k) S(k-1) S(k-2) S(k-3) -yt(k) 1 -yt(k-1) 1 -yt(k-2) 1 -yt(k-3) 1]';

    ineqPolySys{c}.typeCone = -1;
    ineqPolySys{c}.noTerms = 12;
    ineqPolySys{c}.dimVar = N+n0;
    ineqPolySys{c}.degree = 2;
    ineqPolySys{c}.supports = support;
    ineqPolySys{c}.coef = coef;
    c = c+1;
end

param.relaxOrder = 1;
param.POPsolver = 'active-set';
ubd = [1e10*ones(1,n0) d_eta*ones(1,N)]';
lbd = -ubd;

for ii = 1:n0
    support = zeros(1,n0+N);
    support(ii) = 1;

    objPoly.typeCone = 1;
    objPoly.noTerms = 1;
    objPoly.dimVar = N+n0;
    objPoly.degree = 1;
    objPoly.supports = support;

    objPoly.coef = 1;
    [param,SDPobjValue,POP,cpuTime,SDPsolverInfo,SDPinfo] = sparsePOP(objPoly,ineqPolySys,lbd,ubd,param);
    theta(ii,1) = POP.objValueL;

    objPoly.coef = -1;
    [param,SDPobjValue,POP,cpuTime,SDPsolverInfo,SDPinfo] = sparsePOP(objPoly,ineqPolySys,lbd,ubd,param);
    theta(ii,2) = -POP.objValueL;
end

%% Central estimate
th_c = zeros(n0,1);
for ii=1:n0
    th_c(ii) = mean(theta(ii,:));
end

Kc = (th_c(4)*z^3+th_c(5)*z^2+th_c(6)*z+th_c(7))/(z^3+th_c(1)*z^2+th_c(2)*z+th_c(3));

