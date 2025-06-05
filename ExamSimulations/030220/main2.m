clear
close all
clc

z = tf('z');

%%
N = 100;
load("data_exam_2A.mat");

M = 0.005*z/(z^2-1.895*z+0.9);

r = input_data';
yt = output_data';
s = lsim(minreal(M/(1-M)),r);

deta = 0.1;
%%
n = 2;
c = 1; 
for k=n+1:N
    support = zeros(3*n+3,2*n+N+1);
    support(2:2*n+2,1:2*n+1) = eye(2*n+1);
    support(2*n+3:3+n*3,n+1:2*n+1) = eye(n+1);
    support(2*n+3:3+n*3,n+k+1:2*n+k+1) = flip(eye(n+1));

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
th = mean(theta');
K = minreal(zpk((th(3)*z^2+th(4)*z+th(5))/(z^2+th(1)*z+th(2))));
