% 
% Here we make the assumption that the parmeters of the denominators
% are the same

clear 
close all
clc 

%matrix transfer function for the TISO system

%bounds on noise
noise_bounds_1000samples 
u1=data(:,2); 
u2=data(:,3);
y=data(:,1);
u=[u1,u2];
D_eps1=max(abs(u1));
D_eps2=max(abs(u2));
D_eta=max(abs(y));

%input sequences
estimation_1000
Nsamp=30; 
slice=linspace(1,1000,Nsamp);
u1_tilde=data(floor(slice),2); 
u2_tilde=data(floor(slice),3);
u_tilde=[u1_tilde, u2_tilde]; 

%output sequence
y_tilde=data(floor(slice),1);

N=Nsamp;

npar=9; 
n=2; 

%% Costruzione di ineqPolySys
c=1; 
% -z1-z2+yt+De>=0
for k=1:N
    support=zeros(3,npar+4*N); 
    support(1,npar+k)=1; 
    support(2,npar+N+k)=1;

    ineqPolySys{c}.typeCone=1; 
    ineqPolySys{c}.noTerms=3;
    ineqPolySys{c}.dimVar=npar+4*N; 
    ineqPolySys{c}.degree=1; 
    ineqPolySys{c}.supports=support; 
    ineqPolySys{c}.coef=[-1; -1;  y_tilde(k)+D_eta];
    c=c+1; 
end

% z1+z2-yt+De>=0
for k=1:N
    support=zeros(3,npar+4*N); 
    support(1,npar+k)=1; 
    support(2,npar+N+k)=1; 

    ineqPolySys{c}.typeCone=1; 
    ineqPolySys{c}.noTerms=3; 
    ineqPolySys{c}.dimVar=npar+4*N;
    ineqPolySys{c}.degree=1;
    ineqPolySys{c}.supports=support; 
    ineqPolySys{c}.coef=[1;1;-y_tilde(k)+D_eta];
    c=c+1; 
end

%%

% first input
for k=(n+1):N
    support=zeros(7,npar+4*N); 
    %parameters
    support(2,1)=1;     support(3,2)=1;     support(4,3)=1; 
    support(5,4)=1;     
    support(6,3)=1; support(7,4)=1;
    
    %partial outputs
    support(1,npar+k)=1;        
    support(2,npar+(k-1))=1;
    support(3,npar+(k-2))=1;    
    
    %error eps1
    support(6,npar+2*N+(k-1))=1; 
    support(7,npar+2*N+(k-2))=1; 
    
    ineqPolySys{c}.typeCone=-1; 
    ineqPolySys{c}.noTerms=7; 
    ineqPolySys{c}.degree=2;
    ineqPolySys{c}.dimVar=npar+4*N; 
    ineqPolySys{c}.supports=support;
    ineqPolySys{c}.coef=[1;1;1; -u1_tilde(k-1);...
        -u1_tilde(k-2); 1;1];
    c=c+1; 
end

% first input
for k=(n+1):N
    support=zeros(9,npar+4*N); 
    %parameters
    support(2,5)=1;     support(3,6)=1;     support(4,7)=1; 
    support(5,8)=1;     support(6,9)=1;
    support(7,6)=1;
    support(8,7)=1; support(9,8)=1;
    
    %partial outputs
    support(1,npar+N+k)=1;        
    support(2,npar+N+(k-1))=1;
    support(3,npar+N+(k-2))=1;    
    
    %error eps1
    support(7,npar+3*N+(k))=1; 
    support(8,npar+3*N+(k-1))=1; 
    support(9,npar+3*N+(k-2))=1;
    
    ineqPolySys{c}.typeCone=-1; 
    ineqPolySys{c}.noTerms=9; 
    ineqPolySys{c}.degree=2;
    ineqPolySys{c}.dimVar=npar+4*N; 
    ineqPolySys{c}.supports=support;
    ineqPolySys{c}.coef=[1;1;1;-u2_tilde(k);-u2_tilde(k-1);-u2_tilde(k-2);...
        1;1;1];
    c=c+1; 
end

%% objective function
objPoly.typeCone=1; 
objPoly.noTerms=1; 
objPoly.dimVar=npar+4*N; 
objPoly.degree=1; 

ubd=[1e10*ones(1,npar+2*N), D_eps1*ones(1,N), D_eps2*ones(1,N)]';    
lbd=-ubd; 
param.relaxOrder=1;
param.POPsolver='active-set'; 

theta_est=zeros(npar,2); 
for p=1:npar
    %theta underline
    support=zeros(1,npar+4*N);
    support(p)=1; 
    objPoly.supports=support; 
    objPoly.coef=1; 
    [param,SDPobjValue,POP,cpuTime,SDPsolverInfo,SDPinfo] = ...
      sparsePOP(objPoly,ineqPolySys,lbd,ubd,param);
    theta_est(p,1)=POP.objValueL; 
    
    %theta overline
    objPoly.coef=-1; 
    [param,SDPobjValue,POP,cpuTime,SDPsolverInfo,SDPinfo] = ...
      sparsePOP(objPoly,ineqPolySys,lbd,ubd,param);
    theta_est(p,2)=-POP.objValueL; 

    disp(["paramter", p, theta_est(p,:)]);
end

theta_c=mean(theta_est')';

%validation of the obtained models
Ts=1/1000;
N1=theta_c(3:4)';
D1=[1 theta_c(1:2)'];
G1=tf(N1,D1,Ts);

N2=theta_c(6:9)'; 
D2=[1 theta_c(5:8)'];
G2=tf(N2,D2,Ts); 

G = [G1,G2];
validation_1000_square1Hz
u1=data(floor(slice),4);
u2=data(floor(slice),5);

u=[u1;u2]; 

figure("Name","validation"); 
t=linspace(0,1000,N);
y_est=G*u;
plot(t,y_est); 
hold on
plot(t,data(floor(slice),1));









