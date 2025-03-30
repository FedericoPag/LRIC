%Lab4: SM-ID of LTI systems with EIV noise structure (practice lab)
clear
close all
clc

exp_u_bound
%estimation of the bounds on noise samples
Delta_eps = max(abs(data(:,1)));
Delta_eta = max(abs(data(:,2)));

exp_u_ident
u_tilde = data(:,1);
y_tilde = data(:,2);
NumSamp = length(y_tilde);

exp_u_valid 

u_valid = data(:,3);
y_true = data(:,2);

n=2;            %order of the system
npar=2*n+1;     %number of parameters

for k=(n+1):NumSamp
    %build the support matrix
    support=zeros(12, npar+2*NumSamp); 
    %All reguarding theta
    cont=3;
    for jj=1:npar
        support(cont,jj)=1;              
        support(cont+1,jj)=1;       %next row, same columns
        cont=cont+2;
    end
    %All reguarding eta (diagonal)
    support(2,npar+k)=1;    
    support(4,npar+(k-1))=1;    
    support(6,npar+(k-2))=1;   
    %All reguarding eps (diagonal)
    support(8,npar+NumSamp+k)=1; 
    support(10,npar+NumSamp+(k-1))=1;  
    support(12,npar+NumSamp+(k-2))=1;
    %---------------------------------------
    ineqPolySys{k-n}.typeCone=-1; 
    ineqPolySys{k-n}.dimVar=npar+2*NumSamp; 
    ineqPolySys{k-n}.noTerms=12; 
    ineqPolySys{k-n}.degree=2; 
    ineqPolySys{k-n}.supports=support;     
    ineqPolySys{k-n}.coef=[y_tilde(k);-1;y_tilde(k-1);-1;y_tilde(k-2);-1;
        -u_tilde(k);1;-u_tilde(k-1);1;-u_tilde(k-2);1]; 
end

objPoly.typeCone=1; 
objPoly.dimVar=npar+2*NumSamp;
objPoly.noTerms=1; 
objPoly.degree=1; 

ubd=[1e10*ones(1,npar) Delta_eta*ones(1,NumSamp) Delta_eps*ones(1,NumSamp)]';
lbd=-ubd;
param.relaxOrder=1; 
param.POPsolver='active-set';

theta = zeros(npar,2);              %We put together the results

for pp=1:npar               
    %objective function
    obj_supp=zeros(1,npar+2*NumSamp); obj_supp(pp)=1;
    objPoly.supports=obj_supp; 
    
    %call sparsePOP for min
    objPoly.coef=1;
    [param,SDPobjValue,POP,cpuTime,SDPsolverInfo,SDPinfo] = sparsePOP(objPoly,ineqPolySys,lbd,ubd,param);
    theta(pp,1)=POP.objValueL;
       
    %call sparsePOP for max
    objPoly.coef=-1;
    [param,SDPobjValue,POP,cpuTime,SDPsolverInfo,SDPinfo] = sparsePOP(objPoly,ineqPolySys,lbd,ubd,param);
    theta(pp,2)=-POP.objValueL;
end


%central estimates computation
theta_c = zeros(npar,1); 

for kk=1:npar
    theta_c(kk)= mean(theta(kk,:));
end

Nn=theta_c(3:5)'; Dn=[1 theta_c(1:2)'];

tsamp=1/200;                            
Gpn = minreal(zpk(tf(Nn,Dn,tsamp))); 


Gpv = d2d(Gpn,1/90,'zoh');
t = linspace(0,1.0898,98);
y_eff = lsim(Gpv, u_valid);

figure
plot(t,y_eff); 
hold on, grid on
plot(t, y_true); 

legend('effective','true')
