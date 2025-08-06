%% Lifetime vs fbound 
clear all; close all;
N=20;
A= zeros(N); %transition matrix
A1= zeros(N+1); %transition matrix for the initial condition 
B= zeros(N+1,1);
k_on = 0.08; 
k_cat = 0.25;
nucl_r=3;
b_vec=[0.0002:0.0002:0.001,0.001:0.001:0.01,0.01:0.01:1,1:10:100,100:100:1000];


Res=[];P=[];
f_b=[];
for l_indx = 1:length(b_vec) 
    b=b_vec(l_indx);
    k_off = k_on /b;
    for j=2:(N-1)
        A1(j,j+1) = k_on*(j);
        A1(j,j-1) = k_off*(N-j+2);
        A1(j,j) = -k_on*(j-1) -k_off*(N-j+1) - k_cat;
    end
    A1(1,2) = 1*k_on;
    A1(N,N-1) = (2)*k_off;
    A1(1,1)= - A1(2,1) - k_cat; 
    A1(N,N) = -A1(N-1,N)- k_off*1 - k_cat;
    A1(N+1,:)=1; %the last equation: the sum of prob is 1
    p0=b;
    for j = 1:N
       A1(j,N+1)=nucl_r*nchoosek(N,j-1)*(1/(p0+1))^(j-1)*(p0/(p0+1))^(N-j+1);
    end
    B(N+1)=1;
    sol=linsolve(A1,B);

    x=20:(-1):0;
    f_b(l_indx)=x*sol/20;

    v=zeros(N,1); %vector of initial condition
    v=sol(1:20); 


    for j=2:(N-1)
        A(j,j+1) = k_on*(j);
        A(j,j-1) = k_off*(N-j+2);
        A(j,j) = -k_on*(j-1) -k_off*(N-j+1) - k_cat;
    end
    A(1,2) = 1*k_on;
    A(N,N-1) = (2)*k_off;
    A(1,1)= - A(2,1) - k_cat; 
    A(N,N) = -A(N-1,N)- k_off*1 - k_cat;
    eigs=min(abs(eig(A)));
    
    tmax= 10/eigs;
    dt=tmax/10000;
    t_vec=0:dt:tmax;
    for t_indx=1:length(t_vec)
        t=t_vec(t_indx);
        Res(l_indx,t_indx)=sum(expm(A*t)*v);
    end
    P(l_indx,:)=(-Res(l_indx,2:end)+Res(l_indx,1:(end-1)))/dt;
    t_vec_=t_vec(2:end);
    mean_time(l_indx)=dt*sum(P(l_indx,:).*t_vec_)/sum(v);
end

mean_approx = 1./(k_cat + N*k_on./((1+b_vec).^N-1));


f_b_exp=[0.361808468177634	0.285108621211004,	0.219430594597804,	0.174595238095238,	0.114046869545947]; %June_8
life_time_exp=[4.02932994885570,	4.14699286102933,	4.13760971452952,	3.48337158639449,	2.62646870046903];
  
plot([0,f_b], [0,mean_time],[0,f_b],[0,mean_approx],f_b_exp,life_time_exp,'ko');

str1="k_{on}="+k_on+ ",k_{cat}="+k_cat + ",k_{nucl}=" +nucl_r;
text(0.15,1,texlabel(str1),'FontSize',16,'FontName','Times');
legend('numerics','analytical','Experiments','FontSize',16,'FontName','Times');
xlabel('Fraction bound($f_{bound}$)','Interpreter','latex','FontSize',20,'FontName','Times');
ylabel('KMT life time(min)','Interpreter','latex','FontSize',20,'FontName','Times');
title('KMT life time as a function of $f_{bound}$','Interpreter','latex','FontSize',20,'Fontweight','Normal','FontName','Times');
axis([0 0.5 0 6])
