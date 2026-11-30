function model1cases
% scheme from Zhu2005, Haumann 2003 and Greife 2023;
% values for koij from Haumann 2003
% with water 
% reference parameter set
% kox=50;
% variant with many cases for initial distribution
 I_in=3000; I_in=I_in*1e-6;

 % connectivity p= 0.25 0.5 0.75; % empirical parameter (0,1)

 c_light=3e8;
 h=6.62e-34;
 k=1.38e-23;
 lambda_p=680;
 lambda_Chl=673;
 T=298;
 coeff_light=(1+exp(-h*c_light*(lambda_Chl^(-1)-lambda_p^(-1))/(k*T)))/70;
  
 % rescale units to microsec
 k2=2e9; k2=k2*1e-6;
 k3=800; k3=k3*1e-6;
 kAB1=2500; kAB1=kAB1*1e-6;
 kAB2=3300; kAB2=kAB2*1e-6;
 kad=1e8; kad=kad*1e-6;
 kaf=3e7; kaf=kaf*1e-6;
 kUA=1e10; kUA=kUA*1e-6;
 
 kBA1=175; kBA1=kBA1*1e-6;
 kBA2=250; kBA2=kBA2*1e-6;
 k_c= 1e9; k_c=k_c*1e-6;
 km1c=9e8; km1c=km1c*1e-6;
 k1c=4e9; k1c=k1c*1e-6;
 Ke=1e6;
 ko01=2e4; ko01=ko01*1e-6;
 km1o=3e8; km1o=km1o*1e-6;
 
 ko12=9.9e3; ko12=ko12*1e-6;
 ko23=3.6e3; ko23=ko23*1e-6;
 ko34=3.5e3; ko34=ko34*1e-6;

 ko40=770; ko40=ko40*1e-6;
 
 k1o=2.5e10; k1o=k1o*1e-6;
 kox=50; kox=kox*1e-6; % range is (50,500)
 k_q=3e6; k_q=k_q*1e-6;
 kr3=80; kr3=kr3*1e-6; % range is (80,800)
 kAU=1e10; kAU=kAU*1e-6;
 kdUc= 1e8; kdUc=kdUc*1e-6;
 kuf=3e7; kuf=kuf*1e-6;
 kdUo=0;
 kz=5e6; kz=kz*1e-6;
 
 PQT=6;
 
 
 n=1;
  
 x=0; % assume all PSII reaction centres are QB-reducing
  
 P680PheoT=1; % total amount
 QAQB_tot=1;
 
%  create initial distributions for OEC
n_tot=5;
[C{1:n_tot}] = ndgrid(0:n_tot);
C = cell2mat(cellfun(@(x)(reshape(x,[],1)),C,'UniformOutput',false));
A=C(sum(C,2) == n_tot,:)/n_tot;

% initial values

I_a=220*I_in/((290+200*n)*(1+x));
I_c=70*I_in/((290+200*n)*(1+x));

Qh0=3;
M=[-kaf-kad-kAU*(1-x)/(1+x)-(PQT-Qh0)*k_q, kUA;
   kAU*(1-x)/(1+x), -kUA-kuf-(PQT-Qh0)*k_q-(QAQB_tot*P680PheoT)*coeff_light*k1o/QAQB_tot ];

xa=M^-1*[I_a;I_c];
xa=-xa;
x0=[0,0,0,0,0,0,0,0.0,0,0,0,0,0,0,0,0,0,0,0,Qh0]';

x0(1:2)=xa;

% Michaelis menten in the denominator for kz(W)

k_L=1.0;

tend0=5e5;
options=odeset('RelTol',1e-10,'MaxStep',5);

%

for ii = 1:size(A,1)
for p =[0.25,0.5,0.75]
% choose selected


    x0(6:10)=A(ii,:);
% vary limiting factor

 L=1e3;
[tpts1,sol1] = ode15s(@rhs,[0 tend0],x0,options);
out=[tpts1,sol1];
namefile="curves"+ii+"W"+L+"_p"+p+".txt";
writematrix(out,namefile,'Delimiter',' ');

 L=5e2;
[tpts2,sol2] = ode15s(@rhs,[0 tend0],x0,options);
out=[tpts2,sol2];
namefile="curves"+ii+"W"+L+"_p"+p+".txt";
writematrix(out,namefile,'Delimiter',' ');

 L=2e2;
[tpts3,sol3] = ode15s(@rhs,[0 tend0],x0,options);
out=[tpts3,sol3];
namefile="curves"+ii+"W"+L+"_p"+p+".txt";
writematrix(out,namefile,'Delimiter',' ');

 L=1e2;
[tpts4,sol4] = ode15s(@rhs,[0 tend0],x0,options);
out=[tpts4,sol4];
namefile="curves"+ii+"W"+L+"_p"+p+".txt";
writematrix(out,namefile,'Delimiter',' ');

 L=50;
[tpts5,sol5] = ode15s(@rhs,[0 tend0],x0,options);
out=[tpts5,sol5];
namefile="curves"+ii+"W"+L+"_p"+p+".txt";
writematrix(out,namefile,'Delimiter',' ');

 L=0;
[tpts6,sol6] = ode15s(@rhs,[0 tend0],x0,options);
out=[tpts6,sol6];
namefile="curves"+ii+"W"+L+"_p"+p+".txt";
writematrix(out,namefile,'Delimiter',' ');


Ap_sol1=sol1(:,1);
U_sol1=sol1(:,2);

Ap_sol2=sol2(:,1);
U_sol2=sol2(:,2);

Ap_sol3=sol3(:,1);
U_sol3=sol3(:,2);

Ap_sol4=sol4(:,1);
U_sol4=sol4(:,2);

Ap_sol5=sol5(:,1);
U_sol5=sol5(:,2);

Ap_sol6=sol6(:,1);
U_sol6=sol6(:,2);

% total fluorescence (rescale back)
TF1= kaf*Ap_sol1+kuf*U_sol1; TF1=TF1*1e6;
TF2= kaf*Ap_sol2+kuf*U_sol2; TF2=TF2*1e6;
TF3= kaf*Ap_sol3+kuf*U_sol3; TF3=TF3*1e6;
TF4= kaf*Ap_sol4+kuf*U_sol4; TF4=TF4*1e6;
TF5= kaf*Ap_sol5+kuf*U_sol5; TF5=TF5*1e6;
TF6= kaf*Ap_sol6+kuf*U_sol6; TF6 =TF6*1e6;

vars = {'$A_p$', '$U$', '$P_{680}^+Pheo^-$', '$P_{680}^+Pheo$', '$P_{680}Pheo^-$', ...
        '$S_1$', '$S_2$', '$S_3$', '$S_4$', '$S_0$', ...
         '$S_{1/p}$', '$S_{2/p}$', '$S_{4/p}$', '$S_{0/p}$',...
       '$Q_A^-Q_B$', '$Q_AQ_B^-$', '$Q_A^-Q_B^-$', '$Q_AQ_B^{2-}$', '$Q_A^-Q_B^{2-}$',...
        '$PQH_2$'};
% 
figure(1)

semilogx(tpts1,TF1,'r')
hold on

semilogx(tpts2,TF2,'b')
semilogx(tpts3,TF3,'c')
semilogx(tpts4,TF4,'m')
semilogx(tpts5,TF5,'y')
semilogx(tpts6,TF6,'k','LineStyle','--')
hold off
xlim([1e-1 tend0])
ylabel('TF')
xlabel('$t (\mu s)$','interpreter','latex')

   exportgraphics(gcf, ['fig1_comb_',num2str(ii),'.png'], 'Resolution', 300);
 

figure(2)
for k = (1:20)
subplot(4,5,k)

semilogx(tpts1,sol1(:,k),'r');
hold on

semilogx(tpts2,sol2(:,k),'b');
semilogx(tpts3,sol3(:,k),'c');
semilogx(tpts4,sol4(:,k),'m');
semilogx(tpts5,sol5(:,k),'y');
semilogx(tpts6,sol6(:,k),'k','LineStyle','--');
hold off
ylabel(vars(k),'interpreter','latex')
xlabel('$t (\mu s)$','interpreter','latex')
xlim([1e-1 tend0]) 
end 

 exportgraphics(gcf, ['fig2_comb_',num2str(ii),'.png'], 'Resolution', 300);
 

end


end

 
function deriv=rhs(t,w)
  
  % input the phase variables
  Ap=w(1);
  U =w(2);
  P680_pPheo_m =w(3);
  P680_pPheo = w(4);
  P680Pheo_m=w(5);
  S1=w(6);
  S2=w(7);
  S3=w(8);
  S4=w(9);
  S0=w(10);
  S1p=w(11);
  S2p=w(12);
  S3p=w(13);
  S0p=w(14);
  
%   QAQB=w(15);
  QA_mQB=w(15);
  QAQB_m=w(16);
  QA_mQB_m=w(17);
  QAQB_2m=w(18);
  QA_mQB_2m=w(19);
  
  PQH2=w(20);
  
  I_a=220*I_in/((290+200*n)*(1+x));
  I_c=70*I_in/((290+200*n)*(1+x));
  
  
  v_Af=Ap*kaf;
  v_Ad=Ap*kad;
  v_AU=Ap*kAU*(1-x)/(1+x);
  v_UA=U*kUA;
  v_Uf=U*kuf;
  
  QA=(QAQB_tot-QA_mQB-QAQB_m-QA_mQB_m-QAQB_2m-QA_mQB_2m)+QAQB_m+QAQB_2m;
  QA_m=QA_mQB+QA_mQB_m+QA_mQB_2m;
  
  q= QA/(QA+QA_m);
  
  v_Ud=U*(1-q)*kdUc+U*q*kdUo;
  
  P680Pheo= P680PheoT-(P680_pPheo+P680Pheo_m+P680_pPheo_m);
  
  P680_xPheo=U*P680Pheo*coeff_light;
  
  v_1=q*P680_xPheo*k1o+P680_xPheo*(1-q)*(1-p)*k1c+P680_xPheo*(1-q)*p*k1o;
  v_m1=q*P680_pPheo_m*km1o+(1-q)*P680_pPheo_m*km1c;
  
  coeff1=P680_pPheo_m/P680PheoT;
  coeff2=P680_pPheo/P680PheoT;
  
  vs1_s2=S1p*ko12;
  vs2_s3=S2p*ko23;
  vs3_s4=S3p*ko34;
  vs4_s0=S4*ko40;
  vs0_s1=S0p*ko01;
  
  kzL=kz/(k_L+L);
  
  v0z_1=S0*kzL*coeff1;  
  v1z_1=S1*kzL*coeff1;
  v2z_1=S2*kzL*coeff1;
  v3z_1=S3*kz*coeff1;

  v0z_2=S0*kzL*coeff2;
  v1z_2=S1*kzL*coeff2;
  v2z_2=S2*kzL*coeff2;
  v3z_2=S3*kz*coeff2;

  vz_1=v1z_1+v2z_1+v3z_1+v0z_1;
  
  vz_2=v1z_2+v2z_2+v3z_2+v0z_2;
  
  v1z=v1z_1+v1z_2;
  
  v2z=v2z_1+v2z_2;
  
  v3z=v3z_1+v3z_2;
  
  v0z=v0z_1+v0z_2;  
  
  vAB1=QA_mQB*kAB1;
  vBA1=QAQB_m*kBA1;
  
  vAB2=QA_mQB_m*kAB2;
  vBA2=QAQB_2m*kBA2;
  
  PQ=PQT-PQH2;
  v_3=QAQB_2m*k3*PQ/PQT;
  
  v_r3=(QAQB_tot-QA_mQB-QAQB_m-QA_mQB_m-QAQB_2m-QA_mQB_2m)*kr3*PQH2/PQT;
  
  v_3n= QA_mQB_2m*k3*PQ/PQT;
  
  v_r3n=QA_mQB*kr3*PQH2/PQT;
  
  v_pqox=PQH2*kox;
  
  v2_1=P680_pPheo_m*k2*q;
  
  v2_2=P680Pheo_m*k2*q;
  
  a=(QAQB_tot-QA_mQB-QAQB_m-QA_mQB_m-QAQB_2m-QA_mQB_2m)/((QAQB_tot-QA_mQB-QAQB_m-QA_mQB_m-QAQB_2m-QA_mQB_2m)+QAQB_m+QAQB_2m);
  b=QAQB_m/((QAQB_tot-QA_mQB-QAQB_m-QA_mQB_m-QAQB_2m-QA_mQB_2m)+QAQB_m+QAQB_2m);
  c=QAQB_2m/((QAQB_tot-QA_mQB-QAQB_m-QA_mQB_m-QAQB_2m-QA_mQB_2m)+QAQB_m+QAQB_2m);
  
  v2_00_1=v2_1*a;
  v2_01_1=v2_1*b;
  v2_02_1=v2_1*c;
  
  v2_00_2=v2_2*a;
  v2_01_2=v2_2*b;
  v2_02_2=v2_2*c;
  
  CE1= P680_pPheo/P680PheoT;

    v_r2_00_1=CE1*QA_mQB*k2/Ke;
    v_r2_01_1=CE1*QA_mQB_m*k2/Ke;
    v_r2_02_1=CE1*QA_mQB_2m*k2/Ke;
	v_r2_1=v_r2_00_1+v_r2_01_1+v_r2_02_1;
	
    CE2= P680Pheo/P680PheoT;
    v_r2_00_2=CE2*QA_mQB*k2/Ke;
    v_r2_01_2=CE2*QA_mQB_m*k2/Ke;

    v_r2_02_2=CE2*QA_mQB_2m*k2/Ke;
	v_r2_2=v_r2_00_2+v_r2_01_2+v_r2_02_2;
	
	v_P680qU=U*(P680_pPheo+P680_pPheo_m)*k_c;
	v_P680qA=Ap*(P680_pPheo+P680_pPheo_m)*k_c;
	
	v_PQqU=U*PQ*k_q;
	v_PQqA=Ap*PQ*k_q;
	
	dAp=I_a-v_Af-v_Ad -v_AU +v_UA -v_P680qA -v_PQqA;
    
    dU = I_c+v_AU-v_UA-v_Uf-v_Ud -v_P680qU-v_1+v_m1-v_PQqU;
    
    dP680_pPheo_m = v_1-v_m1-vz_1-v2_1+v_r2_1;
    
    dP680_pPheo = v2_1-v_r2_1-vz_2;
    
    dP680_Pheo_m =vz_1-v2_2+v_r2_2;
    
    dS1= vs0_s1-v1z;
    dS2= vs1_s2-v2z;
    dS3 = vs2_s3-v3z;
    dS4 = vs3_s4-vs4_s0;
    dS0= vs4_s0-v0z;
    
    
    dS1p= v1z-vs1_s2;
    dS2p= v2z-vs2_s3;
    dS3p= v3z-vs3_s4;
    dS0p= v0z-vs0_s1;
    
%     dQAQB=v_3-v_r3-v2_00_1-v2_00_2+v_r2_00_1+v_r2_00_2;
    dQA_mQB=v2_00_1+v2_00_2-v_r2_00_1-v_r2_00_2-vAB1+vBA1+v_3n -v_r3n;
    dQAQB_m=vAB1-vBA1-v2_01_1-v2_01_2+v_r2_01_1+v_r2_01_2;
    
    dQA_mQB_m=vBA2-vAB2+v2_01_1+v2_01_2-v_r2_01_1-v_r2_01_2;
    dQAQB_2m=vAB2-vBA2-v_3+v_r3-v2_02_1-v2_02_2+v_r2_02_1+v_r2_02_2;
    dQA_mQB_2m =v_r3n-v_3n+v2_02_1+v2_02_2-v_r2_02_1-v_r2_02_2;
    dPQH2 = v_3+v_3n -v_r3-v_r3n-v_pqox;
    
    deriv= [dAp,dU,dP680_pPheo_m, dP680_pPheo,dP680_Pheo_m,dS1,dS2,...
        dS3,dS4,dS0,dS1p,dS2p,dS3p,dS0p,dQA_mQB,dQAQB_m,...
        dQA_mQB_m,dQAQB_2m,dQA_mQB_2m,dPQH2]';
    
end

end
