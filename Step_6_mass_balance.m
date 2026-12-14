%% Average values for the wetland


%% Example 1

dr=-28; % delta13C of respired carbon

Dox=25;% Fractionation factor oxidation
Dch4=-30;% Fractionation factor for methane production
dm=-27; % delta13C of organix matter going to methane production
do=dm+Dch4;%delta13C of methane to be oxidized

FTi=3;% Total Flux
Fr=FTi*0.4; % Respiratory flux
Fmc=FTi*0.6; % methanogenic CO2 flux
Fo=Fmc*0.8;% Oxidation 
FT=Fr+Fmc+Fo;

dT=Fr/FT*dr+Fmc/FT*(dm-Dch4)+Fo/FT*(do-Dox);
disp(['delta13C would be equal to ',num2str(dT)])

% No CH4 oxidation
FT=Fr+Fmc;
dT=Fr/FT*dr+Fmc/FT*(dm-Dch4);
disp(['Without CH_4 oxidation delta13C would be equal to ',num2str(dT)])

% No CH4 production or oxidation
FT=Fr;
dT=Fr/FT*dr;
disp(['Without any CH_4 delta13C would be equal to ',num2str(dT)])


%% Calculating the percentage of oxidation (alpha), Fr, Fo, and Fmc

dr=-27; % delta13C of respired carbon
FCH4=0.3; % umol m-2 s-1
FCO2=2; % umol m-2 s-1
Dch4=-30;% Fractionation factor for methane production
dm=-27; % delta13C of organix matter going to methane production
do=dm+Dch4;%delta13C of methane to be oxidized

b=dr;
c=dm-Dch4;
d=do-Dox;
e=FCO2;
f=FCH4;
a=0.8; % alpha

dT=Fr/FT*dr+Fmc/FT*(dm-Dch4)+Fo/FT*(do-Dox);
disp(['delta13C would be equal to ',num2str(dT)])

[x,y,z,resnorm]=constrain(a,b,c,d,e,f,1);
disp(['With optimization delta13C would be equal to ',num2str(z)])

% Sensitivity Analysis

pctStep   = 0.1;   % 10%% perturbation for finite differences
[T_raw,T_el,outPlus,outMinus,sens]=sensitvity0(a,b,c,d,e,f,pctStep);

paramName = {'b','c','d'};

fprintf('\nRaw sensitivities d(output)/d(param):\n');
disp(T_raw);

fprintf('\nElasticities (%% change in output per %% change in param):\n');
disp(T_el);
%%
% ---- Tornado chart for resnorm (fit quality) ----
figure('Name','Tornado - resnorm sensitivity');
barh(categorical(paramName), sens(4,:));
xlabel('d(resnorm)/d(param)');
title('Local sensitivity of residual norm to b, c, d');
grid on;

% ---- Tornado chart for Intercept ----
figure('Name','Tornado - interc sensitivity');
barh(categorical(paramName), sens(3,:));
xlabel('d(interc)/d(param)');
title('Local sensitivity of intercept to b, c, d');
grid on;

% ---- Tornado chart for Methane oxidation (z) ----
figure('Name','Tornado - z sensitivity');
barh(categorical(paramName), sens(2,:));
xlabel('d(z)/d(param)');
title('Local sensitivity of z to b, c, d');
grid on;


%% Solving for each half_hourly

load("filtered_and_daily_SW","data2")


%% Solving with constant intercept


% G=nan(length(A),21);
% 
%     b=dr;
%     c=dm-Dch4;
%     d=do-Dox;
% 
%  data1.elast=[];
% for i=1:length(A)
% 
%     a=data1.wciso(i);
%     e=data1.wc(i);
%     f=data1.wm(i)/1000;
%     DN=data1.ze(i)<90;
% 
% 
%     if ~isnan(sum([a b c d e f])) && e>0.5 && DN==0 && a<0 && f>0
%     disp(i)
%     [x,y,z,alpha,resnorm,~]=constrain(a,b,c,d,e,f,0);
%     G(i,1)=x;
%     G(i,2)=y;
%     G(i,3)=z;
%     G(i,4)=alpha;
%     G(i,21)=resnorm;
% 
%     pctStep   = 0.1;   % 5%% perturbation for finite differences
%     [~,T_el,outPlus,outMinus,~]=sensitvity(a,b,c,d,e,f,pctStep);
%     G(i,5:9)=outPlus;
%     G(i,10:14)=outMinus;
%     G(i,15:17)=table2array(T_el(4,:));% residuals normalized for b c and d
%     G(i,18:20)=table2array(T_el(3,:)); % Elasticity of the alpha parameter
%     end
% 
% end
% 
% %% Plot the values
% 
% % filter
% 
% G(G(:,1)<=0.101,:)=nan;
% G(G(:,2)<=0.101,:)=nan;
% G(G(:,3)<=0.101,:)=nan;
% G(G(:,4)<=0.01,:)=nan;
% G(G(:,4)>=0.99,:)=nan;
% G(G(:,21)==0,:)=nan;
% 
% data1.X=G(:,1);
%     data1.X_up=G(:,5);
%     data1.X_down=G(:,10);
% data1.Y=G(:,2);
%     data1.Y_up=G(:,6);
%     data1.Y_down=G(:,11);
% data1.Z=G(:,3);
%     data1.Z_up=G(:,7);
%     data1.Z_down=G(:,12);
% data1.ALPHA=G(:,4);
%     data1.ALPHA_up=G(:,8);
%     data1.ALPHA_down=G(:,13);
% data1.resnorm=G(:,21);
%     data1.res_up=G(:,9);
%     data1.res_down=G(:,14);    
% 
% data1.b_res=G(:,15);
% data1.c_res=G(:,16);
% data1.d_res=G(:,17);
% 
% data1.alpha_elas_to_b=G(:,18);
% data1.alpha_elas_to_c=G(:,19);
% data1.alpha_elas_to_d=G(:,20);
% 
% figure('position',[100,100,900,600])
% 
% subplot(1,4,1)
% histogram(data1.X);
% title('Respiration')
% xlabel('umol m-2 s-1')
% 
% subplot(1,4,2)
% histogram(data1.Y);
% title('CO2 from methane')
% xlabel('umol m-2 s-1')
% 
% subplot(1,4,3)
% histogram(data1.Z);
% title('Methane oxidation')
% xlabel('umol m-2 s-1')
% 
% subplot(1,4,4)
% histogram(data1.ALPHA);
% title('Oxidation ratio')
% xlabel('moles oxidized/moles produced')
% 
% %% Residuals
% 
% figure('position',[100,100,900,600])
% 
% subplot(1,4,1)
% histogram(data1.b_res);
% title('b residual')
% xlabel('')
% 
% subplot(1,4,2)
% histogram(data1.c_res);
% title('c residual')
% xlabel('')
% 
% subplot(1,4,3)
% histogram(data1.d_res);
% title('d residual')
% xlabel('')
% 
% subplot(1,4,4)
% histogram(data1.resnorm);
% title('Normalized residual')
% xlabel('')
% 
% % figure;plot(data1.plottime,Z)
% 
% 
% %% Means
% 
% mean(data1.ALPHA,"omitmissing")
% std(data1.ALPHA,"omitmissing")
% 
% mean(data1.X,"omitmissing")
% std(data1.X,"omitmissing")
% 
% mean(data1.Y,"omitmissing")
% std(data1.Y,"omitmissing")
% 
% mean(data1.Z,"omitmissing")
% std(data1.Z,"omitmissing")
% 
% mean(data1.alpha_elas_to_b,"omitmissing")
% mean(data1.alpha_elas_to_c,"omitmissing")
% mean(data1.alpha_elas_to_d,"omitmissing")
% 
% figure;
% plot(data1.TA,data1.ALPHA,'.')

%% Checking GPP/Re partiioning


GPP_Reich=data2.gpp_Reichstein;
GPP_Reich(GPP_Reich>0)=0;
ER_Reich=data2.er_Reichstein;


GPP_ANN=data2.gpp_ANNnight;
GPP_ANN(GPP_ANN>0)=0;
ER_ANN=data2.er_ANNnight;

figure;
plot(data2.plottime,ER_Reich);
hold on
plot(data2.plottime,ER_ANN);



%% Partitioning with isotopes
Dc=18;
source=data2.interc2';
source=-25
GPP_iso=(-100-(source.*data2.wc))./((data2.d13C-Dc)./(1+Dc)-source);

figure;
plot(data2.plottime,GPP_Reich);
hold on
plot(data2.plottime,GPP_iso);
legend('Reichstein','Isotopes')

%% Solving with variable intercept (partitioning daytime)

A=data2.wciso;
G=nan(length(A),21);

    c=dm-Dch4;
    d=do-Dox;

 data1.elast=[];
for i=1:length(A)

    a=data2.wciso(i);
    b=data2.interc2(i);
    e=data2.wc(i);
    f=data2.wm(i)/1000;
    DN=data2.ze(i)<90;


    if ~isnan(sum([a b c d e f])) && e>0.5 && DN==0 && a<0 && f>0
    disp(i)
    [x,y,z,alpha,resnorm,~]=constrain(a,b,c,d,e,f,0);
    G(i,1)=x;
    G(i,2)=y;
    G(i,3)=z;
    G(i,4)=alpha;
    G(i,21)=resnorm;
    
    pctStep   = 0.1;   % 5%% perturbation for finite differences
    [~,T_el,outPlus,outMinus,~]=sensitvity(a,b,c,d,e,f,pctStep);
    G(i,5:9)=outPlus;
    G(i,10:14)=outMinus;
    G(i,15:17)=table2array(T_el(4,:));% residuals normalized for b c and d
    G(i,18:20)=table2array(T_el(3,:)); % Elasticity of the alpha parameter
    end

end

%%

% filter

G(G(:,1)<=0.101,:)=nan;
G(G(:,2)<=0.101,:)=nan;
G(G(:,3)<=0.101,:)=nan;
G(G(:,4)<=0.01,:)=nan;
G(G(:,4)>=0.99,:)=nan;
G(G(:,21)==0,:)=nan;

data1.X=G(:,1);
    data1.X_up=G(:,5);
    data1.X_down=G(:,10);
data1.Y=G(:,2);
    data1.Y_up=G(:,6);
    data1.Y_down=G(:,11);
data1.Z=G(:,3);
    data1.Z_up=G(:,7);
    data1.Z_down=G(:,12);
data1.ALPHA=G(:,4);
    data1.ALPHA_up=G(:,8);
    data1.ALPHA_down=G(:,13);
data1.resnorm=G(:,21);
    data1.res_up=G(:,9);
    data1.res_down=G(:,14);    

data1.b_res=G(:,15);
data1.c_res=G(:,16);
data1.d_res=G(:,17);

data1.alpha_elas_to_b=G(:,18);
data1.alpha_elas_to_c=G(:,19);
data1.alpha_elas_to_d=G(:,20);


figure('position',[100,100,900,600])

subplot(1,4,1)
histogram(data1.X);
title('Respiration')
xlabel('umol m-2 s-1')

subplot(1,4,2)
histogram(data1.Y);
title('CO2 from methane')
xlabel('umol m-2 s-1')

subplot(1,4,3)
histogram(data1.Z);
title('Methane oxidation')
xlabel('umol m-2 s-1')

subplot(1,4,4)
histogram(data1.ALPHA);
title('Oxidation ratio')
xlabel('moles oxidized/moles produced')

%% Plots of water level

filt=data1.year>=2018;
figure;
plot(data1.WT(filt),data1.ALPHA(filt),'.')

figure;
plot(data1.plottime,data1.Z)

figure;
plot(data1.WT(filt),data1.Z(filt),'.')