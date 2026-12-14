%% Code to filter and evaluate the isotope data from Sherman Wetland
% Dec 17, 2024
% By Camilo Rey-Sanchez

clear

load('SW_iso_RAC_EC1HZ_compiled_Denoised_Aligned3.mat')
Metfilename='D:\Sherman_Wetland\Met\SWMet_2021245';    
load(Metfilename);

[mix,dix,rix]=intersect(data.Mdate,Metdata.Mdate_met);

plottime=datetime(datevec(data.Mdate));

data.WT=nan(length(data.Mdate),1);
data.WT(dix)=Metdata.WT(rix);

data.Cond=nan(length(data.Mdate),1);
data.Cond(dix)=Metdata.Cond(rix);

data.PAR=nan(length(data.Mdate),1);
data.PAR(dix)=Metdata.PAR_in(rix);

data.DO=nan(length(data.Mdate),1);
data.DO(dix)=Metdata.MD_DO(rix);
data.DOT=nan(length(data.Mdate),1);
data.DOT(dix)=Metdata.MD_temp(rix);
D1=datetime(2020,7,1);
D2=datetime(2020,10,29);
data.DOT(plottime>D1 & plottime<D2)=nan;
data.DO(plottime>D1 & plottime<D2)=nan;

figure;plot(plottime,data.DO)
data.DissCO2=nan(length(data.Mdate),1);
data.DissCO2(dix)=Metdata.DissCO2_1(rix);
data.DissCO2T=nan(length(data.Mdate),1);
data.DissCO2T(dix)=Metdata.DissTemp_1(rix);
data.DissCO2(data.DissCO2<0)=nan;
data.DissCO2(data.DissCO2T<1200)=nan;

data1=data;% the despiked series
data1.plottime=plottime;
addpath(genpath('Q:\Shared drives\ibiomet_lab\common_functions'))

data1.zL=data1.z./data1.L;
unstable=data1.zL<-0.1;
NIGHT=data1.ze>90;
DAY=data1.ze<90;



%% Getting molar mixing ratios
% PV=nRT
% P=n/V*R*T
R=8.314462;% m3 Pa K-1 mol-1
T_K=data1.TA+273.15;

Pco2=data1.cbar.*R.*T_K./1000; % Pa
Pco2B=data1.c_ups.*R.*T_K./1000; % Pa
data1.CO2=Pco2./(1000*data1.PA)*1000000;% umol/mol (ppm)
data1.CO2_ups=Pco2B./(1000*data1.PA)*1000000;% umol/mol (ppm)

% figure;
% regress_plotB(data1.CO2_ups,data1.CO2,data1.TA,1,1,1)

Pch4=data1.mbar.*R.*T_K./1000; % Pa
data1.CH4=Pch4./(1000*data1.PA)*1000000;% umol/mol (ppm)
 
%% Filter data

% Bad days based on field notes

% Proper calibration on March 5, 2018, as per the field notes
% Ignoring the data before this time.
figure;plot(plottime,data.d13C,'.')
hold on
caldate=datetime(2018,03,06);
enddate=datetime(2021,1,1);
firdate=datetime(2017,10,1);
% bad instrumet days
bdateA1=datetime(2020,4,7);
bdateA2=datetime(2020,5,4);

bdateB1=datetime(2020,12,2);
bdateB2=datetime(2020,12,4);

data1.d13C(plottime<=caldate & plottime>=firdate)=nan;
data1.d13C(plottime<=bdateA2 & plottime>=bdateA1)=nan;
data1.d13C(plottime<=bdateB2 & plottime>=bdateB1)=nan;

data1.d13c_ups(plottime<=caldate & plottime>=firdate)=nan;
data1.d13c_ups(plottime<=bdateA2 & plottime>=bdateA1)=nan;
data1.d13c_ups(plottime<=bdateB2 & plottime>=bdateB1)=nan;

data1.wciso_L0_corr(plottime<=caldate & plottime>=firdate)=nan;
data1.wciso_L0_corr(plottime<=bdateA2 & plottime>=bdateA1)=nan;
data1.wciso_L0_corr(plottime<=bdateB2 & plottime>=bdateB1)=nan;

data1.CO2_ups(plottime<=caldate & plottime>=firdate)=nan;
data1.wc13(plottime<=caldate & plottime>=firdate)=nan;
data1.wc13(plottime<=bdateA2 & plottime>=bdateA1)=nan;
data1.wc13(plottime<=bdateB2 & plottime>=bdateB1)=nan;

data1.d13C(data1.d13C<-30)=nan;

plot(plottime,data1.d13C,'.')
legend('original','filtered')

% wc is heavily filtered so it is not a good way to filter the LGR data
% data1.wciso(isnan(data1.wc))=nan;
% data1.wc13(isnan(data1.wc))=nan;

%% Filter metrics

figure('Position',[10,10,800,800]);
subplot(5,1,1)
plot(data1.plottime,data1.D_C13_STD)
title('Variance of delta 13C')
subplot(5,1,2)
plot(data1.plottime,data1.C_LGR_STD)
title('Variance of C_lgr')
ylabel('C var (mmol/m3)^2')
subplot(5,1,3)
plot(data1.plottime,data1.CD13C_STD)
title('Variance of the product of C and d13C')
subplot(5,1,4)
plot(data1.plottime,data1.d13C_len)
title('Data coverage each half hour d13C')
subplot(5,1,5)
plot(data1.plottime,data1.statio_wc)
title('stationarity flag')

%% Initial Means

YYY=2021;
mes=month(plottime);
DN=data1.ze<90;

mean(data1.d13C(data1.year==YYY),"omitmissing")
std(data1.d13C(data1.year==YYY),"omitmissing")

ddd=0;
mean(data1.d13C(data1.year==YYY & DN==ddd),"omitmissing")
std(data1.d13C(data1.year==YYY & DN==ddd),"omitmissing")

mth=9;
mean(data1.d13C(data1.year==YYY & mes==mth),"omitmissing")
std(data1.d13C(data1.year==YYY & mes==mth),"omitmissing")

ddd=0;
mean(data1.d13C(data1.year==YYY & mes==mth & DN==ddd),"omitmissing")
std(data1.d13C(data1.year==YYY & mes==mth & DN==ddd),"omitmissing")
%% CO2 flux
% RUN THIS SECTION ALL AT ONCE TO LOOK AT DESPIKE PERCENTAGES

USTH=0.15;

data1.wc_1hz=data.wc_1hz;
% data1.wc_1hz(data1.d13C_len<0.9)=nan; % Already all fluxes higher with
% less than 60% of data have been filtered
data1.wc_1hz(plottime<=caldate & plottime>=firdate)=nan;
ach=figure('Position',[10,10,800,800]);

subplot(5,1,1)
plot(data1.plottime,data1.wc_1hz)
title(['Raw data ' num2str(sum(isnan(data1.wc_1hz))/length(data1.wc_1hz)*100) '% of nans'])

% Filter Stationarity
subplot(5,1,2)
data1.wc_1hz(data1.statio_wc13>=9)=nan;
plot(data1.plottime,data1.wc_1hz)
title(['Stationarity filter ' num2str(sum(isnan(data1.wc_1hz))/length(data1.wc_1hz)*100) '% of nans'])

% ustar filter
subplot(5,1,3)
data1.wc_1hz(data1.ustar<USTH)=nan;
plot(data1.plottime,data1.wc_1hz)
title(['ustar filter ' num2str(sum(isnan(data1.wc_1hz))/length(data1.wc_1hz)*100) '% of nans'])
ylabel('wc 1hz EC (\mumol m^{-2} s^{-1})','FontSize',12)

% Variance filter
subplot(5,1,4)
data1.wc_1hz(data1.C_LGR_STD>0.1)=nan;
plot(data1.plottime,data1.wc_1hz)
title(['variance filter ' num2str(sum(isnan(data1.wc_1hz))/length(data1.wc_1hz)*100) '% of nans'])


% Despike based on ustar and outliers   
[data1.wc_1hz,~]=De_spike_gf_CRS(data1.wc_1hz,10,3,48,-30,30);         % taking the filterd value with ustar, the despiking and gap filling                  
figure(ach)
subplot(5,1,5)
plot(data1.plottime,data1.wc_1hz);   
title(['Despike and thresholds ' num2str(sum(isnan(data1.wc_1hz))/length(data1.wc_1hz)*100) '% of nans'])

% final CO2 time series
figure;plot(data1.plottime,data1.wc_1hz)
ylabel('wc_1hz EC (\mumol m^{-2} s^{-1})')
title('CO_2 Fluxes Filtered and Despiked')
grid on


%% CO2 isoflux
% RUN THIS SECTION ALL AT ONCE TO LOOK AT DESPIKE PERCENTAGES

data1.wciso=data.wciso;
data1.wciso(plottime<=caldate & plottime>=firdate)=nan;
ach=figure('Position',[10,10,800,800]);

subplot(5,1,1)
plot(data1.plottime,data1.wciso)
title(['Raw data ' num2str(sum(isnan(data1.wciso))/length(data1.wciso)*100) '% of nans'])

% Filter Stationarity
subplot(5,1,2)
data1.wciso(data1.statio_wcd13c>=9)=nan;
plot(data1.plottime,data1.wciso)
title(['stationarity filter ' num2str(sum(isnan(data1.wciso))/length(data1.wciso)*100) '% of nans'])

% ustar filter
subplot(5,1,3)
data1.wciso(data1.ustar<USTH)=nan;
plot(data1.plottime,data1.wciso)
title(['ustar filter ' num2str(sum(isnan(data1.wciso))/length(data1.wciso)*100) '% of nans'])
ylabel('isoflux (\mumol m^{-2} s^{-1} ‰)','FontSize',12)

% Variance filter
subplot(5,1,4)
data1.wciso(data1.CD13C_STD>25)=nan;
plot(data1.plottime,data1.wciso)
title(['Variance filter ' num2str(sum(isnan(data1.wciso))/length(data1.wciso)*100) '% of nans'])


% Despike based on ustar and outliers   
[data1.wciso,~]=De_spike_gf_CRS(data1.wciso,4,4,48,-1000,1000);         % taking the filterd value with ustar, the despiking and gap filling                  
figure(ach)
subplot(5,1,5)
plot(data1.plottime,data1.wciso);   
title(['Despike and thresholds ' num2str(sum(isnan(data1.wciso))/length(data1.wciso)*100) '% of nans'])

% final CO2 time series
figure;plot(data1.plottime,data1.wciso)
ylabel('wciso EC (\mumol m^{-2} s^{-1})')
title('CO_2 Fluxes Filtered and Despiked')
grid on

% Corrected values based on H
H0=data1.H<0;
H1=data1.H>0 & data1.H<100;
H2=data1.H>100 & data1.H<200;
H3=data1.H>200;

data1.wciso_corr=data1.wciso;
data1.wciso_corr(H0)=data1.wciso(H0)*1.37;
data1.wciso_corr(H1)=data1.wciso(H1)*1.18;
data1.wciso_corr(H2)=data1.wciso(H2)*0.93;
data1.wciso_corr(H3)=data1.wciso(H3)*0.57;

% means
DN=data1.ze<90;
WDF=data1.WD>160 & data1.WD<360;
mean(data1.wciso,"omitmissing")
mean(data1.wciso(DN==0),"omitmissing")

mean(data1.wciso_corr,"omitmissing")
mean(data1.wciso_corr(DN==0),"omitmissing")

mean(data1.wciso(DN==0 & ~WDF),"omitmissing")

mean(data1.d13C,"omitmissing")
mean(data1.d13C(DN==0),"omitmissing")
mean(data1.d13C(WDF),"omitmissing")


mean(data1.d13C(data.year==2017),"omitmissing")

%% Isoflux (Lee et al 2009)


data1.wciso_L=data.w_d13.*data1.C_LGR*1000; % umol m-2 s-1 parts per mil
data1.wciso_L(plottime<=caldate & plottime>=firdate)=nan;
ach=figure('Position',[10,10,800,800]);

subplot(5,1,1)
plot(data1.plottime,data1.wciso_L)
title(['Raw data ' num2str(sum(isnan(data1.wciso_L))/length(data1.wciso_L)*100) '% of nans'])

% Filter Stationarity
subplot(5,1,2)
data1.wciso_L(data1.statio_c13>=7)=nan;
plot(data1.plottime,data1.wciso_L)
title(['removing statio ' num2str(sum(isnan(data1.wciso_L))/length(data1.wciso_L)*100) '% of nans'])

% ustar filter
subplot(5,1,3)
data1.wciso_L(data1.ustar<USTH)=nan;
plot(data1.plottime,data1.wciso_L)
title(['ustar filter ' num2str(sum(isnan(data1.wciso_L))/length(data1.wciso_L)*100) '% of nans'])
ylabel('wciso_L EC (\mumol m^{-2} s^{-1})','FontSize',12)

% Variance filter
subplot(5,1,4)
data1.wciso_L(data1.D_C13_STD>25)=nan;
plot(data1.plottime,data1.wciso_L)
title(['Variance filter ' num2str(sum(isnan(data1.wciso_L))/length(data1.wciso_L)*100) '% of nans'])


% Despike based on ustar and outliers   
[data1.wciso_L,~]=De_spike_gf_CRS(data1.wciso_L,4,4,48,-1000,1000);         % taking the filterd value with ustar, the despiking and gap filling                  
figure(ach)
subplot(5,1,5)
plot(data1.plottime,data1.wciso_L);   
title(['Despike and thresholds ' num2str(sum(isnan(data1.wciso_L))/length(data1.wciso_L)*100) '% of nans'])

% final CO2 time series
figure;plot(data1.plottime,data1.wciso_L)
ylabel('wciso_L EC (\mumol m^{-2} s^{-1})')
title('CO_2 isoFluxes Filtered and Despiked')
grid on

mean(data1.wciso_L,"omitmissing")
mean(data1.wciso_L(DN==0),"omitmissing")

figure;
plot(plottime,data1.wciso_L)

%% WC13 FLUX


data1.wc13=data.wc13; % umol m-2 s-1 parts per mil
data1.wc13(plottime<=caldate & plottime>=firdate)=nan;
ach=figure('Position',[10,10,800,800]);

subplot(5,1,1)
plot(data1.plottime,data1.wc13)
title(['Raw data ' num2str(sum(isnan(data1.wc13))/length(data1.wc13)*100) '% of nans'])

% Filter Stationarity
subplot(5,1,2)
data1.wc13(data1.statio_c13>=8)=nan;
plot(data1.plottime,data1.wc13)
title(['removing statio ' num2str(sum(isnan(data1.wc13))/length(data1.wc13)*100) '% of nans'])

% ustar filter
subplot(5,1,3)
data1.wc13(data1.ustar<USTH)=nan;
plot(data1.plottime,data1.wc13)
title(['ustar filter ' num2str(sum(isnan(data1.wc13))/length(data1.wc13)*100) '% of nans'])
ylabel('wc13 EC (\mumol m^{-2} s^{-1})','FontSize',12)

% Variance filter
subplot(5,1,4)
data1.wc13(data1.D_C13_STD>25)=nan;
plot(data1.plottime,data1.wc13)
title(['Variance filter ' num2str(sum(isnan(data1.wc13))/length(data1.wc13)*100) '% of nans'])


% Despike based on ustar and outliers   
[data1.wc13,~]=De_spike_gf_CRS(data1.wc13,4,4,48,-0.15,0.15);         % taking the filterd value with ustar, the despiking and gap filling                  
figure(ach)
subplot(5,1,5)
plot(data1.plottime,data1.wc13);   
title(['Despike and thresholds ' num2str(sum(isnan(data1.wc13))/length(data1.wc13)*100) '% of nans'])

% final CO2 time series
figure;plot(data1.plottime,data1.wc13)
ylabel('wc13 EC (\mumol m^{-2} s^{-1})')
title('CO_2 isoFluxes Filtered and Despiked')
grid on


Rwc=data1.wc13./data1.wc;
Rwc(Rwc>1 | Rwc<-1)=nan;
deltaf=(Rwc/0.011057)-1;


%% Isoflux just w delta 13 (Lee et al 2009)

data1.wciso_L0=data.w_d13; % m s-1 parts per mil
data1.wciso_L0(plottime<=caldate & plottime>=firdate)=nan;
ach=figure('Position',[10,10,800,800]);

subplot(5,1,1)
plot(data1.plottime,data1.wciso_L0)
title(['Raw data ' num2str(sum(isnan(data1.wciso_L0))/length(data1.wciso_L0)*100) '% of nans'])

% Filter Stationarity
subplot(5,1,2)
data1.wciso_L0(data1.statio_c13>=8)=nan;
plot(data1.plottime,data1.wciso_L0)
title(['stationarity filter ' num2str(sum(isnan(data1.wciso_L0))/length(data1.wciso_L0)*100) '% of nans'])

% ustar filter
subplot(5,1,3)
data1.wciso_L0(data1.ustar<USTH)=nan;
plot(data1.plottime,data1.wciso_L0)
title(['ustar filter ' num2str(sum(isnan(data1.wciso_L0))/length(data1.wciso_L0)*100) '% of nans'])
ylabel('Isoforcing (‰ m s^{-1})','FontSize',12)

% Variance filter
subplot(5,1,4)
data1.wciso_L0(data1.D_C13_STD>25)=nan;
plot(data1.plottime,data1.wciso_L0)
title(['Variance filter ' num2str(sum(isnan(data1.wciso_L0))/length(data1.wciso_L0)*100) '% of nans'])


% Despike based on ustar and outliers   
[data1.wciso_L0,~]=De_spike_gf_CRS(data1.wciso_L0,4,4,48,-0.1,0.1);         % taking the filterd value with ustar, the despiking and gap filling                  
figure(ach)
subplot(5,1,5)
plot(data1.plottime,data1.wciso_L0);   
title(['Despike and thresholds ' num2str(sum(isnan(data1.wciso_L0))/length(data1.wciso_L0)*100) '% of nans'])

sgtitle('$\overline{w`\delta`}$', 'Interpreter', 'latex','FontSize',12)

% final CO2 time series
figure;plot(data1.plottime,data1.wciso_L0)
ylabel(' (m^{-2} s^{-1})')
title('wprime delta13Cprime Filtered and Despiked')
grid on

DN=data1.ze<90;

mean(data1.wciso_L0,"omitmissing")
mean(data1.wciso_L0(DN==0),"omitmissing")


% Corrected values based on H
H0=data1.H<0;
H1=data1.H>0 & data1.H<100;
H2=data1.H>100 & data1.H<200;
H3=data1.H>200;

data1.wciso_L0_corr=data1.wciso_L0;
data1.wciso_L0_corr(H0)=data1.wciso_L0(H0)*1.37;
data1.wciso_L0_corr(H1)=data1.wciso_L0(H1)*1.18;
data1.wciso_L0_corr(H2)=data1.wciso_L0(H2)*0.93;
data1.wciso_L0_corr(H3)=data1.wciso_L0(H3)*0.57;

mean(data1.wciso_L0_corr(DN==0),"omitmissing")
mean(data1.wciso_L0_corr(DN==0 & data1.year==2017),"omitmissing")

%% CO2 flux REA
% RUN THIS SECTION ALL AT ONCE TO LOOK AT DESPIKE PERCENTAGES

data1.FC_RAC=data.FC_RAC;
data1.FC_RAC(plottime<=caldate & plottime>=firdate)=nan;
ach=figure('Position',[10,10,800,800]);

subplot(4,1,1)
plot(data1.plottime,data1.FC_RAC)
title(['Raw data1 ' num2str(sum(isnan(data1.FC_RAC))/length(data1.FC_RAC)*100) '% of nans'])

% Filter Stationarity
subplot(4,1,2)
data1.FC_RAC(data1.statio_wcd13c>=9)=nan;
plot(data1.plottime,data1.FC_RAC)
title(['removing qc= 2 ' num2str(sum(isnan(data1.FC_RAC))/length(data1.FC_RAC)*100) '% of nans'])

% ustar filter
subplot(4,1,3)
data1.FC_RAC(data1.ustar<0.15)=nan;
plot(data1.plottime,data1.FC_RAC)
title(['ustar filter ' num2str(sum(isnan(data1.FC_RAC))/length(data1.FC_RAC)*100) '% of nans'])
ylabel('FC_RAC EC (\mumol m^{-2} s^{-1})','FontSize',12)

% Despike based on ustar and outliers   
[data1.FC_RAC,~]=De_spike_gf_CRS(data1.FC_RAC,4,4,48,-30,30);         % taking the filterd value with ustar, the despiking and gap filling                  
figure(ach)
subplot(4,1,4)
plot(data1.plottime,data1.FC_RAC);   
title(['Despike and thresholds ' num2str(sum(isnan(data1.FC_RAC))/length(data1.FC_RAC)*100) '% of nans'])

% final CO2 time series
figure;plot(data1.plottime,data1.FC_RAC)
ylabel('FC_RAC EC (\mumol m^{-2} s^{-1})')
title('CO_2 Fluxes Filtered and Despiked')
grid on

%% CO2 isoflux REA
% RUN THIS SECTION ALL AT ONCE TO LOOK AT DESPIKE PERCENTAGES

data1.ISO13C_RAC=data.ISO13C_RAC;
data1.ISO13C_RAC(plottime<=caldate & plottime>=firdate)=nan;
ach=figure('Position',[10,10,800,800]);

subplot(4,1,1)
plot(data1.plottime,data1.ISO13C_RAC)
title(['Raw data1 ' num2str(sum(isnan(data1.ISO13C_RAC))/length(data1.ISO13C_RAC)*100) '% of nans'])

% Filter Stationarity
subplot(4,1,2)
data1.ISO13C_RAC(data1.statio_wc>=8)=nan;
plot(data1.plottime,data1.ISO13C_RAC)
title(['removing qc= 2 ' num2str(sum(isnan(data1.ISO13C_RAC))/length(data1.ISO13C_RAC)*100) '% of nans'])

% ustar filter
subplot(4,1,3)
data1.ISO13C_RAC(data1.ustar<0.15)=nan;
plot(data1.plottime,data1.ISO13C_RAC)
title(['ustar filter ' num2str(sum(isnan(data1.ISO13C_RAC))/length(data1.ISO13C_RAC)*100) '% of nans'])
ylabel('ISO13C_RAC EC (\mumol m^{-2} s^{-1})','FontSize',12)

% Despike based on ustar and outliers   
[data1.ISO13C_RAC,~]=De_spike_gf_CRS(data1.ISO13C_RAC,4,4,48,-1000,1000);         % taking the filterd value with ustar, the despiking and gap filling                  
figure(ach)
subplot(4,1,4)
plot(data1.plottime,data1.ISO13C_RAC);   
title(['Despike and thresholds ' num2str(sum(isnan(data1.ISO13C_RAC))/length(data1.ISO13C_RAC)*100) '% of nans'])

% final CO2 time series
figure;plot(data1.plottime,data1.ISO13C_RAC)
ylabel('ISO13C_RAC EC (\mumol m^{-2} s^{-1})')
title('CO_2 Fluxes Filtered and Despiked')
grid on

figure
regress_plotB(data1.wciso_corr,data1.ISO13C_RAC,data1.TA)

%% Delta13C and others

figure;
plot(data1.plottime,data1.d13C)
ylabel('delta13C')

% FIX DO!
figure;plot(plottime,data1.DissCO2)
yyaxis right
plot(plottime,data1.DO)

figure;plot(plottime,data1.wm)
yyaxis right
plot(plottime,data.PA)

figure;plot(plottime,data1.wm)
yyaxis right
plot(plottime,data1.d13C)

%%  Inverting Penman Monteith

Rn=data.RNET;
LE=data.LE;
H=data.H;
G=0.1*Rn;
rho=data.rho;
cp=1006; %J/(Kg K);
esat=svp(T_K)/1000;%KPa
VPD=esat-data1.e_Kpa;
gama=0.067;% kPa/°C

% Function to calculate the slope of the saturation vapor pressure curve
% Input: T = Air temperature in degrees Celsius
% Output: delta = Slope in kPa / degree Celsius

T = T_K-273.15; % Temp in Celcius
s = (4098 * (0.6108 * exp((17.27 .* T) ./ (T + 237.3)))) ./ (T + 237.3).^2;%Kpa/C

% Aerodynamic resistance
z=4.9; %m
zveg=2;
zo=0.2;
zoh_zo_ratio=0.14
zoh=zo.*zoh_zo_ratio;
d=1.2;
z_ef=z-d;
L=data1.L;
zL=z_ef./L;
ubar=data1.ubar;
ustar=data1.ustar;
k=0.4;

% Parameters
zt=nan(length(zL),1);
phim=nan(length(zL),1);
phic=nan(length(zL),1);
psim=nan(length(zL),1);
psim2=nan(length(zL),1);
psih=nan(length(zL),1);

for i=1:length(zL)
    if zL(i)>0
        zt(i)=0;
        phim(i)=1+5.*zL(i);% Stability coefficient for wind shear
        phic(i)=1+5.*zL(i);% Stability coefficient for eddy diffusivity of any scalar(k). Assumed to equal to diffusivity for heat (van Ulden,1978)
        psim(i)=5 .* zL(i);
        psih(i)=5 .* zL(i);
        psim2(i)=-5 .* zL(i);
    else
        zt(i)=(1 - (16 * zL(i))).^0.25;
        phim(i)=(1-16.*zL(i)).^-0.25;% Stability coefficient for wind shear
        phic(i)=(1-16.*zL(i)).^-0.5;% Stability coefficient for eddy diffusivity of any scalar(k). Assumed to equal to diffusivity for heat (van Ulden,1978)
        psim(i)=-2 .* log((1 + zt(i))./2) - log((1 + zt(i).^2)./2) + 2 * atan(zt(i)) - pi/2;
        psih=2 .* log((1+zt(i).^2)./2);
        psim2(i)=log((1 + zt(i).^2)./2 .* ((1 + zt(i))./2).^2)- 2*atan(zt(i)) +pi/2;
    end
end

eddydif = k .* ustar .* z_ef./phim;% use the stability coefficient for eddy diffusivity of any scalar
figure;histogram(eddydif)
% Basic Aerodynamic resistance (no need for stability correction)    
ra_m=ubar./ustar.^2;
% Aerodynamic resistance derived from wind measurements
ra_mU=1./(k.^2.*ubar).*(log(z_ef/zo)-psim2).^2;

figure;plot(ra_m,ra_mU,'.')
xlabel('r_a (m-1 s-1) from u*')
ylabel('r_a (m-1 s-1) from ubar')

% Aerodynamic resistance to water vapor or other scalar

ra_c=1./(k.^2.*ubar).*(log(z_ef/zo)-psim2).*(log(z_ef/zoh)-psim2);

numer=s.*ra_c.*(Rn-LE-G-H)+(rho.*cp.*VPD);% KPz C-1 J m-3
denom=gama.*LE;% KPa C-1 J m-2 s-1
frac=numer./denom;%s/m
whole=frac-ra_c;
gc=1.6./whole;% m/s
figure;histogram(gc)
gc(gc>0.1)=nan;
gc(gc<-0.1)=nan;
figure;plot(plottime,gc)
title('Canopy conductance')


%% Means

mean(data1.d13C,"omitmissing")
mean(data1.d13c_up,"omitmissing")
mean(data1.d13c_down,"omitmissing")

mean(data1.cbar,"omitmissing")
mean(data1.c_ups,"omitmissing")

mean(data1.d13c_ups,"omitmissing")

mean(data1.CO2,"omitmissing")
mean(data1.CO2_ups,"omitmissing")


%% Water level and salinity

figure;
subplot(3,1,1)
plot(plottime,data.WT)
ylabel('Water level (cm)')

subplot(3,1,2)
plot(plottime,data.Cond)
ylabel('Cond')

subplot(3,1,3)
plot(plottime,data1.wm)
ylabel('CH_4 flux (umol m-2 s-1)')

%% Atmospheric pressure and methane

time1=datetime(2016,01,150);
time2=datetime(2021,01,200);

figure ('Position',[100,30,700,950]);
subplot(5,1,1)
plot(plottime,data1.wm)
xlim([time1,time2])
ylabel('CH_4 flux (umol m-2 s-1)')

subplot(5,1,2)
plot(plottime,data1.PA)
xlim([time1,time2])
ylabel('Pressure (KPa)')

subplot(5,1,3)
plot(plottime,data.WT)
ylabel('Water level (cm)')
xlim([time1,time2])

subplot(5,1,4)
data.PAR(data.PAR<-100)=nan;
plot(plottime,data.PAR)
xlim([time1,time2])
ylabel('PAR')

subplot(5,1,5)
plot(plottime,data1.WD)
xlim([time1,time2])
ylabel('wind direction')


%% Plot fluxes, concentration and drivers

time1=datetime(2017,07,17);
time2=datetime(2021,08,17);

figure('Position',[100,100,1200,900]);
subplot(5,2,1)
plot(plottime,data1.d13c_ups)
ylabel('delta 13C (ppt)')
xlim([time1,time2])
title('Concentrations')
grid on

subplot(5,2,3)
plot(plottime,data1.CO2_ups)
xlim([time1,time2])
ylabel('CO2 conc (ppm) ')
grid on

subplot(5,2,5)
plot(plottime,data1.CH4)
xlim([time1,time2])
ylabel('CH4 conc (ppm)')
grid on

subplot(5,2,7)
plot(plottime,data.WT)
xlim([time1,time2])
ylabel('Water Level (m) ')


subplot(5,2,9)

plot(plottime,data1.PA)
xlim([time1,time2])
ylabel('Pressure (KPa) ')
grid on

% Fluxes: wc13 fluxes, CO2 and CH4 flux

data1.d18O(data1.d18O<-5)=nan;

subplot(5,2,2)
plot(plottime,data1.wciso)
xlim([time1,time2])
ylabel('isoflux (umol m-2 s-1 ppt)')
title('Fluxes')
grid on

subplot(5,2,4)
plot(plottime,data1.wc);
ylabel('CO_2 flux (umol m-2 s-1)')
xlim([time1,time2])
grid on

subplot(5,2,6)
plot(plottime,data1.wm)
ylabel('CH_4 flux (nmol m-2 s-1)')
xlim([time1,time2])
grid on

subplot(5,2,8)
plot(plottime,data1.ustar)
ylabel('u* (m/s)')
xlim([time1,time2])
grid on

subplot(5,2,10)
plot(plottime,data.wbar)
xlim([time1,time2])
ylabel('Wind speed')
grid on


% plot(plottime,data1.RNET)
% ylabel('Net Rad (W m-2)')
% xlim([time1,time2])
% grid on

%% Relationships 

day=01;
mes=08;
ano=2017;
time1=datetime(ano,mes,day,7,0,0);
time2=datetime(ano,mes,day+30,6,0,0);

DNT=0;

if DNT==0
    TypeDN='Nighttime';
else
    TypeDN='Daytime';
end

DN=data1.ze<90;

xx=data1.mbar(plottime>time1 & plottime<time2 & DN==DNT);
xx2=data1.CO2_ups(plottime>time1 & plottime<time2 & DN==DNT);
xx3=data1.wm(plottime>time1 & plottime<time2 & DN==DNT);
xx4=data1.wc(plottime>time1 & plottime<time2 & DN==DNT);
xx5=data1.wciso_L0(plottime>time1 & plottime<time2 & DN==DNT);
yy=data1.d13c_ups(plottime>time1 & plottime<time2 & DN==DNT);

tt=data1.TA(plottime>time1 & plottime<time2 & DN==DNT);
co2=data1.CO2(plottime>time1 & plottime<time2 & DN==DNT);
ch4=data1.CH4(plottime>time1 & plottime<time2 & DN==DNT);
doy=data1.DOY(plottime>time1 & plottime<time2 & DN==DNT);

%updrafts
co2_ups=data1.CO2_ups(plottime>time1 & plottime<time2 & DN==DNT);
yy2=data1.d13c_up(plottime>time1 & plottime<time2 & DN==DNT);

% uu=data1fd;

figure('Position',[100,100,750,650]);

subplot(2,2,1)
regress_plotB(ch4,yy,doy)
% xlim([1.9,3.2])
% ylim([-17,-12])
ylabel('\delta13C')
xlabel('CH4 (ppm)')

subplot(2,2,2)
regress_plotB(co2,yy,doy)
% ylim([-17,-12])
% xlim([410,500])
xlabel('CO2 (ppm)')
ylabel('\delta13C')

% pos3=[0.32,0.12,0.34,0.34];
% subplot('Position',pos3)
subplot(2,2,3)
% regress_plotB(ch4,co2,doy,2,415,411)
% xlabel('CH4 conc (ppm)')
% ylabel('CO2 conc (ppm)')
regress_plotB(xx3,xx5,doy)
xlabel('CH4 flux (nmol m-2 s-1)')
ylabel('isoflux')
% ylim([-17,-12])
% xlim([0,600])

subplot(2,2,4)
regress_plotB(xx4,xx5,doy)
xlabel('CO2 flux (umol m-2 s-1)')
ylabel('isoflux')


tf=colorbar;
tf.Label.String = 'DOY';

sgtitle([TypeDN ;string(time1) ;string(time2)])

%% Save



data1=rmfield(data1,{'fmean','nComean_wt','nComean_wq','nComean_wc','nComean_wm',...
    'nPowmean_uu','nPowmean_vv','nPowmean_ww','nPowmean_tt','wt_ANNext','wq_ANNext',...
    'er_ANNext','er_ANN_iqr','wc_ANNext','wm_ANNext',});

save("filtered_data_SW_iso","data1")


