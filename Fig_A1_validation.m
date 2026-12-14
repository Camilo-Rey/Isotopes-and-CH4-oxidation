%% Start here if fluxes have been calculated already

clear
load('SW_iso_RAC_EC1HZ_compiled_new2','data')
data1=data;
clear('data')
plottime=datetime(datevec(data1.Mdate));

data1.zL=data1.z./data1.L;
unstable=data1.zL<-0.1;
NIGHT=data1.ze>90;
DAY=data1.ze<90;

%% Filter data

% Proper calibration on March 5, 2018, as per the field notes
% Ignoring the data before this time.

caldate=datetime(2018,03,06);
enddate=datetime(2021,1,1);
data1.d13C(plottime<=caldate)=nan;
data1.wc13(plottime<=caldate)=nan;

data1.d13C(data1.d13C<-27)=nan;

% Ustar threshold
UST=0.12;% m/s

data1.wciso(data1.wciso>1000)=nan;
data1.wciso(data1.wciso<-1000)=nan;
data1.wciso(data1.ustar<UST)=nan;

data1.wc_1hz(data1.wc_1hz>40)=nan;
data1.wc_1hz(data1.wc_1hz<-40)=nan;
data1.wc_1hz(data1.ustar<UST)=nan;

data1.FC_RAC(data1.FC_RAC>40)=nan;
data1.FC_RAC(data1.FC_RAC<-40)=nan;
data1.FC_RAC(data1.ustar<UST)=nan;

data1.ISO13C_RAC(data1.ISO13C_RAC>1000)=nan;
data1.ISO13C_RAC(data1.ISO13C_RAC<-1000)=nan;
data1.ISO13C_RAC(data1.ustar<UST)=nan;

%% wc vs wc13 fluxes

figure;
subplot(2,1,1)
plot(plottime,data1.wc);
xlim([datetime(2018,1,1),datetime(2021,1,1)])
subplot(2,1,2)
wc13d=data1.wc13;
wc13d(wc13d>0.1)=nan;wc13d(wc13d<-0.1)=nan;
plot(plottime,wc13d)
xlim([datetime(2018,1,1),datetime(2021,1,1)])

%% CH4 flux vs delta13 C Jul 29-Aug 5 2020

timex=plottime>datetime(2018,1,29) & plottime<datetime(2018,2,28);
figure;
plot(data1.wm(timex),data1.d13C(timex),'.')


%% Delta 13C and CO2 flux

figure;
subplot(2,1,1)
plot(plottime,data1.d13C)
ylabel('delta 13C (ppt)')
xlim([datetime(2017,1,1),datetime(2021,1,1)])
subplot(2,1,2)
plot(plottime,data1.wc)
ylabel('CO2 flux 20 Hz (umol m-2 s-1)')
xlim([datetime(2017,1,1),datetime(2021,1,1)])

%% CO2 and CH4 concentration

figure;
subplot(2,1,1)
plot(plottime,data1.cbar)
ylabel('CO2 conc ')

subplot(2,1,2)
plot(plottime,data1.mbar)
ylabel('CH4 conc ')

%% wc iso vs fluxes
wciso=data1.wciso;
wciso(data1.year<2019)=nan;
figure('position',[10,10,800,400]);
subplot(1,2,1)
regress_plot(data1.wc_1hz,wciso,data1.H,1,1000,2);
ylim([-1100,1100])
xlabel('CO2 flux')
ylabel('Isoflux')
subplot(1,2,2)
regress_plot(data1.wm,wciso,data1.H,1,1000,2);
ylim([-1100,1100])
xlabel('CH4 flux')
ylabel('Isoflux')
sgtitle('Isofluxes versus fluxes')

%% wc iso vs fluxes at night

figure('position',[10,10,800,400]);
subplot(1,2,1)
regress_plot(data1.wc_1hz(NIGHT),wciso(NIGHT),data1.H(NIGHT),1,1000,2);
ylim([-1100,1100])
xlabel('CO2 flux')
ylabel('Isoflux')
subplot(1,2,2)
regress_plot(data1.wm(NIGHT),wciso(NIGHT),data1.H(NIGHT),1,1000,2);
ylim([-1100,1100])
xlabel('CH4 flux')
ylabel('Isoflux')
sgtitle('Isofluxes versus fluxes Nighttime')

%% wc13
wc13=data1.wc13;
wc13(data1.year<2019)=nan;
figure('position',[10,10,800,400]);
subplot(1,2,1)
regress_plot(data1.wc,wc13,data1.H,1,1.1,2);
ylim([-1.100,1.100])
xlabel('CO2 flux')
ylabel('wc13')
subplot(1,2,2)
regress_plot(data1.wm(timex),wc13(timex),data1.H(timex),1,1.1,2);
ylim([-1.100,1.100])
xlabel('CH4 flux')
ylabel('wc13')
sgtitle('Fluxes of wc13 against fluxes of CH4 and CO2')

%% wc13 unstable conditions

figure('position',[10,10,800,400]);
subplot(1,2,1)
regress_plot(data1.wc(unstable),wc13(unstable),data1.H(unstable),1,1.1,2);
ylim([-1.100,1.100])
xlabel('CO2 flux')
ylabel('wc13')
subplot(1,2,2)
regress_plot(data1.wm(unstable),wc13(unstable),data1.H(unstable),1,1.1,2);
ylim([-1.100,1.100])
xlabel('CH4 flux')
ylabel('wc13')
sgtitle('Fluxes of wc13 against fluxes of CH4 and CO2 UNSTABLE')



%% delta13C versus fluxes

d13C=data1.d13C;
d13C(data1.year<2019)=nan;

figure('position',[10,10,800,400]);
subplot(1,2,1)
regress_plot(data1.wc,d13C,data1.H,-20,-16,2);
%ylim([-30,0])
xlabel('CO2 flux')
ylabel('\delta13C')
subplot(1,2,2)
regress_plot(data1.wm,d13C,data1.H,-20,-16,2);
%ylim([-1.100,1.100])
xlabel('CH4 flux')
ylabel('\delta13C')
sgtitle('\delta13C versus fluxes')

%% delta13C versus fluxes UNSTABLE

d13C=data1.d13C;
d13C(data1.year<2019)=nan;
figure('position',[10,10,800,400]);
subplot(1,2,1)
regress_plot(data1.wc(unstable),d13C(unstable),data1.H(unstable),-20,-16,2);
%ylim([-30,0])
xlabel('CO2 flux')
ylabel('\delta13C')
subplot(1,2,2)
regress_plot(data1.wm(unstable),d13C(unstable),data1.H(unstable),-20,-16,2);
%ylim([-1.100,1.100])
xlabel('CH4 flux')
ylabel('\delta13C')
sgtitle('\delta13C versus fluxes UNSTABLE')

%% delta13C versus fluxes Nighttime

NIGHT=data1.ze>90;

d13C=data1.d13C;
d13C(data1.year<2019)=nan;
figure('position',[10,10,800,400]);
subplot(1,2,1)
regress_plot(data1.wc(NIGHT),d13C(NIGHT),data1.H(NIGHT),-20,-16,2);
%ylim([-30,0])
xlabel('CO2 flux')
ylabel('\delta13C')
subplot(1,2,2)
regress_plot(data1.wm(NIGHT),d13C(NIGHT),data1.H(NIGHT),-20,-16,2);
%ylim([-1.100,1.100])
xlabel('CH4 flux')
ylabel('\delta13C')
sgtitle('\delta13C versus fluxes NIGHT')

%% delta13C versus concentration Nighttime

NIGHT=data1.ze>90;

d13C=data1.d13C;
d13C(data1.year<2019)=nan;
figure('position',[10,10,800,400]);
subplot(1,2,1)
regress_plot(data1.cbar(NIGHT),d13C(NIGHT),data1.H(NIGHT),-20,-16,2);
%ylim([-30,0])
xlabel('CO2 flux')
ylabel('\delta13C')
subplot(1,2,2)
regress_plot(data1.mbar(NIGHT),d13C(NIGHT),data1.H(NIGHT),-20,-16,2);
%ylim([-1.100,1.100])
xlabel('CH4 flux')
ylabel('\delta13C')
sgtitle('\delta13C versus fluxes NIGHT')

%% delta13C versus fluxes Nighttime and UNSTABLE

d13C=data1.d13C;
d13C(data1.year<2019)=nan;
figure('position',[10,10,800,400]);
subplot(1,2,1)
regress_plot(data1.wc(NIGHT & unstable),d13C(NIGHT & unstable),data1.H(NIGHT & unstable),-20,-16,2);
%ylim([-30,0])
xlabel('CO2 flux')
ylabel('\delta13C')
subplot(1,2,2)
regress_plot(data1.wm(NIGHT & unstable),d13C(NIGHT & unstable),data1.H(NIGHT & unstable),-20,-16,2);
%ylim([-1.100,1.100])
xlabel('CH4 flux')
ylabel('\delta13C')
sgtitle('\delta13C versus fluxes NIGHT & unstable')

%% C13 ratio

C13ratio=0.0112372.*((d13C./1000)+1);
figure;plot(plottime,C13ratio)
figure;plot(C13ratio,d13C,'.')

%% Updrafts versus downdrafts
d13c_up=data1.d13c_up;
d13c_up(data1.year<2019)=nan;
d13c_down=data1.d13c_down;
d13c_down(data1.year<2019)=nan;

figure;
plot(plottime,[data1.d13c_up,data1.d13c_down])

%% delta13C during updrafts

d13c_up=data1.d13c_up;
d13c_up(data1.year<2019)=nan;
figure('position',[10,10,800,400]);
subplot(1,2,1)
regress_plot(data1.wc,d13c_up,data1.H,-20,-16,2);
%ylim([-30,0])
xlabel('CO2 flux')
ylabel('\delta13C updraft')
subplot(1,2,2)
regress_plot(data1.wm,d13c_up,data1.H,-20,-16,2);
%ylim([-1.100,1.100])
xlabel('CH4 flux')
ylabel('\delta13C updraft')
sgtitle("Updrafts")

%% delta13C updrafts neutral conditions
data1.zL=data1.z./data1.L;
neutral=data1.zL<0.1 & data1.zL>-0.1;
figure('position',[10,10,800,400]);
subplot(1,2,1)
regress_plot(data1.wc(neutral),d13c_up(neutral),data1.H(neutral),-20,-16,2);
%ylim([-30,0])
xlabel('CO2 flux')
ylabel('\delta13C updraft')
subplot(1,2,2)
regress_plot(data1.wm(neutral),d13c_up(neutral),data1.H(neutral),-20,-16,2);
%ylim([-1.100,1.100])
xlabel('CH4 flux')
ylabel('\delta13C updraft')
sgtitle("Updrafts Neutral")

%% delta13C updrafts unstable conditions

figure('position',[10,10,800,400]);
subplot(1,2,1)
regress_plot(data1.wc(unstable),d13c_up(unstable),data1.H(unstable),-20,-16,2);
%ylim([-30,0])
xlabel('CO2 flux')
ylabel('\delta13C updraft')
subplot(1,2,2)
regress_plot(data1.wm(unstable),d13c_up(unstable),data1.H(unstable),-20,-16,2);
%ylim([-1.100,1.100])
xlabel('CH4 flux')
ylabel('\delta13C updraft')
sgtitle("Updrafts Unstable")

%% delta13C during downdrafts

d13c_down=data1.d13c_down;
d13c_down(data1.year<2019)=nan;
figure('position',[10,10,800,400]);
subplot(1,2,1)
regress_plot(data1.wc,d13c_down,data1.H,-20,-16,2);
%ylim([-30,0])
xlabel('CO2 flux')
ylabel('\delta13C downdraft')
subplot(1,2,2)
regress_plot(data1.wm,d13c_down,data1.H,-20,-16,2);
%ylim([-1.100,1.100])
xlabel('CH4 flux')
ylabel('\delta13C downdraft')
sgtitle("Downdrafts")

%% delta13C during downdrafts unstable

d13c_down=data1.d13c_down;
d13c_down(data1.year<2019)=nan;
figure('position',[10,10,800,400]);
subplot(1,2,1)
regress_plot(data1.wc(unstable),d13c_down(unstable),data1.H(unstable),-20,-16,2);
%ylim([-30,0])
xlabel('CO2 flux')
ylabel('\delta13C downdraft')
subplot(1,2,2)
regress_plot(data1.wm(unstable),d13c_down(unstable),data1.H(unstable),-20,-16,2);
%ylim([-1.100,1.100])
xlabel('CH4 flux')
ylabel('\delta13C downdraft')
sgtitle("Downdrafts")

%% C13 flux during updrafts

c13_up=data1.c13_up;
c13_up(data1.year<2019)=nan;
figure('position',[10,10,800,400]);
subplot(1,2,1)
regress_plot(data1.wc,c13_up,data1.H,-20,-16,2);
%ylim([-30,0])
xlabel('CO2 flux')
ylabel('C13 flux updrafts')
subplot(1,2,2)
regress_plot(data1.wm,c13_up,data1.H,-20,-16,2);
%ylim([-1.100,1.100])
xlabel('CH4 flux')
ylabel('C13 flux updrafts')
sgtitle("Updrafts C13 flux")

%% delta13C vs concentration

figure('position',[10,10,800,400]);
subplot(1,2,1)
regress_plot(data1.cbar,d13C,data1.H,20,-8,-10);
%ylim([-30,0])
xlabel('CO2 conc')
ylabel('/delta13C')
subplot(1,2,2)
regress_plot(data1.mbar,d13C,data1.H,0.25,-10,-12);
%ylim([-1.100,1.100])
xlabel('CH4 conc')
ylabel('/delta13C')

mbar=data1.mbar;
cbar=data1.cbar;
cbar1=cbar;
%cbar1(mbar

%% delta13C vs concentration (unstable)

figure('position',[10,10,800,400]);
subplot(1,2,1)
regress_plot(data1.cbar(unstable),d13C(unstable),data1.H(unstable),20,-8,-10);
%ylim([-30,0])
xlabel('CO2 conc')
ylabel('/delta13C')
subplot(1,2,2)
regress_plot(data1.mbar(unstable),d13C(unstable),data1.H(unstable),0.25,-10,-12);
%ylim([-1.100,1.100])
xlabel('CH4 conc')
ylabel('/delta13C')
sgtitle('delta13C vs concentration')

%% Keeling Plots

d13C=data1.d13C;
d13C(data1.year<2019)=nan;
wbar=data1.wbar;
timeflag=datenum(plottime);
figure;plot(plottime,d13C)
figure;plot(plottime,data1.zL)

figure('position',[100,100,1300,400]);
subplot(1,4,1)
regress_plot(1./data1.cbar,d13C,data1.wm,0.04,-20,-22);
ylim([-30,-5])
xlim([0.03,0.07])
xlabel('CO2 conc')
ylabel('/delta13C')
title('all data')
subplot(1,4,2)
regress_plot(1./data1.cbar(unstable),d13C(unstable),data1.wm(unstable),0.04,-20,-22);
xlabel('CO2 conc')
ylabel('/delta13C')
title('unstable')
ylim([-30,-5])
xlim([0.03,0.07])

subplot(1,4,3)
regress_plot(1./data1.cbar(wbar>0.05),d13C(wbar>0.05),data1.wm(wbar>0.05),0.04,-20,-22);
ylim([-30,-5])
xlim([0.03,0.07])
xlabel('CO2 conc')
ylabel('/delta13C')
title('wbar>0.05 m/s')

subplot(1,4,4)
regress_plot(1./data1.cbar(unstable & wbar>0.05),d13C(unstable & wbar>0.05),data1.wm(unstable & wbar>0.05),0.04,-20,-22);
ylim([-30,-5])
xlim([0.03,0.07])
xlabel('CH4 conc')
ylabel('/delta13C')
title('Updrafts unstable')
sgtitle('delta13C vs concentration')



%% Initial figures

figure;
subplot(2,1,1)
plot(plottime,data1.ISO13C_RAC_dsk2);ylabel('Isoflux d13C (umol m-2 s-1 ppt)')
subplot(2,1,2)
plot(plottime,data1.ISO18O_RAC_dsk2);ylabel('Isoflux d18O (mmol m-2 s-1 ppt)')

figure;plot(plottime,[data1.wc,data1.FC_RAC]);ylabel ('CO_2 flux ( /mumol m-2 s-1)')
legend('eddy covariance','relaxed eddy accumulation')

%% Validation
data1.FC_RAC_dsk(data1.FC_RAC_dsk<-20)=nan;
data1.FC_RAC_dsk(data1.FC_RAC_dsk>20)=nan;
data1.wc_1hz(data1.wc_1hz>20 | data1.wc_1hz<-20)=nan;

RAC_dsk=data1.FC_RAC_dsk*0.48/0.55;

figure('Position',[100,100,1000,500])
subplot(1,2,1)
regress_plot(RAC_dsk,data1.wc,data1.H,10,-4,-8)
cc=colorbar();
cc.Label.String = 'H (W m^{-2})';
xlabel ('CO_2 flux REA( \mumol m^{-2} s^{-1})')
ylabel ('CO_2 flux EC 20 Hz( \mumol m^{-2} s^{-1})')
title('Relaxed Eddy Accumulation')
xlim([-20,20]);ylim([-20,20])

subplot(1,2,2)
regress_plot(data1.wc_1hz*0.48/0.55,data1.wc,data1.H,10,-4,-8)
cc=colorbar();
cc.Label.String = 'H (W m^{-2})';
xlabel ('CO_2 flux EC 1 Hz( \mumol m^{-2} s^{-1})')
ylabel ('CO_2 flux EC 20 Hz( \mumol m^{-2} s^{-1})')
title('1 Hz eddy covariance')
xlim([-20,20]);ylim([-20,20])

%% Validation using eddy covariance 1 Hz calculated by Patty

load(['Q:\My Drive\DATA\FluxData\Sherman_Wetland\LGR\SW_with_isotopes5.mat'],'data','Metdata')
data2=data;
clear('data')

%%
plottime=datetime(datevec(data2.Mdate));

data2.FCO2iso_dsk(data2.lgrFCO2<-20)=nan;
data2.FCO2iso_dsk(data2.lgrFCO2>20)=nan;
figure
regress_plot(data2.lgrFCO2,data2.wc,data2.H,10,-4,-8)
cc=colorbar();
cc.Label.String = 'H (W m^{-2})';
xlabel ('CO_2 flux EC 1Hz( \mumol m^{-2} s^{-1})')
ylabel ('CO_2 flux EC 20 Hz( \mumol m^{-2} s^{-1})')
title('Eddy covariance')
xlim([-20,20]);ylim([-20,20])

%% Validation using EC 1 HZ calculated by me CRS

data1.wc_1hz(data1.wc_1hz<-20)=nan;
data1.wc_1hz(data1.wc_1hz>20)=nan;
regress_plot(data1.wc_1hz*0.8,data1.wc,data1.H,10,-4,-8)
cc=colorbar();
cc.Label.String = 'H (W m^{-2})';
xlabel ('CO_2 flux EC 1 Hz( \mumol m^{-2} s^{-1})')
ylabel ('CO_2 flux EC 20 Hz( \mumol m^{-2} s^{-1})')
title('Eddy covariance 1 Hz by me')
xlim([-20,20]);ylim([-20,20])

%% CO2 concentration versus deltaC13

d13C=data1.d13C;
d13C(d13C<-20)=nan;
regress_plot(data1.cbar,d13C,data1.H,10,-4,-8)
cc=colorbar();
cc.Label.String = 'H (W m^{-2})';
xlabel ('CO_2 concentration(mmol m^{-3})')
ylabel ('delta13C')
%xlim([-20,20]);ylim([-20,20])

%% CO2 flux versus 13CO2 flux

regress_plot(data1.wc,data1.wc13,data1.H,10,-4,-8);
cc=colorbar();
cc.Label.String = 'H (W m^{-2})';
xlabel ('CO_2 flux EC 1 Hz( \mumol m^{-2} s^{-1})')
ylabel ('13CO_2 flux EC 20 Hz( \mumol m^{-2} s^{-1})')
title('Eddy covariance 1 Hz by me')
xlim([-20,20]);ylim([-20,20])




%% Other test

regress_plot(data.wc0,data.wc,data.H,10,-4,-8)
regress_plot(data.wq0,data.wq,data.H,10,-4,-8)
regress_plot(data.wm0,data.wm,data.H,10,-4,-8)


