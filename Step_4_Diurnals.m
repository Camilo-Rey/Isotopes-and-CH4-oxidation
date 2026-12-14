% Step 4
% For Eden Landing Go to BA_EL_data folder and run Fig_4_Discussion_Isotopes_C.m

load("filtered_data_SW_iso")

%% Diurnal

plottime=datetime(datevec(data1.Mdate));
HH=hour(plottime);
YY=year(plottime);
MM=month(plottime);
doy=day(plottime,'dayofyear');
decday=data1.decday;
WS=data1.ubar;
subset=decday;

d13C=nan(24,4);
fiso=nan(24,4);
gpp=nan(24,4);
nee=nan(24,4);
tair=nan(24,4);
fch4=nan(24,4);
pres=nan(24,4);
co2d=nan(24,4);
ch4d=nan(24,4);
fiso_L0=nan(24,4);

yya=2016;
filt1=YY>yya;
mma=11;
filt2=MM==mma;

for i=1:24
    
    d13C(i,1)=nanmean(data1.d13C(HH==i & filt1 & filt2));% Not necessary to use the filtered version.
    d13C(i,2)=nanstd(data1.d13C(HH==i & filt1 & filt2));
    d13C(i,3)=sum(~isnan((data1.d13C(HH==i & filt1 & filt2))));        
    
    fiso(i,1)=nanmean(data1.wciso_corr(HH==i & filt1 & filt2));
    fiso(i,2)=nanstd(data1.wciso_corr(HH==i & filt1 & filt2));
    fiso(i,3)=sum(~isnan((data1.wciso_corr(HH==i & filt1 & filt2))));   

    fiso_L0(i,1)=nanmean(data1.wciso_L0_corr(HH==i & filt1 & filt2));
    fiso_L0(i,2)=nanstd(data1.wciso_L0_corr(HH==i & filt1 & filt2));
    fiso_L0(i,3)=sum(~isnan((data1.wciso_L0_corr(HH==i & filt1 & filt2))));
    
    gpp(i,1)=nanmean(data1.gpp_Reichstein(HH==i & filt1 & filt2));% 
    gpp(i,2)=nanstd(data1.gpp_Reichstein(HH==i & filt1 & filt2));
    gpp(i,3)=sum(~isnan((data1.gpp_Reichstein(HH==i & filt1 & filt2))));
    
    nee(i,1)=nanmean(data1.wc(HH==i & filt1 & filt2));% 
    nee(i,2)=nanstd(data1.wc(HH==i & filt1 & filt2));
    nee(i,3)=sum(~isnan((data1.wc(HH==i & filt1 & filt2))));
    
    tair(i,1)=nanmean(data1.TA(HH==i & filt1 & filt2));% 
    tair(i,2)=nanstd(data1.TA(HH==i & filt1 & filt2));
    tair(i,3)=sum(~isnan((data1.TA(HH==i & filt1 & filt2))));

    fch4(i,1)=nanmean(data1.wm(HH==i & filt1 & filt2));% 
    fch4(i,2)=nanstd(data1.wm(HH==i & filt1 & filt2));
    fch4(i,3)=sum(~isnan((data1.wm(HH==i & filt1 & filt2))));
    
    pres(i,1)=nanmean(data1.PA(HH==i & filt1 & filt2));% 
    pres(i,2)=nanstd(data1.PA(HH==i & filt1 & filt2));
    pres(i,3)=sum(~isnan((data1.PA(HH==i & filt1 & filt2))));

    co2d(i,1)=nanmean(data1.CO2(HH==i & filt1 & filt2));% 
    co2d(i,2)=nanstd(data1.CO2(HH==i & filt1 & filt2));
    co2d(i,3)=sum(~isnan((data1.CO2(HH==i & filt1 & filt2))));

    ch4d(i,1)=nanmean(data1.CH4(HH==i & filt1 & filt2));% 
    ch4d(i,2)=nanstd(data1.CH4(HH==i & filt1 & filt2));
    ch4d(i,3)=sum(~isnan((data1.CH4(HH==i & filt1 & filt2))));

end

fiso(:,4)=fiso(:,2)./sqrt(fiso(:,3));% Standard error
d13C(:,4)=d13C(:,2)./sqrt(d13C(:,3));% Standard error
gpp(:,4)=gpp(:,2)./sqrt(gpp(:,3));% Standard error
tair(:,4)=tair(:,2)./sqrt(tair(:,3));% Standard error
nee(:,4)=nee(:,2)./sqrt(nee(:,3));% Standard error
pres(:,4)=pres(:,2)./sqrt(pres(:,3));% Standard error
fch4(:,4)=fch4(:,2)./sqrt(fch4(:,3));% Standard error
co2d(:,4)=co2d(:,2)./sqrt(co2d(:,3));% Standard error
ch4d(:,4)=ch4d(:,2)./sqrt(ch4d(:,3));% Standard error
fiso_L0(:,4)=fiso_L0(:,2)./sqrt(fiso_L0(:,3));% Standard error

%% Concentration and Fluxes Diurnals

figure('position',[100,00,900,900])
subplot(3,2,1)
errorbar(1:24,d13C(:,1),d13C(:,4))
ylabel('\delta^{13}C(‰)')
xlabel('Hour of day')
text(1,-13.1,'a)','Fontsize',12)
set(gca,'fontsize',12)
grid on
title('Concentrations')

subplot(3,2,2)
errorbar(1:24,fiso(:,1),fiso(:,4))
ylabel('Isoflux (‰ \mumol m^{-2} s^{-1})')
xlabel('Hour of day')
text(1,75,'b)','Fontsize',12)
set(gca,'fontsize',12)
grid on
title('Fluxes')

subplot(3,2,3)
errorbar(1:24,co2d(:,1),co2d(:,4))
ylabel('CO_2 (\mumol mol^{-1})')
xlabel('Hour of day')
text(1,3.5,'d)','Fontsize',12)
set(gca,'fontsize',12)
grid on

subplot(3,2,4)
errorbar(1:24,nee(:,1),nee(:,4))
ylabel('CO_2 flux (\mumol m^{-2} s^{-1})')
xlabel('Hour of day')
text(1,3.5,'d)','Fontsize',12)
set(gca,'fontsize',12)
grid on

subplot(3,2,5)
errorbar(1:24,ch4d(:,1),ch4d(:,4))
ylabel('CH_4 (\mumol mol^{-1})')
xlabel('Hour of day')
text(1,3.5,'e)','Fontsize',12)
set(gca,'fontsize',12)
grid on

subplot(3,2,6)
errorbar(1:24,fch4(:,1),fch4(:,4))
ylabel('CH_4 flux (nmol m^{-2} s^{-1})')
xlabel('Hour of day')
text(1,3.5,'f)','Fontsize',12)
set(gca,'fontsize',12)
grid on
