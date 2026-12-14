% Create diurnal cycles
clear 
%load('SW_iso_RAC_EC1HZ_compiled_new2')

load('SW_iso_RAC_EC1HZ_compiled_Denoised_Aligned')
data1=data;
clear('data')
plottime=datetime(datevec(data1.Mdate));

%% Filtering

caldate=datetime(2018,03,06);
enddate=datetime(2021,1,1);
data1.d13C(plottime<=caldate)=nan;
data1.wc13(plottime<=caldate)=nan;

data1.d13C(data1.d13C<-27)=nan;

% wc is heavily filtered so it is not a good way to filter the LGR data
% data1.wciso(isnan(data1.wc))=nan;
% data1.wc13(isnan(data1.wc))=nan;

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


%% Initial figures

HH=hour(plottime);
YY=year(plottime);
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

for i=1:24
    
    d13C(i,1)=nanmean(data1.d13C(HH==i));% Not necessary to use the filtered version.
    d13C(i,2)=nanstd(data1.d13C(HH==i));
    d13C(i,3)=sum(~isnan((data1.d13C(HH==i))));        
    
    fiso(i,1)=nanmean(data1.wciso(HH==i));
    fiso(i,2)=nanstd(data1.wciso(HH==i));
    fiso(i,3)=sum(~isnan((data1.wciso(HH==i))));   
    
    gpp(i,1)=nanmean(data1.gpp_Reichstein(HH==i));% 
    gpp(i,2)=nanstd(data1.gpp_Reichstein(HH==i));
    gpp(i,3)=sum(~isnan((data1.gpp_Reichstein(HH==i))));
    
    nee(i,1)=nanmean(data1.wc(HH==i));% 
    nee(i,2)=nanstd(data1.wc(HH==i));
    nee(i,3)=sum(~isnan((data1.wc(HH==i))));
    
    tair(i,1)=nanmean(data1.TA(HH==i));% 
    tair(i,2)=nanstd(data1.TA(HH==i));
    tair(i,3)=sum(~isnan((data1.TA(HH==i))));

    fch4(i,1)=nanmean(data1.wm(HH==i));% 
    fch4(i,2)=nanstd(data1.wm(HH==i));
    fch4(i,3)=sum(~isnan((data1.wm(HH==i))));
    
    pres(i,1)=nanmean(data1.PA(HH==i));% 
    pres(i,2)=nanstd(data1.PA(HH==i));
    pres(i,3)=sum(~isnan((data1.PA(HH==i))));
end

fiso(:,4)=fiso(:,2)./sqrt(fiso(:,3));% Standard error
d13C(:,4)=d13C(:,2)./sqrt(d13C(:,3));% Standard error
gpp(:,4)=gpp(:,2)./sqrt(gpp(:,3));% Standard error
tair(:,4)=tair(:,2)./sqrt(tair(:,3));% Standard error
nee(:,4)=nee(:,2)./sqrt(nee(:,3));% Standard error
pres(:,4)=pres(:,2)./sqrt(pres(:,3));% Standard error

%% D13 C
figure('position',[100,100,900,900])
subplot(2,2,1)
errorbar(1:24,d13C(:,1),d13C(:,4))
ylabel('\delta^{13}C(‰)')
xlabel('Hour of day')
text(1,-13.1,'a)','Fontsize',12)
set(gca,'fontsize',12)
grid on

subplot(2,2,2)
errorbar(1:24,fiso(:,1),fiso(:,4))
ylabel('Isoflux (‰ \mumol m^{-2} s^{-1})')
xlabel('Hour of day')
text(1,75,'b)','Fontsize',12)
set(gca,'fontsize',12)
grid on

subplot(2,2,3)
errorbar(1:24,tair(:,1),tair(:,4))
ylabel('Tair (C)')
xlabel('Hour of day')
text(1,21,'c)','Fontsize',12)
set(gca,'fontsize',12)
grid on

subplot(2,2,4)
errorbar(1:24,nee(:,1),nee(:,4))
ylabel('CO_2 flux (\mumol m^{-2} s^{-1})')
xlabel('Hour of day')
text(1,3.5,'d)','Fontsize',12)
set(gca,'fontsize',12)
grid on


%% Plot for different years 

YYY=[2017,2018,2019,2020];
ny=length(YYY);
d13CC=nan(24,4,ny);
fisoo=nan(24,4,ny);

for j=1:ny
        
    for i=1:24
    
    d13CC(i,1,j)=nanmean(data1.d13C(HH==i-1 & data1.year==YYY(j)) );% Not necessary to use the filtered version.
    d13CC(i,2,j)=nanstd(data1.d13C(HH==i-1 & data1.year==YYY(j)));
    d13CC(i,3,j)=sum(~isnan((data1.d13C(HH==i-1 & data1.year==YYY(j)))));        
    
    fisoo(i,1,j)=nanmean(data1.wciso(HH==i-1 & data1.year==YYY(j)));
    fisoo(i,2,j)=nanstd(data1.wciso(HH==i-1 & data1.year==YYY(j)));
    fisoo(i,3,j)=sum(~isnan((data1.wciso(HH==i-1 & data1.year==YYY(j)))));   
    
    end
end

fisoo(:,4,:)=fisoo(:,2,:)./sqrt(fisoo(:,3,:));% Standard error
d13CC(:,4,:)=d13CC(:,2,:)./sqrt(d13CC(:,3,:));% Standard error

figure('position',[500,10,1200,400]);
for j=2:ny
subplot(1,ny-1,j-1)
errorbar(1:24,d13CC(:,1,j),d13CC(:,4,j))
ylabel('d13C (‰)')
xlabel('Hour of day')
title(num2str(YYY(j)))
ylim([-16,-11])
grid on
end
sgtitle('d13C (‰)')


figure('position',[500,10,1200,400]);
for j=2:ny
subplot(1,ny-1,j-1)
errorbar(1:24,fisoo(:,1,j),fisoo(:,4,j))
ylabel('Isoflux (‰ \mumol m^{-2} s^{-1})')
xlabel('Hour of day')
title(num2str(YYY(j)))
grid on
end
sgtitle('Isoflux')

%% Plot for different years (Specific dates)

YYY=[2017,2018,2019,2020];
ny=length(YYY);
d13CC=nan(24,4,ny);
fisoo=nan(24,4,ny);
fch44=nan(24,4,ny);

DOY1=150;
DOY2=200;

for j=1:ny
        
    for i=1:24
    
    d13CC(i,1,j)=nanmean(data1.d13C(HH==i-1 & data1.year==YYY(j) & data1.DOY>DOY1 & data1.DOY<DOY2) );% Not necessary to use the filtered version.
    d13CC(i,2,j)=nanstd(data1.d13C(HH==i-1 & data1.year==YYY(j) & data1.DOY>DOY1 & data1.DOY<DOY2));
    d13CC(i,3,j)=sum(~isnan((data1.d13C(HH==i-1 & data1.year==YYY(j) & data1.DOY>DOY1 & data1.DOY<DOY2))));        
    
    fisoo(i,1,j)=nanmean(data1.wciso(HH==i-1 & data1.year==YYY(j) & data1.DOY>DOY1 & data1.DOY<DOY2));
    fisoo(i,2,j)=nanstd(data1.wciso(HH==i-1 & data1.year==YYY(j) & data1.DOY>DOY1 & data1.DOY<DOY2));
    fisoo(i,3,j)=sum(~isnan((data1.wciso(HH==i-1 & data1.year==YYY(j) & data1.DOY>DOY1 & data1.DOY<DOY2))));   

    fch44(i,1,j)=nanmean(data1.wm(HH==i-1 & data1.year==YYY(j) & data1.DOY>DOY1 & data1.DOY<DOY2));
    fch44(i,2,j)=nanstd(data1.wm(HH==i-1 & data1.year==YYY(j) & data1.DOY>DOY1 & data1.DOY<DOY2));
    fch44(i,3,j)=sum(~isnan((data1.wm(HH==i-1 & data1.year==YYY(j) & data1.DOY>DOY1 & data1.DOY<DOY2))));   
    
    end
end

fisoo(:,4,:)=fisoo(:,2,:)./sqrt(fisoo(:,3,:));% Standard error
d13CC(:,4,:)=d13CC(:,2,:)./sqrt(d13CC(:,3,:));% Standard error
fch44(:,4,:)=fch44(:,2,:)./sqrt(fch44(:,3,:));% Standard error
%% Plot

figure('position',[500,10,1200,900]);
for j=2:ny
subplot(3,3,j-1)
errorbar(1:24,d13CC(:,1,j),d13CC(:,4,j))
ylabel('d13C (‰)')
xlabel('Hour of day')
ylim([-16,-11])
grid on
title(['DOY ' num2str(DOY1) ' to ' num2str(DOY2) ' ' num2str(YYY(j))])
end
 
for j=2:ny
subplot(3,3,(j-1)+3)
errorbar(1:24,fisoo(:,1,j),fisoo(:,4,j))
ylabel('Isoflux (‰ \mumol m^{-2} s^{-1})')
xlabel('Hour of day')
grid on
title(['DOY ' num2str(DOY1) ' to ' num2str(DOY2) ' ' num2str(YYY(j))])
end

for j=2:ny
subplot(3,3,(j-1)+6)
errorbar(1:24,fch44(:,1,j),fch44(:,4,j))
ylabel('CH_4 flux (nmol m^{-2} s^{-1})')
xlabel('Hour of day')
grid on
ylim([100,500])
title(['DOY ' num2str(DOY1) ' to ' num2str(DOY2) ' ' num2str(YYY(j))])
end