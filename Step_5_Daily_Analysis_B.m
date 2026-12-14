
clear
load("filtered_data_SW_iso","data1")
addpath(genpath('Q:\Shared drives\ibiomet_lab\common_functions'))
%%%%%%%%%%%%%%%%%%%%
%% DAILY ANALYSIS %%

NIGHT=data1.ze>90;
DAY=data1.ze<90;

%% Calculating the range per night

% create a variable called Night of year (NOY)
n = length(data1.wm);

% Detect transitions from day (0) to night (1)
night_starts = find(diff([0 NIGHT']) == 1); 

% Detect transitions from night (1) to day (0)
night_ends   = find(diff([NIGHT' 0]) == -1); 

% Each night is defined by its start and end
unique_nights = [night_starts' night_ends'];

data1.NOY=nan(length(data1.wm),1);
for i=2:length(unique_nights)
    data1.NOY(night_starts(i):night_ends(i))=round(data1.decday(night_starts(i)),0);
end

nights=unique(round(data1.decday,0));
Nn=length(nights);


%% Keeling plot and daily averages

INTERCEPT=nan(Nn,4);
CONFINT=nan(Nn,4); % confidence intervals for the intercept
R2=nan(Nn,4);
PTIME=NaT(Nn,1);
RANGE=nan(Nn,1);
plotY=0;

FCH4N=nan(Nn,1);
FCO2N=nan(Nn,1);
WCISON=nan(Nn,1);
WCISON_STD=nan(Nn,1);
WTN=nan(Nn,1);
D13CN=nan(Nn,1);
CH4N=nan(Nn,1);
CO2N=nan(Nn,1);
CO2UPSN=nan(Nn,1);
D18ON=nan(Nn,1);
TAN=nan(Nn,1);
PAN=nan(Nn,1);
DCO2N=nan(Nn,1);
DON=nan(Nn,1);
DOTN=nan(Nn,1);
WCISONL0=nan(Nn,1);
JUMPS=nan(Nn,1);

for i=2:Nn
    gix0=data1.NOY==nights(i);
    
    % Removing 2 hour after sunset and 1 hour before sunrise
    gg1=find(gix0==1);
    gix=gix0;
    gix(gg1(1):gg1(1)+3)=0;
    gix(gg1(end-1):gg1(end))=0;
 
    CO2n=data1.CO2(gix);
    d13Cn=data1.d13C(gix);
    CO2_upsn=data1.CO2_ups(gix);
    d13C_upsn=data1.d13c_ups(gix);
    FCH4n=data1.wm(gix);    
    FCO2n=data1.wc(gix); 
    wcison=data1.wciso_corr(gix);
    wcisonL0=data1.wciso_L0_corr(gix);
        wcison(CO2n<0)=nan;
    TAn=data1.TA(gix);
    PAn=data1.PA(gix);
    DCO2n=data1.DissCO2(gix);
    DOTn=data1.DOT(gix);
    DOn=data1.DO(gix);
    CH4n=data1.CH4(gix);
    ptime=data1.plottime(gix);
    pt_start=string(ptime(1));
    pt_end=string(ptime(end));
    PTIME(i)=ptime(1);

    
    RANGE(i)=max(CO2n)-min(CO2n);
    CO2N(i)=mean(CO2n,"omitmissing");
    FCH4N(i)=mean(FCH4n,"omitmissing");
    CH4N(i)=mean(CH4n,"omitmissing");
    FCO2N(i)=mean(FCO2n,"omitmissing");
    WCISON(i)=mean(wcison,"omitmissing");
    WCISON_STD(i)=std(wcison,"omitmissing");
  
    WCISONL0(i)=mean(wcisonL0,"omitmissing");
    WTN(i)=mean(data1.WT(gix),"omitmissing");
    D13CN(i)=mean(data1.d13c_ups(gix),"omitmissing");
    CO2UPSN(i)=mean(CO2_upsn,"omitmissing");
    TAN(i)=mean(TAn,"omitmissing");
    PAN(i)=mean(PAn,"omitmissing");
    DCO2N(i)=mean(DCO2n,"omitmissing");
    DON(i)=mean(DOn,"omitmissing");
    DOTN(i)=mean(DOTn,"omitmissing");
    D18ON(i)=mean(data1.d18o_ups(gix),"omitmissing");

    % if PTIME(i)>=datetime(2019,12,26) && PTIME(i)<=datetime(2019,12,27)
    %      gdfgd
    % end

    if sum(~isnan(d13Cn))>8 && sum(~isnan(CO2_upsn))>8

    co2k=1./CO2_upsn;
    yy=d13Cn;
    zz=TAn;

    % if plotY==1 & intercept<-45    
    % figure('position',[100,100,1000,450]);
    % subplot(1,2,1)    
    % xlabel('CO2 (ppm)')
    % ylabel('\delta13C')
    % title('all data in half hours')
    % end    
    
    [~,intercept,r2,~,~]=regress_plotT(co2k,yy,zz,min(co2k),min(yy)+2,min(yy)+1.7,plotY);
    alpha=0.05;
    diff_data0 = diff(sort(yy));
    jump= max(diff_data0);
    [b,bintr,~] = gmregress(co2k,yy,alpha);
    INTERCEPT(i,1)=intercept;
    INTERCEPT(i,3)=b(1);
    CONFINT(i,1)=bintr(1);
    CONFINT(i,2)=bintr(3);
    R2(i,1)=r2;
    hold off
    
    % Updrafts

    if plotY==1 && intercept<-45 && r2>0.9 && jump<1    
    
    figure
    ylabel('CO2 (ppm)')
    ylabel('\delta13C')
    tf=colorbar;
    tf.Label.String = 'Air Temp (C)'; 
    title('updrafts >5s')
    sgtitle([pt_start pt_end])
    
    end

    co2k2=1./CO2_upsn;
    yy2=d13C_upsn;
    [~,intercept,r2,~,resid]=regress_plotT(co2k2,yy2,zz,min(co2k2),min(yy2)+2,min(yy2)+1.7,plotY);
    [b,bintr,bintjm] = gmregress(co2k2,yy2,alpha);
    INTERCEPT(i,2)=intercept;
    INTERCEPT(i,4)=b(1);
    CONFINT(i,3)=bintr(1);
    CONFINT(i,4)=bintr(3);
    R2(i,2)=r2;
    hold off

 
    % Calculate abrupt jumps in the delta13C series. This accounts for
    % fronts that bring different air masses and lead to gaps in the
    % data for the regression model.
    diff_data = diff(sort(yy2));
    JUMPS(i,1)= max(diff_data);

       if  plotY==1 && intercept<-45 && r2>0.9 && jump<1
            pause
       end


    end 

end 

% Analize Intercept

interc=INTERCEPT(:,4);
interc(R2(:,2)<0.9)=nan;
interc(RANGE<40)=nan;
interc(JUMPS>2)=nan;

mean(interc,"omitmissing")
std(interc,"omitmissing")
sum(~isnan(interc))

rangeCI=CONFINT(:,4)-CONFINT(:,3);

% figure;
% plot(rangeCI,interc,'.')
% xlabel('range confidence interval')
% ylabel('Keeling intercept')
% min(interc)
% 
% figure;
% plot(RANGE,interc,'.')
% xlabel('range CO2')
% ylabel('Keeling intercept')
% 
% figure;
% plot(PTIME,interc,'.')

%% Filter and create interc2

interc=INTERCEPT(:,4);
interc(R2(:,2)<0.95)=nan;
interc(RANGE<40)=nan;
interc(JUMPS>2)=nan;
% interc(interc<-50)=nan;
% interc(interc>-20)=nan;
% interc(WTN<0)=nan;

% Create a gap-filled time series of the values of "interc" where the time
% variable is PTIME

b=PTIME;
b(1)=b(2)-days(1);
a=interc;
a(end)=-45;
tt = timetable(b, a, 'VariableNames', {'a'});
tt2 = fillmissing(tt, 'linear');
interc2=tt2.a;
figure;
plot(PTIME,interc2)

%% Plot Daily Averages (Fig 1)

time1=datetime(2016,06,14);
time2=datetime(2021,11,20);
timeL=datetime(2021,9,20);
timeR=datetime(2016,11,4);

colors = [
    0.27, 0.51, 0.71; % Ocean Blue
    0.33, 0.66, 0.41; % Forest Green
    0.84, 0.65, 0.33; % Golden Sand
    0.69, 0.35, 0.16; % Terracotta
    0.40, 0.40, 0.40; % Light Gray
    0.47, 0.36, 0.51  % Plum
];

% filter
YYY=year(PTIME);
filt=YYY<=2020;

fig = figure;

% Set figure size to 18 cm x 18 cm
fig.Units = 'centimeters';
fig.Position = [5, 5, 18, 16];  % [left, bottom, width, height]

t = tiledlayout(5, 1);
t.TileSpacing = 'compact';  % 'compact', 'tight', or 'none'
t.Padding = 'compact';      % 'compact', 'tight', or 'none'


%subplot(6,1,1)
nexttile
plot(PTIME,WTN,'.','Color',colors(1,:))
grid on
xlim([time1,time2])
ylabel('Water level (cm)')
xticklabels('')
text(timeL,90,'a)')
xline(timeR,'--')
text(timeR,75,'Flooding')

%subplot(6,1,2)
nexttile
plot(PTIME,FCO2N,'.','Color',colors(2,:))
ylim([-5,12])
grid on
xlim([time1,time2])
ylabel('FCO_2 (\mumol m^{-2} s^{-1})')
xticklabels('')
text(timeL,10,'b)')

%subplot(6,1,3)
nexttile
plot(PTIME,FCH4N,'.','Color',colors(3,:))
grid on
xlim([time1,time2])
ylabel('FCH_4 (nmol m^{-2} s^{-1})')
xticklabels('')
text(timeL,560,'c)')

%subplot(6,1,4)
nexttile
plot(PTIME,D13CN,'.','Color',colors(4,:))
grid on
xlim([time1,time2])
ylabel('\delta^{13}C-CO_2 (‰)')
xticklabels('')
ylim([-25,-5])
text(timeL,-9,'d)')

% nexttile
% plot(PTIME,D13CN-mean(D13CN,'omitmissing'),'.','Color',colors(4,:))
% grid on
% xlim([time1,time2])
% ylabel('\delta^{13}C-CO_2 (‰)')
% xticklabels('')
% text(timeL,-9,'d)')

%subplot(6,1,6)
nexttile
errorbar(PTIME,interc,rangeCI,'Color',colors(5,:))
hold on
plot(PTIME,interc,'.','Color',colors(5,:))
grid on
xlim([time1,time2])
ylim([-56,-22])
ylabel('Nighttime \delta_R (‰)')
text(timeL,-27,'e)')

fontsize(gcf,8,'points')
% 
currentFolder = pwd;
filename = fullfile(currentFolder, 'journal_figure_1.pdf');
exportgraphics(fig, filename, 'Resolution', 300) % PDF

%% DOES WCISO MAKE SENSE

figure;
plot(WCISON,interc,'.')

% No, the precision of the instrument is not enough for fluxes

%% Derive oxidation metric on a daily basis

% dr=-25; % delta13C of respired carbon
% 
% Dox=30;% Fractionation factor oxidation
% Dch4=-27;% Fractionation factor for methane production
% dm=dr; % delta13C of organix matter going to methane production
% do=dm+Dch4;%delta13C of methane to be oxidized

A=FCO2N;
G=nan(length(A),33);   
  
dr=-12; % delta13C of respired carbon

Dox=30;% Fractionation factor oxidation
Dch4=-27;% Fractionation factor for methane production
dm=dr; % delta13C of organix matter going to methane production
do=-60.5;%delta13C of methane to be oxidized

elast=[];
for i=1:length(A)

    a=interc2(i);
    b=dr;
    c=(Dch4);
    d=(Dox);
    e=FCO2N(i);
    f=FCH4N(i)/1000;

    if ~isnan(sum([a b c d e f])) && e>0.1 && f>0
    disp(i)

    y=(a-b*e-b*f+d*f)/(c+d-2*b);
    z=y-f;
    x=e-2*y+f;
    alpha=z/y;

    G(i,1)=x;
    G(i,2)=y;
    G(i,3)=z;
    G(i,4)=alpha;

    
    pctStep   = 0.05;   % 10%% perturbation for finite differences
    [~,T_el,outPlus,outMinus,~,x0,y0,z0,alpha0,]=sensitvity(a,b,c,d,e,f,pctStep);
    G(i,5:9)=outPlus;
    G(i,10:14)=outMinus;
    G(i,15:17)=table2array(T_el(5,:));% residuals normalized for b c and d
    G(i,18:20)=table2array(T_el(4,:)); % Elasticity of the alpha parameter
    G(i,21:23)=table2array(T_el(3,:)); % Elasticity of the oxidation (z) parameter
    G(i,24:26)=table2array(T_el(2,:)); % Elasticity of the methane cos (y) parameter
    G(i,27:29)=table2array(T_el(1,:)); % Elasticity of the respiration (x) parameter
    
    G(i,30)=x0;
    G(i,31)=y0;
    G(i,32)=z0;
    G(i,33)=alpha0;
    
    end  

end

save('Optimization_Result_endmem','G','dr','Dox','Dch4','do')

%% load

load('Optimization_Result_v3')
%% Filter and plot



sum(~isnan(G(:,1)))
G(G(:,30)<=0.101,:)=nan;
G(G(:,31)<=0.101,:)=nan;
G(G(:,32)<=0.101,:)=nan;
G(G(:,33)<=0.01,:)=nan;
G(G(:,33)>=0.99,:)=nan;

XX=G(:,30);
YY=G(:,31);
ZZ=G(:,32);
ALPHA=G(:,33);

sum(~isnan(G(:,1)))

% XX=G(:,1);
% YY=G(:,2);
% ZZ=G(:,3);
% ALPHA=G(:,4);


NET_FCO2N=FCO2N;
NET_FCO2N(NET_FCO2N<0)=nan;

b_res=G(:,15);
c_res=G(:,16);
d_res=G(:,17);

%% Histograms

fig=figure('position',[100,100,900,250]);

subplot(1,5,1)
histogram(NET_FCO2N);
title('Net flux (observed)')
xlabel('CO_2 flux (\mumol m^{-2} s^{-1})')
ylabel('count')
grid on

subplot(1,5,2)
histogram(XX);
title('Respiration')
xlabel('CO_2 flux (\mumol m^{-2} s^{-1})')
grid on

subplot(1,5,3)
histogram(YY);
title('Methanogenesis')
xlabel('CO_2 flux (\mumol m^{-2} s^{-1})')
grid on

subplot(1,5,4)
histogram(ZZ);
title('Methane oxidation')
xlabel('CO_2 flux (\mumol m^{-2} s^{-1})')
grid on

subplot(1,5,5)
histogram(ALPHA);
title('Oxidation ratio')
grid on
ALPHA_MEAN=mean(ALPHA,"omitmissing");
xline(ALPHA_MEAN,'--')
text(0.55,80,['mean= ' num2str(round(ALPHA_MEAN,2))])

exportgraphics(fig, 'journal_figure_3.pdf', 'Resolution', 300) % PDF

%% elasticities

alpha_elas_to_b=G(:,18);
alpha_elas_to_c=G(:,19);
alpha_elas_to_d=G(:,20);

z_elas_to_b=G(:,21);
z_elas_to_c=G(:,22);
z_elas_to_d=G(:,23);

y_elas_to_b=G(:,24);
y_elas_to_c=G(:,25);
y_elas_to_d=G(:,26);

x_elas_to_b=G(:,27);
x_elas_to_c=G(:,28);
x_elas_to_d=G(:,29);

%% Table

% Organize data: rows = x,y,z,alpha ; columns = to_b, to_c, to_d
data = { x_elas_to_b,     x_elas_to_c,     x_elas_to_d;
         y_elas_to_b,     y_elas_to_c,     y_elas_to_d;
         z_elas_to_b,     z_elas_to_c,     z_elas_to_d;
         alpha_elas_to_b, alpha_elas_to_c, alpha_elas_to_d };

rowNames = {'x','y','z','alpha'};
colNames = {'a','b','c'};   % rename here if needed (e.g., {'b','c','d'})

% Build table of "mean ± std" strings
nDec = 3;                                  % decimal places
fmt  = ['%.' num2str(nDec) 'f %s %.' num2str(nDec) 'f'];
pm   = char(177);                          % plus/minus symbol

tbl_cell = cell(size(data));
for i = 1:size(data,1)
    for j = 1:size(data,2)
        m = mean(data{i,j}, 'omitnan');
        s = std(data{i,j},  'omitnan');
        tbl_cell{i,j} = sprintf(fmt, m, pm, s);
    end
end

T = cell2table(tbl_cell, 'VariableNames', colNames, 'RowNames', rowNames);
disp(T)

% Export to Excel (include row names as the first column)
writetable(T, 'elas_mean_std_table.xlsx', 'WriteRowNames', true, 'Sheet', 'Summary');
%% Figure
figure;
subplot(4,1,1)
plot(alpha_elas_to_b)
alphaB=mean(alpha_elas_to_b,"omitmissing")
alphaC=mean(alpha_elas_to_c,"omitmissing")
alphaD=mean(alpha_elas_to_d,"omitmissing")

subplot(4,1,2)
plot(z_elas_to_b)
mean(z_elas_to_b,"omitmissing")
std(z_elas_to_b,"omitmissing")
mean(z_elas_to_c,"omitmissing")
mean(z_elas_to_d,"omitmissing")

subplot(4,1,3)
plot(y_elas_to_b)
mean(y_elas_to_b,"omitmissing")
mean(y_elas_to_c,"omitmissing")
mean(y_elas_to_d,"omitmissing")

subplot(4,1,4)
plot(x_elas_to_b)
mean(x_elas_to_b,"omitmissing")
mean(x_elas_to_c,"omitmissing")
mean(x_elas_to_d,"omitmissing") 


%% Checking percentages

NEE_M=XX+YY+ZZ;

figure;
plot(NET_FCO2N,NEE_M,'.')
xlabel('observed')
ylabel('partitioned total')

mean(XX./NET_FCO2N,"omitmissing")
mean(YY./NET_FCO2N,"omitmissing")
mean(ZZ./NET_FCO2N,"omitmissing")



%%

filt=WTN>0 & PTIME>datetime(2017,1,1) & PTIME<datetime(2020,12,1);

% Water level
figure;
subplot(1,4,1)
plot(WTN(filt),XX(filt),'.')
xlabel('Water Temperature (C)')
ylabel('CO2 from respiration')

subplot(1,4,2)
plot(WTN(filt),ALPHA(filt),'.')
xlabel('Water Temperature (C)')
ylabel('Oxidation factor')

subplot(1,4,3)
plot(WTN(filt),ZZ(filt),'.')
xlabel('Water Temperature (C)')
ylabel('CO2 from oxidation')

subplot(1,4,4)
plot(WTN(filt),YY(filt),'.')
xlabel('Water Temperature (C)')
ylabel('CO2 from methanogensis')

% Water temperature

figure;
subplot(1,4,1)
plot(TAN(filt),XX(filt),'.')
xlabel('Water Temperature (C)')
ylabel('CO2 from respiration')

subplot(1,4,2)
plot(TAN(filt),ALPHA(filt),'.')
xlabel('Water Temperature (C)')
ylabel('Oxidation factor')

subplot(1,4,3)
plot(TAN(filt),ZZ(filt),'.')
xlabel('Water Temperature (C)')
ylabel('CO2 from oxidation')

subplot(1,4,4)
plot(TAN(filt),YY(filt),'.')
xlabel('Water Temperature (C)')
ylabel('CO2 from methanogensis')

%% Figure 5 Regressions
% Create figure with specific size in centimeters
fig = figure;

filt=WTN>-100 & PTIME>datetime(2017,1,1) & PTIME<datetime(2020,12,1);
XAN=ones(length(TAN),1);
% Set figure size to 18 cm x 9 cm
fig.Units = 'centimeters';
fig.Position = [5, 5, 20, 6];  % [left, bottom, width, height]

options.fontSize=8;
options.markerSize = 20;
options.colorVar = XAN(filt);
options.colorLabel = 'Air Temp (C)';

t = tiledlayout(1, 4);
t.TileSpacing = 'compact';  % 'compact', 'tight', or 'none'
t.Padding = 'compact';      % 'compact', 'tight', or 'none'

nexttile
options.legendLoc= 'northwest';
flexibleRegression(DOTN(filt),FCH4N(filt),'exponential',options)
ylabel('CH_4 flux (nmol m^{-2} s^{-1})')
xlabel('Water temp (C)')
title('')
text(28,660,'a)')
grid on

nexttile
options.legendLoc= 'southeast';
flexibleRegression(DOTN(filt),D13CN(filt),'linear',options)
title('')
ylabel('\delta13C-CO_2 (‰)')
xlabel('Water temp (C)')
text(28,-10.6,'b)')
grid on

nexttile
options.legendLoc= 'north';
flexibleRegression(DOTN(filt),ALPHA(filt),'linear',options)
ylabel('Oxidation factor (\alpha)')
title('')
xlabel('Water temp (C)')
text(24,0.98,'c)')
grid on

nexttile
flexibleRegression(ALPHA(filt),FCH4N(filt),'linear',options)
xlabel('Oxidation factor (\alpha)')
ylabel('CH_4 flux (nmol m^{-2} s^{-1})')
title('')
grid on
text(0.96,670,'d)')

fontsize(gcf,8,'points')
currentFolder = pwd;
filename = fullfile(currentFolder, 'journal_figure_4.pdf');
exportgraphics(fig, filename, 'Resolution', 300) % PDF
%% More regressions

fig = figure;


filt=WTN>-100 & PTIME>datetime(2017,1,1) & PTIME<datetime(2020,12,1);
XAN=ones(length(TAN),1);
% Set figure size to 18 cm x 9 cm
fig.Units = 'centimeters';
fig.Position = [5, 5, 18, 9];  % [left, bottom, width, height]

options.fontSize=8;
options.markerSize = 20;
options.colorVar = XAN(filt);
options.colorLabel = 'Air Temp (C)';


subplot(2,3,1)
flexibleRegression(FCH4N(filt),ALPHA(filt),'linear',options)
ylabel('Oxidation factor')
xlabel('Water level (cm)')
title('')
text(-55,560,'a)')

subplot(2,3,2)
options.legendLoc= 'south';
flexibleRegression(DON(filt),ZZ(filt),'linear',options)
ylabel('CO2 from oxidation (‰)')
title('')
xlabel('Water level (cm)')
text(-21,-7,'b)')

subplot(2,3,3)
options.legendLoc= 'southeast';
flexibleRegression(TAN(filt),WTN(filt),'linear',options)
title('')
ylabel('\delta13C-CO_2 (‰)')
xlabel('Air temperature')
text(10,-7,'c)')

subplot(2,3,4)
options.legendLoc= 'northeast';
flexibleRegression(FCO2N(filt),ALPHA(filt),'linear',options)
title('')
ylabel('Oxidation factor')
xlabel('Air temp')
text(100,560,'d)')

subplot(2,3,5)
flexibleRegression(TAN(filt),ZZ(filt),'linear',options)
title('')
ylabel('CO_2 from oxidation')
xlabel('Air temp')
text(99.7,-7,'e)')

subplot(2,3,6)
options.legendLoc= 'southwest';
flexibleRegression(nights(filt),D13CN(filt),'linear',options)
title('')
ylabel('\delta13C-CO_2 (‰)')
xlabel('Days since restoration')
text(599,-7,'f)')

% subplot(2,3,6)
% options.legendLoc= 'southwest';
% flexibleRegression(PAN,FCO2N,'linear',options)
% title('')
% ylabel('CO_2 flux (\mumol m-2 s^{-1})')
% xlabel('Pressure (KPa)')


fontsize(gcf,8,'points')

        c = colorbar;
        c.Label.String = options.colorLabel;
        c.Label.FontSize = 8;


%% The winner!!!

filt=WTN>0 & PTIME>datetime(2017,1,1) & PTIME<datetime(2021,12,1);
interc(WTN<0)=nan;
interc(JUMPS>2)=nan;

options.fontSize=11;
options.markerSize = 18;
options.colorVar = XAN(filt);
options.legendLoc='northwest';

fig = figure;
fig.Units = 'centimeters';
fig.Position = [5, 5, 9, 15];  % [left, bottom, width, height]

t = tiledlayout(2, 1);
t.TileSpacing = 'compact';  % 'compact', 'tight', or 'none'
t.Padding = 'compact';      % 'compact', 'tight', or 'none'

nexttile
flexibleRegression(FCH4N(filt),interc(filt),'linear',options)
ylabel('\delta_R(‰)')
xlabel('CH_4 flux (nmol m^{-2} s^{-1})')
title('')
grid on
ylim([-50,-25])
text(160,-28,"Less CH_4 Oxid.")
text(-80,-45,"More CH_4 Oxid.")

% cc=colorbar('northoutside');
% caxis([5,25])
% cc.Label.String = 'Air Temperature (C)';



nexttile
flexibleRegression(ALPHA(filt),FCH4N(filt),'linear',options)
xlabel('Oxidation factor (\alpha)')
ylabel('CH_4 flux (nmol m^{-2} s^{-1})')
fontsize(gcf,8,'points')
title('')
grid on
% 
currentFolder = pwd;
filename = fullfile(currentFolder, 'journal_figure_4.pdf');
exportgraphics(fig, filename, 'Resolution', 300) % PDF


%% Save data 2 with daily averages in each half hour

data2=data1;
nw=length(data1.ustar);
data2.interc=nan(nw,1);
data2.decday2=round(data1.decday);
decdays2=unique(data2.decday2);


for i=2:Nn
    dix=data2.decday2==decdays2(i);
    
    data2.interc(dix)=interc(i);
    data2.interc2(dix)=interc2(i);
end
save("filtered_and_daily_SW","data2")





%% Backup

filt=YYY<=2021;
interc=INTERCEPT(:,2);
interc(R2(:,2)<0.95)=nan;
interc(RANGE<40)=nan;
% interc(interc<-50)=nan;
% interc(interc>-20)=nan;
interc(WTN<0)=nan;
interc(JUMPS>2)=nan;

fig = figure;
fig.Units = 'centimeters';
fig.Position = [5, 5, 9, 9];  % [left, bottom, width, height]

XAN=ones(length(TAN),1);
regress_plotB(interc(filt), WTN(filt),XAN(filt))
xlabel('\delta13C source (‰)')
ylabel('CH_4 flux (nmol m^{-2} s^{-1})')

%% For appendix: The CH4 concentration went up with restoration!
figure;
plot(PTIME,log(CH4N*1000),'.','Color',colors(6,:))
grid on
xlim([time1,time2])
% ylim([-50,-20])
ylabel('CH_4 (log(ppb))')



%%


%% Multiple regression model

% --- 2. Fit multiple regression model ---
X = [TAN,WTN,PAN];
y_true=FCH4N;
mdl = fitlm(X, y_true);

% Predicted values
y_pred = predict(mdl, X);

% --- 3. Compute statistics ---
r2 = mdl.Rsquared.Ordinary;
rmse = sqrt(mean((y_pred - y_true).^2));
mbe = mean(y_pred - y_true);

% --- 4. Display results ---
disp('=== Multiple Regression Results ===');
disp(mdl);
fprintf('R²   = %.3f\n', r2);
fprintf('RMSE = %.3f\n', rmse);
fprintf('MBE  = %.3f\n', mbe);



% --- 6. Scatter plot: predicted vs observed ---
figure;
scatter(y_true, y_pred, 60, 'filled');
hold on;
plot([min(y_true) max(y_true)], [min(y_true) max(y_true)], 'k--', 'LineWidth', 1.2);
xlabel('CH4 flux (nmol m^{-2} s^{-1})');
ylabel('Predicted CH_4 flux (nmol m^{-2} s^{-1})');
title(sprintf('Generalized linear model (Temp and Water Level) (R² = %.2f)', r2));
grid on;
axis equal;
set(gca, 'FontSize', 12);




%% YEARLY AVERAGES

years=2016:2020;
nyears=length(years);

WCDN=nan(5,4,3);
FCO2=nan(5,4,3);
FCH4=nan(5,4,3);

for j=1:3

    WC_L0_N=data1.wciso_L0_corr ;    
    fco2f=data.wc;
    fch4f=data.wm;
    
    if j==2 % daytime
    WC_L0_N(DN==0)=nan;
    fco2f(DN==0)=nan;
    fch4f(DN==0)=nan;
    
    elseif j==3 % nighttime
    
    WC_L0_N(DN==1)=nan;
    fco2f(DN==1)=nan;
    fch4f(DN==1)=nan;
    
    end

for i=1:nyears
    WCDN(i,1,j)=mean(WC_L0_N(data1.year==years(i)),"omitmissing");
    WCDN(i,2,j)=std(WC_L0_N(data1.year==years(i)),"omitmissing");
    WCDN(i,3,j)=sum(~isnan(WC_L0_N(data1.year==years(i))),"omitmissing");
    FCO2(i,1,j)=mean(fco2f(data1.year==years(i)),"omitmissing");
    FCO2(i,2,j)=std(fco2f(data1.year==years(i)),"omitmissing");
    FCO2(i,3,j)=sum(~isnan(fco2f(data1.year==years(i))),"omitmissing");
    FCH4(i,1,j)=mean(fch4f(data1.year==years(i)),"omitmissing");
    FCH4(i,2,j)=std(fch4f(data1.year==years(i)),"omitmissing");
    FCH4(i,3,j)=sum(~isnan(fch4f(data1.year==years(i))),"omitmissing");
end
end

WCDN(:,4,:)=WCDN(:,2,:)./sqrt(WCDN(:,3,:));
FCO2(:,4,:)=FCO2(:,2,:)./sqrt(FCO2(:,3,:));
FCH4(:,4,:)=FCH4(:,2,:)./sqrt(FCH4(:,3,:));

%% PLOT
% All

figure('Position',[100,0,1000,900]);
subplot(3,3,1)
xx=2016:2020;
bar(xx,WCDN(:,1,1));
hold on
errorbar(xx,WCDN(:,1,1),WCDN(:,4,1),'.k')
ylabel('Isoforcing (‰ m s^{-1})')
title('Isoforcing (all)')
ylim([-1.6e-3,1.6e-3])

subplot(3,3,2)
bar(xx,FCO2(:,1,1))
hold on
errorbar(xx,FCO2(:,1,1),FCO2(:,4,1),'.k')
ylabel(('CO_2 flux (\mumol m^{-2} s^{-1})'))
title('CO_2 flux (all)')

subplot(3,3,3)
bar(xx,FCH4(:,1,1))
hold on
errorbar(xx,FCH4(:,1,1),FCH4(:,4,1),'.k')
ylabel(('CH_4 flux (nmol m^{-2} s^{-1})'))
title('CH_4 flux (all)')

% Daytime
subplot(3,3,4)
bar(xx,WCDN(:,1,2));
hold on
errorbar(xx,WCDN(:,1,2),WCDN(:,4,2),'.k')
%ylabel('$\overline{w'' \delta''}$', 'Interpreter', 'latex','Fontsize',14)
ylabel('Isoforcing (‰ m s^{-1})')
title('Isoforcing (daytime)')
ylim([-1.6e-3,1.6e-3])

subplot(3,3,5)
bar(xx,FCO2(:,1,2))
hold on
errorbar(xx,FCO2(:,1,2),FCO2(:,4,2),'.k')
ylabel(('CO_2 flux (\mumol m^{-2} s^{-1})'))
title('CO_2 flux (daytime)')

subplot(3,3,6)
bar(xx,FCH4(:,1,2))
hold on
errorbar(xx,FCH4(:,1,2),FCH4(:,4,2),'.k')
ylabel(('CH_4 flux (nmol m^{-2} s^{-1})'))
title('CH_4 flux (daytime')

% Nighttime
subplot(3,3,7)
bar(xx,WCDN(:,1,3));
hold on
errorbar(xx,WCDN(:,1,3),WCDN(:,4,3),'.k')
ylabel('Isoforcing (‰ m s^{-1})')
%ylabel('$\overline{w'' \delta''}$', 'Interpreter', 'latex','Fontsize',14)
title('Isoforcing (nighttime)')
ylim([-1.6e-3,1.6e-3])

subplot(3,3,8)
bar(xx,FCO2(:,1,3))
hold on
errorbar(xx,FCO2(:,1,3),FCO2(:,4,3),'.k')
ylabel(('CO_2 flux (\mumol m^{-2} s^{-1})'))
title('CO_2 flux (nighttime)')

subplot(3,3,9)
bar(xx,FCH4(:,1,3))
hold on
errorbar(xx,FCH4(:,1,3),FCH4(:,4,3),'.k')
ylabel(('CH_4 flux (nmol m^{-2} s^{-1})'))
title('CH_4 flux (nighttime)')

%% All and Nighttime

fig = figure;

% Set figure size to 18 cm x 9 cm
fig.Units = 'centimeters';
fig.Position = [5, 5, 10, 12];  % [left, bottom, width, height]

t = tiledlayout(3, 2);
t.TileSpacing = 'tight';  % 'compact', 'tight', or 'none'
t.Padding = 'loose';      % 'compact', 'tight', or 'none'

nexttile
xx=2016:2020;
bar(xx,WCDN(:,1,1));
hold on
errorbar(xx,WCDN(:,1,1),WCDN(:,4,1),'.k')
ylabel('Isoforcing (‰ m s^{-1})(x10^{-3})')
title('Data')
ylim([-2e-3,1.0e-3])
xticklabels('')
text(2020.5,0.9e-3,'a)')


nexttile
bar(xx,WCDN(:,1,3));
hold on
errorbar(xx,WCDN(:,1,3),WCDN(:,4,3),'.k')
title('Nighttime')
ylim([-2e-3,1.0e-3])
xticklabels('')
text(2020.5,0.9e-3,'b)')

nexttile
bar(xx,FCO2(:,1,1))
hold on
errorbar(xx,FCO2(:,1,1),FCO2(:,4,1),'.k')
ylabel(('CO_2 flux (\mumol m^{-2} s^{-1})'))
xticklabels('')
text(2020.5,0.85,'c)')

nexttile
bar(xx,FCO2(:,1,3))
hold on
errorbar(xx,FCO2(:,1,3),FCO2(:,4,3),'.k')
xticklabels('')
text(2020.5,7.5,'d)')

nexttile
bar(xx,FCH4(:,1,1))
hold on
errorbar(xx,FCH4(:,1,1),FCH4(:,4,1),'.k')
ylabel(('CH_4 flux (nmol m^{-2} s^{-1})'))
text(2020.5,190,'e)')

nexttile
bar(xx,FCH4(:,1,3))
hold on
errorbar(xx,FCH4(:,1,3),FCH4(:,4,3),'.k')
text(2020.5,190,'f)')

fontsize(gcf,8,'points')


exportgraphics(fig, 'journal_figure2.pdf', 'Resolution', 300) % PDF
%% Yearly analysis on daily averages

ti1=datetime(2018,01,01);
ti2=datetime(2019,01,01);
ti3=datetime(2020,01,01);
ti4=datetime(2021,01,01);

FCN=nan(5,4);
FCN(1,1)=mean(FCO2N(PTIME<ti1),"omitmissing");
FCN(2,1)=mean(FCO2N(PTIME>ti1 & PTIME<ti2),"omitmissing");
FCN(3,1)=mean(FCO2N(PTIME>ti2 & PTIME<ti3),"omitmissing");
FCN(4,1)=mean(FCO2N(PTIME>ti3 & PTIME<ti4),"omitmissing");
FCN(5,1)=mean(FCO2N(PTIME>ti4),"omitmissing");

FCN(1,2)=std(FCO2N(PTIME<ti1),"omitmissing");
FCN(2,2)=std(FCO2N(PTIME>ti1 & PTIME<ti2),"omitmissing");
FCN(3,2)=std(FCO2N(PTIME>ti2 & PTIME<ti3),"omitmissing");
FCN(4,2)=std(FCO2N(PTIME>ti3 & PTIME<ti4),"omitmissing");
FCN(5,2)=std(FCO2N(PTIME>ti4),"omitmissing");

FCN(1,3)=std(FCO2N(PTIME<ti1),"omitmissing");
FCN(2,3)=std(FCO2N(PTIME>ti1 & PTIME<ti2),"omitmissing");
FCN(3,3)=std(FCO2N(PTIME>ti2 & PTIME<ti3),"omitmissing");
FCN(4,3)=std(FCO2N(PTIME>ti3 & PTIME<ti4),"omitmissing");
FCN(5,3)=std(FCO2N(PTIME>ti4),"omitmissing");

%% Correlations
D18ON(D18ON<-5)=nan;

figure;
subplot(4,2,1)
regress_plotB(FCO2N,interc,RANGE)
title('CO_2 flux' )

subplot(4,2,2)
regress_plotB(FCH4N,interc,RANGE)
title('Methane Flux')

subplot(4,2,3)
regress_plotB(FCO2N, WCISON,RANGE)
title('isoflux vs CO_2 flux' )

subplot(4,2,4)
regress_plotB(FCH4N, WCISON,RANGE)
title('Isoflux vs FCH4')

subplot(4,2,5)
regress_plotB(CH4N, D13CN,RANGE)
title('CH4 conc vs Delta13 C' )

subplot(4,2,6)
regress_plotB(CO2N, D13CN,RANGE)
title('CO2 conc vs delta13C')

subplot(4,2,7)
regress_plotB(FCO2N, D13CN,RANGE)
title('CO2 flux vs delta13C')


subplot(4,2,8)
regress_plotB(FCH4N, D13CN,RANGE)
title('Methane flux vs delta13C')


figure;
regress_plotB(WTN, WCISONL0,RANGE)
title('Water level vs isoflux')



%% PBL stuff


















%%%%% OLD BUT MAYBE USEFUL %%%%%%

%% Relationships d13C against Flux

time1=datetime(2019,01,213);
time2=datetime(2019,01,243);

figure;
xx=data1.wc(plottime>time1 & plottime<time2);
xx2=data1.wm(plottime>time1 & plottime<time2);
yy=data1.d13C(plottime>time1 & plottime<time2);
tt=data1.TA(plottime>time1 & plottime<time2);

subplot(2,2,1)
regress_plot(xx,yy,tt,0.14,-13,-14)
ylabel('delta 13C')
xlabel('CO2 flux')
subplot(2,2,2)
regress_plot(xx2,yy,tt,25,-13,-14)
xlabel('CH4 flux')

pos3=[0.32,0.12,0.34,0.34];
subplot('Position',pos3)
regress_plot(xx,xx2,tt,0.1,28,26)
xlabel('CO2 flux')
ylabel('CH4 flux')


%% wc iso vs fluxes
wciso=data1.wciso;
wciso(data1.year<2019)=nan;
figure('position',[10,10,800,400]);
subplot(1,2,1)
regress_plot(data1.wc,wciso,data1.H,1,1000,2);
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
regress_plot(data1.wc(NIGHT),wciso(NIGHT),data1.H(NIGHT),1,1000,2);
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
regress_plot(data1.wm,wc13,data1.H,1,1.1,2);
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

