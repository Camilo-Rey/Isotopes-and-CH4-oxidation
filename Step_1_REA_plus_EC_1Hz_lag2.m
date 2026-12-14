% Code to calculate isotope fluxes using relaxed eddy accumulation
% By Camilo Rey-Sanchez

%% load data
clear all
filedir='B:\Sherman_Wetland\LGR\LGR Daily Mat\LGR Daily Mat\';
files=dir('B:\Sherman_Wetland\LGR\LGR Daily Mat\LGR Daily Mat\LGR*');
SavePlots='B:\Sherman_Wetland\LGR\Denoise_plots\';

hfgh
plotYN=0;

FC_RAC=[];
FQ_RAC=[];
ISO13C_RAC=[];
ISO18O_RAC=[];
LAG_CQ=[];
d13C=[];
d18O=[];
D13C_LEN=[];
C_LGR=[];
C_LGR_STD=[];
D_C13_STD=[];
D_O18_STD=[];
Cd13C_STD=[];

VDATE=[];
WC_1hz=[];
WQ_1hz=[];
WC_13=[];
WC_ISO=[];
WC_ISO_A=[];
W_D13=[];

STATIO_WC=[];
STATIO_CO=[];
STATIO_WC13=[];
STATIO_C13=[];
STATIO_WCD13C=[];
STATIO_WCD13C_A=[];

C13_DOWN=[];
C13_UP=[];
d13C_DOWN=[];
d13C_UP=[];
D_O18_UPS=[];
D_C13_UPS=[];
C_UPS=[];
YSUM=[];
RANGEC=[];

tt1=(1:86400)';

for j=1:length(files)% 516? %720

fname=files(j).name;
disp (['working on ' fname])
load([filedir fname])
YR=fname(7:10);yr=str2double(YR);
DOY=fname(12:14);doy=str2double(DOY);
ptimeday=datetime(yr,01,doy)+days(1/86400:1/86400:1)';


D13C_VPDB_CO2(D13C_VPDB_CO2<-30)=nan;
CO2_ppm(CO2_ppm<300)=nan;

% Plot to check temperature-drive noise

% figure;plot(ptimeday,D13C_VPDB_CO2);
% ylabel('\delta 13 C (part per thousand)')
% grid on
% yyaxis right
% plot(ptimeday,GasT_C);hold on
% ylabel('GasT C')
% grid on
% 
% figure;plot(ptimeday,D18O_VPDB_CO2);
% ylabel('\delta 18 O (part per thousand)')
% grid on
% yyaxis right
% plot(ptimeday,AmbT_C);hold on
% ylabel('GasT C')
% grid on
% 
% 
% figure;plot(AmbT_C,GasT_C,'.')
%% Remove temperature noise
fs = 1; % Hz
y    = D13C_VPDB_CO2;
temp = AmbT_C;
N    = length(temp);

% y and temp are your Nx1 vectors (may include NaNs)
[y_denoised, yhat, mdl] = remove_temp_driven_noise(y, temp, fs, ...
    'CoarseDt', 20, ...                 % 1 value per minute
    'MaxLagMin', 10, ...                % allow up to 60 min lag
    'Lambda', 10);                      % modest ridge

y2    = D18O_VPDB_CO2;
[y_denoised2, yhat2, mdl2] = remove_temp_driven_noise(y2, temp, fs, ...
    'CoarseDt', 20, ...                 % 1 value per minute
    'MaxLagMin', 10, ...                % allow up to 60 min lag
    'Lambda', 10);                      % modest ridge

% --- Plots ---
% Check mean preservation:
% fprintf('Mean(y) = %.6f | Mean(y_clean) = %.6f\n', mean(y,'omitnan'), mean(y_clean,'omitnan'));
% 
% f = figure('Visible','off','Position',[100,100,1200,800]);
% subplot(3,2,1)
% plot(y,'b'); title('Original Time Series \delta13C-CO2');
% subplot(3,2,3)
% plot(yhat,'r'); title('Fitted Cyclic Component (25 min)');
% subplot(3,2,5)
% plot(y_clean,'k'); title('Denoised (Mean Preserved)');
% sgtitle([YR ', DOY ' DOY])
% 
% 
% subplot(3,2,2)
% plot(y2,'b'); title('Original Time Series \delta18O-CO2');
% subplot(3,2,4)
% plot(yhat2,'r'); title('Fitted Cyclic Component (25 min)');
% subplot(3,2,6)
% plot(y_clean2,'k'); title('Denoised (Mean Preserved)');
% sgtitle([YR ', DOY ' DOY])
% saveas(f,[SavePlots, fname, '.png'])

%% Align datasets

% Molar density from Licor to ppm
R=8.314462;% m3 Pa K-1 mol-1
T_K=T+273.15;
GasP_Pa=GasP_torr*133.322;
GasT_K=GasT_C+273.15;
Pco2=C.*R.*T_K./1000; % Pa
CO2_ppm_L=Pco2./(1000*Pli7700)*1000000;% umol/mol (ppm)
 % figure;plot(ptimeday,[CO2_ppm,CO2_ppm_L])

% Previously calculated and curated lag 
load('daily_lag','lag3')

lagTime=lag3(j);
t_shifted = tt1 - lagTime;  % subtract lag to realign with x
CO2_ppm_aligned = interp1(t_shifted,CO2_ppm, tt1, 'linear', nan);
d13c_aligned_input = interp1(t_shifted,y_denoised, tt1, 'linear', nan);
d13c_aligned_w_noise = interp1(t_shifted,D13C_VPDB_CO2, tt1, 'linear', nan);
d18o_aligned_input = interp1(t_shifted,y_denoised2, tt1, 'linear', nan);


% figure;plot(ptimeday,[CO2_ppm_L,CO2_ppm_aligned])
y_clean=d13c_aligned_input;
y_clean2=d18o_aligned_input ;

%% some data proc

% Mole fraction from LGR to mol density
Pco2_in=CO2_ppm_aligned/1000000.*Pli7700*1000;%Pa
Cmmol=Pco2_in./(R.*T_K)*1000;% mmol m-3

% figure;plot(ptimeday,[C,Cmmol])

C13ratio=0.0112372.*((y_clean./1000)+1);% C13/C12 ratio % 0.0112372 Is the standard 12c/13c ratio

C_D13C_B=y_clean.*Cmmol; % delta 13 c times C (in mmol m-3) (denoised)
C_D13C_0=d13c_aligned_w_noise.*Cmmol; % delta 13 c times C (in mmol m-3) (with noise)

C_D18O=y_clean2.*Cmmol; % delta 18O times C(in mmol m-3)

%% Some plots

if plotYN==1
figure;
subplot(3,1,1)
plot(C);title('CO2 molar density *(mmol m-3')
subplot(3,1,2)
plot(W);title('vertical wind speed (m/s)')
subplot(3,1,3)
plot(Q);title('Water vapor molar density (mmol m-3)')



% C13/C12 ratio with respect to the C13/C12 ratio of Vienna Pee Dee
% Belenmnite
figure;plot(ptimeday,y_clean);
ylabel('\delta 13 C (part per thousand)')
grid on
yyaxis right
plot(ptimeday,CO2_ppm_aligned)
ylabel('CO2 (ppm)')

figure;plot(ptimeday,W)
grid on
ylabel('W (m/s)')

figure;plot(ptimeday,Cmmol)
ylabel('CO2 (mmol m-3) LGR')
yyaxis right
plot(ptimeday,C)
ylabel('CO2 (mmol m-3) Licor')

% 13C  alone
figure;plot(C13ratio)
ylabel('C13/C12 ratio')
yline(0.0112372,'--');
legend('site ratio','VPDB ratio')
C_C13=C13ratio.*C;
figure;plot(C_C13)
figure;plot(C_C13,C,'.');title('the pattern of C13 and C are the same')

% C times d18 O
figure;plot(ptimeday,C_D18O)

end

%% Separate in half hours

nw=48;% Number of windows in a day
npts=60*30; % Number of points per half hour

SIGMAW=nan(nw,1);
d13C_len=nan(nw,1);
CUP=nan(nw,1);
CDOWN=nan(nw,1);
QUP=nan(nw,1);
QDOWN=nan(nw,1);
C_D13CUP=nan(nw,1);
C_D13CDOWN=nan(nw,1);
C13RUP=nan(nw,1);
C13RDOWN=nan(nw,1);
Q_D18OUP=nan(nw,1);
Q_D18ODOWN=nan(nw,1);
C13_up=nan(nw,1);
C13_down=nan(nw,1);
d13C_up=nan(nw,1);
d13C_down=nan(nw,1);
LAG_cq=nan(nw,1);

D_C13=nan(nw,1);
D_O18=nan(nw,1);
C_lgr=nan(nw,1);

D_C13_std=nan(nw,1);
D_O18_std=nan(nw,1);
Cd13c_std=nan(nw,1);
C_lgr_std=nan(nw,1);

D_C13_ups=nan(nw,1);
D_O18_ups=nan(nw,1);
C_ups=nan(nw,1);
Y_Sum=nan(nw,1);

WC=nan(nw,1);
WQ=nan(nw,1);

WC13=nan(nw,1);
WQ13=nan(nw,1);

WC13iso=nan(nw,1);
WQ13iso=nan(nw,1);
WC13iso_A=nan(nw,1);
WD13=nan(nw,1);

statio_wc=nan(nw,1);
statio_co=nan(nw,1);
statio_wc13=nan(nw,1);
statio_c13=nan(nw,1);
statio_wcd13c=nan(nw,1);
statio_cd13c=nan(nw,1);  
statio_wcd13c_A=nan(nw,1);
statio_cd13c_A=nan(nw,1);

addpath(genpath('Q:\My Drive\FluxProcess\eddycovariancegeneral\'))
for i=1:nw
    ix=(1+(i-1)*npts:npts*i)';   % index
    
    w0=W(ix);% vertical wind before rotation
    c0=Cmmol(ix);% co2 molar density (mmol m-3)    
    dd_C13=y_clean(ix);% delta 13C-CO2    
    dd_O18=y_clean2(ix);  
    c13R=C13ratio(ix);    
    cd13c=C_D13C_B(ix); % delta 13 c times C (in mmol m-3) (denoised)   
    cd13c_0=C_D13C_0(ix); % original delta 13 c times C (in mmol m-3) (with noise)


         % Move to next averaging window if there is not enough data
        if sum(~isnan(dd_C13+w0)) < 0.6*1800 % minimum 60% of data
            continue
        end
    
    % lags            
    [lag_cq,~] = GetLag(w0,c0,[-10 10],0,0);
    LAG_cq(i) = lag_cq; % save lag in seconds 
    use=ix;
    NN=86400;
    use_cd = ix-lag_cq;

            if use_cd(1) < 1 
                dd_C13 = [NaN(abs(use_cd(1))+1,1); y_clean(use(1:(end-(abs(use_cd(1))+1))))];
                c0 = [NaN(abs(use_cd(1))+1,1); Cmmol(use(1:(end-(abs(use_cd(1))+1))))];
                c13R = [NaN(abs(use_cd(1))+1,1); C13ratio(use(1:(end-(abs(use_cd(1))+1))))];
                cd13c = [NaN(abs(use_cd(1))+1,1); C_D13C_B(use(1:(end-(abs(use_cd(1))+1))))];
                cd13c_0 = [NaN(abs(use_cd(1))+1,1); C_D13C_0(use(1:(end-(abs(use_cd(1))+1))))];
            elseif use_cd(end) > NN
                dd_C13 = [y_clean(use_cd(1):NN);NaN(use_cd(end)-NN,1)];
                c0 = [Cmmol(use_cd(1):NN);NaN(use_cd(end)-NN,1)];
                c13R = [C13ratio(use_cd(1):NN);NaN(use_cd(end)-NN,1)];
                cd13c = [C_D13C_B(use_cd(1):NN);NaN(use_cd(end)-NN,1)];
                cd13c_0 = [C_D13C_0(use_cd(1):NN);NaN(use_cd(end)-NN,1)];
            else
                dd_C13 = y_clean(use_cd);
                c0 = Cmmol(use_cd);
                c13R = C13ratio(use_cd);
                cd13c = C_D13C_B(use_cd);
                cd13c_0 = C_D13C_0(use_cd);
            end

    %figure;plot(dd_C13);
    c13=c0.*c13R;% (mmol m-3)
    c13mean=nanmean(c13);
    cd13c_mean=nanmean(cd13c); % delta 13 c times C (in mmol m-3)      
    cd13c_mean_A=nanmean(cd13c_0); % delta 13 c times C (in mmol m-3)  
    dd_13_mean=mean(dd_C13,"omitmissing");
     
    
    % Coordinate rotation
    %2D-rotate the coordinate system in the window
    [u,v,w,WD,~,alpha]=coorrot(-U(ix),V(ix),W(ix),0);


    % updrafts sustained for more than 5 seconds
    X=w>0.05;
    d = [true; diff(X) ~= 0; true];  % TRUE if values change
    n = diff(find(d));               % Number of repetitions
    Y = repelem(n, n);
    Y(X==0)=nan;% remove downdrafts
    Ysum=sum(Y>=5);
 
    % Regular Eddy Covariance
    cmean=nanmean(c0);    
    wc=nanmean(w.*(c0-cmean)); % w is already w prime because the meanw=0       
    wc13=nanmean(w.*(c13-c13mean));     
    wc13iso=nanmean(w.*(cd13c-cd13c_mean));
    wc13iso_A=nanmean(w.*(cd13c_0-cd13c_mean_A));
    wd13=mean(w.*(dd_C13-dd_13_mean),"omitmissing");

    % stationarity
    nstat=5;

    [AA,~,BB,~,~] = stationarity(w,(c0-cmean),nstat,[],[]);
    statio_wc(i)=AA;
    statio_co(i)=BB;

    [AA,~,BB,~,~] = stationarity(w,(c13-c13mean),nstat,[],[]);
    statio_wc13(i)=AA;
    statio_c13(i)=BB;

    [AA,~,BB,~,~] = stationarity(w,(cd13c-cd13c_mean),nstat,[],[]);
    statio_wcd13c(i)=AA;
    statio_cd13c(i)=BB;

    [AA,~,BB,~,~] = stationarity(w,(cd13c_0-cd13c_mean_A),nstat,[],[]);
    statio_wcd13c_A(i)=AA;
    statio_cd13c_A(i)=BB;
    

    % Relaxed Eddy Accumulation
    % half hourly means
    SIGMAW(i)=std(w);
    d13C_len(i)=sum(~isnan(dd_C13))/length(dd_C13);
    % updrafts
    wupix= w>0;% w up index
    CUP(i)=nanmean(c0(wupix));
    C_D13CUP(i)=nanmean(cd13c(wupix));    
    C13_up(i)=nanmean(c13(wupix));
    d13C_up(i)=nanmean(dd_C13(wupix));
            
    % downdrafts
    wdownix=w<=0;
    CDOWN(i)=nanmean(c0(wdownix));
    C_D13CDOWN(i)=nanmean(cd13c(wdownix));    
    C13_down(i)=nanmean(c13(wdownix));
    d13C_down(i)=nanmean(dd_C13(wdownix));

    %% Means

    C_lgr(i)=mean(c0,"omitmissing"); %mean    
    D_C13(i)=mean(dd_C13,"omitmissing");
    D_O18(i)=mean(dd_O18,"omitmissing");

    C_lgr_std(i)=std(c0,"omitmissing");
    D_C13_std(i)=std(dd_C13,"omitmissing");
    D_O18_std(i)=std(dd_O18,"omitmissing");
    Cd13c_std(i)=std(cd13c,"omitmissing"); % delta 13 c times C (in mmol m-3) 

    WC(i)=wc;
    WC13(i)=wc13;
    WC13iso(i)=wc13iso; 
    WC13iso_A(i)=wc13iso_A;
    WD13(i)=wd13;
    
    % Sustained updrafts
    D_C13_ups(i)=nanmean(dd_C13(Y>=5));% Calculate average when the updrafts are sustained for more than 5 secs
    D_O18_ups(i)=nanmean(dd_O18(Y>=5));
    C_ups(i)=nanmean(c0(Y>=5));
    Y_Sum(i)=Ysum;
   

end

%% Calculate fluxes

%figure;plot(SIGMAW);title('sigma w (m/s)')

beta=0.55;
FCrac= beta.*SIGMAW.*(CUP-CDOWN)*1000; % FC relaxed eddy accumulation (umol m-2 s-1)
ISO13Crac=beta.*SIGMAW.*(C_D13CUP-C_D13CDOWN)*1000; % Isoflux relaxed eddy accumulation (umol m-2 s-1 parts per thousand)

if plotYN==1
    
figure('position',[100,20,800,1000]);
subplot(2,1,1)
plot(FCrac);title('CO2 flux relaxed eddy accumulation')
ylabel(' FC (umol m-2 s-1)')

subplot(2,1,2)
plot(ISO13Crac);title('Isoflux d13C relaxed eddy accumulation')
ylabel(' Isoflux d13C (umol m-2 s-1 ppt)')

end

yy=ones(nw,1)*yr;
dd=ones(nw,1)*doy;
hh=floor((0.5:0.5:24)');
mm=repmat([30;0],24,1);
Vdate=datetime(yy,1,dd,hh,mm,00);

FC_RAC=[FC_RAC;FCrac];
ISO13C_RAC=[ISO13C_RAC;ISO13Crac];
VDATE=[VDATE;Vdate];
d13C=[d13C;D_C13];
d18O=[d18O;D_O18];
D13C_LEN=[D13C_LEN;d13C_len];
C_LGR=[C_LGR;C_lgr];
C_LGR_STD=[C_LGR_STD;C_lgr_std];
D_C13_STD=[D_C13_STD;D_C13_std];
D_018_STD=[D_O18_STD;D_O18_std];
Cd13C_STD=[Cd13C_STD;Cd13c_std];


WC_1hz=[WC_1hz;WC];
WC_13=[WC_13;WC13];
WC_ISO=[WC_ISO;WC13iso];
WC_ISO_A=[WC_ISO_A;WC13iso];
W_D13=[W_D13;WD13];


C13_DOWN=[C13_DOWN;C13_down];
C13_UP=[C13_UP;C13_up];
d13C_DOWN=[d13C_DOWN;d13C_down];
d13C_UP=[d13C_UP;d13C_up];
LAG_CQ=[LAG_CQ;LAG_cq];

STATIO_WC=[STATIO_WC;statio_wc];
STATIO_CO=[STATIO_CO;statio_co];
STATIO_WC13=[STATIO_WC13;statio_wc13];
STATIO_C13=[STATIO_C13;statio_c13];
STATIO_WCD13C=[STATIO_WCD13C;statio_wcd13c];
STATIO_WCD13C_A=[STATIO_WCD13C_A;statio_wcd13c_A];

D_O18_UPS=[D_O18_UPS;D_O18_ups];
D_C13_UPS=[D_C13_UPS;D_C13_ups];
C_UPS=[C_UPS;C_ups];
YSUM=[YSUM;Y_Sum];



%% get daily vector of CO2 variation
RangeC=repmat(max(C_ups(1:14))-min(C_ups((1:14))),48,1);
RANGEC=[RANGEC;RangeC];


clear vars FCrac FQrac ISO13Crac ISO18Orac

end


save('SW_isofluxes_RAC_EC_1Hz_Denoised_Aligned2','FC_RAC','FQ_RAC','ISO13C_RAC','ISO18O_RAC',...,
    'd13C','d18O','WC_1hz','WQ_1hz','WC_13','WC_ISO','WC_ISO_A',...,
    'VDATE','C13_DOWN','C13_UP','d13C_DOWN','d13C_UP','STATIO_WC','STATIO_CO','STATIO_WC13',...
    'STATIO_C13','STATIO_WCD13C','STATIO_WCD13C_A','D_O18_UPS','D_C13_UPS','C_UPS','RANGEC','YSUM',...
    'C_LGR','C_LGR_STD','D_C13_STD','D_018_STD','Cd13C_STD','D13C_LEN','LAG_CQ','W_D13')

%% Start here if fluxes have been calculated already

%load('SW_isofluxes_RAC_EC_1Hz_Denoised_Aligned2.mat')

figure('position',[100,20,800,600]);
subplot(2,1,1);
plot(VDATE,FC_RAC);ylabel('CO2 flux RAC (umol m-2 s-1)')
subplot(2,1,2)
plot(VDATE,ISO13C_RAC);ylabel('Isoflux d13C (umol m-2 s-1 ppt)')

% Plot d13C and d18O
figure('position',[100,20,800,600]);
subplot(2,1,1);
plot(VDATE,d13C);ylabel('\delta^{13}C (‰)')
subplot(2,1,2)
plot(VDATE,d18O);ylabel('\delta^{18}O (‰)')

%% Compare to SW data

VMdate=datenum(VDATE);

BADM.filename='D:\Sherman_Wetland\SW_2016145to2021245_L2';    
load(BADM.filename, 'data','Metdata');
plottime=datetime(datevec(data.Mdate));

[mix,dix]=intersect(data.Mdate,VMdate);

data.FC_RAC=nan(length(data.Mdate),1);
data.ISO13C_RAC=nan(length(data.Mdate),1);
data.d13C=nan(length(data.Mdate),1);
data.d18O=nan(length(data.Mdate),1);
data.d13C_len=nan(length(data.Mdate),1);

data.C_LGR=nan(length(data.Mdate),1);
data.C_LGR_STD=nan(length(data.Mdate),1);
data.D_C13_STD=nan(length(data.Mdate),1);
data.D_018_STD=nan(length(data.Mdate),1);
data.CD13C_STD=nan(length(data.Mdate),1);

data.wc_1hz=nan(length(data.Mdate),1);
data.wc13=nan(length(data.Mdate),1);
data.wciso=nan(length(data.Mdate),1);
data.wciso_A=nan(length(data.Mdate),1);
data.w_d13=nan(length(data.Mdate),1);
data.c13_down=nan(length(data.Mdate),1);
data.c13_up=nan(length(data.Mdate),1);
data.d13c_up=nan(length(data.Mdate),1);
data.d13c_down=nan(length(data.Mdate),1);
data.d18o_ups=nan(length(data.Mdate),1);
data.d13c_ups=nan(length(data.Mdate),1);
data.c_ups=nan(length(data.Mdate),1);
data.rangec=nan(length(data.Mdate),1);
data.Ysum=nan(length(data.Mdate),1);
data.statio_wc=nan(length(data.Mdate),1);
data.statio_co=nan(length(data.Mdate),1);
data.statio_wc13=nan(length(data.Mdate),1);
data.statio_c13=nan(length(data.Mdate),1);
data.statio_wcd13c=nan(length(data.Mdate),1);
data.statio_wcd13c_A=nan(length(data.Mdate),1);


data.FC_RAC(dix)=FC_RAC;
data.ISO13C_RAC(dix)=ISO13C_RAC;
data.d13C(dix)=d13C;
data.d18O(dix)=d18O;
data.d13C_len(dix)=D13C_LEN;

data.C_LGR(dix)=C_LGR;
data.C_LGR_STD(dix)=C_LGR_STD;
data.D_C13_STD(dix)=D_C13_STD;
data.CD13C_STD(dix)=Cd13C_STD;

data.wc_1hz(dix)=WC_1hz*1000;% from mmol m-2 s-1 to umol m-2 s-1
data.wc13(dix)=WC_13*1000;% from mmol m-2 s-1 to umol m-2 s-1
data.wciso(dix)=WC_ISO*1000;% from mmol m-2 s-1 to umol m-2 s-1
data.wciso_A(dix)=WC_ISO_A*1000;% from mmol m-2 s-1 to umol m-2 s-1
data.w_d13(dix)=W_D13;% m s-1 per mil; (Lee, 2009): represents the ecosystem-scale isoforcing on the atmosphere.
data.c13_down(dix)=C13_DOWN;
data.c13_up(dix)=C13_UP;
data.d13c_up(dix)=d13C_UP;
data.d13c_down(dix)=d13C_DOWN;
data.d18o_ups(dix)=D_O18_UPS;
data.d13c_ups(dix)=D_C13_UPS;
data.c_ups(dix)=C_UPS;
data.rangec(dix)=RANGEC;

data.statio_wc(dix)=STATIO_WC;
data.statio_co(dix)=STATIO_CO;
data.statio_wc13(dix)=STATIO_WC13;
data.statio_c13(dix)=STATIO_C13;
data.statio_wcd13c(dix)=STATIO_WCD13C;
data.statio_wcd13c_A(dix)=STATIO_WCD13C_A;

%% First filter. if wc is nan

plottime=datetime(datevec(data.Mdate));

data.FC_RAC_dsk=data.FC_RAC;
data.FC_RAC_dsk(isnan(data.wc))=nan;
data.ISO13C_RAC_dsk=data.ISO13C_RAC;
data.ISO13C_RAC_dsk(isnan(data.wc))=nan;

figure('position',[100,20,800,900]);
subplot(2,1,1);
plot(plottime,data.FC_RAC_dsk);ylabel('CO2 flux RAC (umol m-2 s-1)')
subplot(2,1,2)
plot(plottime,data.ISO13C_RAC_dsk);ylabel('Isoflux d13C (umol m-2 s-1 ppt)')

figure('position',[800,20,800,900]);
subplot(3,1,1);
plot(plottime,data.wc_1hz);ylabel('CO2 flux EC 1Hz(mmol m-2 s-1)')
subplot(3,1,2)
plot(plottime,data.wc13);ylabel('13C flux (mmol m-2 s-1)')
subplot(3,1,3)
plot(plottime,data.wciso);ylabel('Isoflux 13C (mmol m-2 s-1 ppt)')

figure;plot(plottime,[data.wc,data.FC_RAC]);ylabel ('CO_2 flux ( /mumol m-2 s-1)')
legend('eddy covariance','relaxed eddy accumulation')

figure;plot(plottime,[data.wc,data.wc_1hz]);ylabel ('CO_2 flux ( /mumol m-2 s-1)')
legend('20 Hz','1 Hz')

save('SW_iso_RAC_EC1HZ_compiled_Denoised_Aligned3','data','Metdata')


