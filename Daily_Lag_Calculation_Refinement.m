

% code to evaluate the lag
 load('SW_isofluxes_RAC_EC_1Hz_Denoised_Aligned','T_shif')


lagF=T_shif;
lagF(lagF>-3120 & lagF<-300)=nan;
lagF(lagF==0)=nan;

figure;
plot(lagF,'.')
[lag2,~]=De_spike_gf_CRS(lagF,24,3,1,-4100,500);
hold on
plot(lag2,'.')

nn=length(lag2);
lex=1:nn;
six=~isnan(lag2);
lag3=interp1(lex(six),lag2(six),lex,'linear')';
lag3(lag3>-3120 & lag3<-300)=0;

figure;plot(lag2,'.')
hold on; plot(lag3,'.')
title('Gap filled time series')

lag3(isnan(lag3))=0;
sum(isnan(lag3))
save('daily_lag','lag3')
