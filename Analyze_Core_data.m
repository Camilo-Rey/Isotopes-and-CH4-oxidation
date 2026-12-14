
datos=readtable('Sherman_Wetland_HS2.xlsx');


filt=datos.Sample=="SWS2";

D=datos.depth_cm(filt);
Methgen=datos.mcrA(filt);
Methtrop=datos.pmoA(filt);
ratio=datos.ratio(filt);

D2=flip(D,1);% for hotspot 2

DF=D;

%%

figure;

subplot(1,3,1)
plot(Methgen,-DF,'.-')
title('Methanogens')
grid on
ylabel('Depth (cm)')
xlabel('mcrA')

subplot(1,3,2)
plot(Methtrop,-DF,'.-')
title('Methnotrophs')
grid on
xlabel('pmoA')

subplot(1,3,3)
plot(ratio,-DF,'.-')
title('Methgen/Methtroph ratio')
xlabel('mcrA/pmoA')
grid on


