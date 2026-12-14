load('filtered_Data')

%% Validation


fco2v=data1.wc;
fco2v(fco2v<-25)=nan;

figure('Position',[100,100,1000,500])
subplot(1,2,1)
Fi=data1.H>00;
regress_plot(data1.wc_1hz(Fi),fco2v(Fi),data1.H(Fi),7,-4,-8)
cc=colorbar();
cc.Label.String = 'H (W m^{-2})';
xlabel ('CO_2 flux EC 1 Hz( \mumol m^{-2} s^{-1})')
ylabel ('CO_2 flux EC 20 Hz( \mumol m^{-2} s^{-1})')
title('H>0 W m^{-2}')
xlim([-20,20]);ylim([-20,20])

subplot(1,2,2)
Fi=data1.H<00;
regress_plot(data1.wc_1hz(Fi),fco2v(Fi),data1.H(Fi),7,-4,-8)
cc=colorbar();
cc.Label.String = 'H (W m^{-2})';
xlabel ('CO_2 flux EC 1 Hz( \mumol m^{-2} s^{-1})')
ylabel ('CO_2 flux EC 20 Hz( \mumol m^{-2} s^{-1})')
title('H<0 W m^{-2}')
xlim([-20,20]);ylim([-20,20])

%% Validation 4 groups


fco2v=data1.wc;
fco2v(fco2v<-25)=nan;
DDM=ones(length(data1.H),1);

figure('Position',[100,100,1200,500])
subplot(1,4,1)
Fi=data1.H>200;
regress_plot(data1.wc_1hz(Fi),fco2v(Fi),DDM(Fi),3,-4,-8)
xlabel ('CO_2 flux EC 1 Hz( \mumol m^{-2} s^{-1})')
ylabel ('CO_2 flux EC 20 Hz( \mumol m^{-2} s^{-1})')
title('H>200 W m^{-2}')
xlim([-20,20]);ylim([-20,20])

subplot(1,4,2)
Fi=data1.H>100 & data1.H<200;
regress_plot(data1.wc_1hz(Fi),fco2v(Fi),DDM(Fi),3,-4,-8)
xlabel ('CO_2 flux EC 1 Hz( \mumol m^{-2} s^{-1})')
title('100<H<200 W m^{-2}')
xlim([-20,20]);ylim([-20,20])

subplot(1,4,3)
Fi=data1.H>0 & data1.H<100;
regress_plot(data1.wc_1hz(Fi),fco2v(Fi),DDM(Fi),3,-4,-8)
xlabel ('CO_2 flux EC 1 Hz( \mumol m^{-2} s^{-1})')
title('0<H<100 W m^{-2}')
xlim([-20,20]);ylim([-20,20])

subplot(1,4,4)
Fi=data1.H<00 & data1.H>-100;
regress_plot(data1.wc_1hz(Fi),fco2v(Fi),DDM(Fi),3,-4,-8)
xlabel ('CO_2 flux EC 1 Hz( \mumol m^{-2} s^{-1})')
title('-100<H<0 W m^{-2}')
xlim([-20,20]);ylim([-20,20])

%% Multiple regression model

% --- 2. Fit multiple regression model ---
X = [data1.wc_1hz, data1.H];
y_true=data1.wc;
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
xlabel('CO_2 flux EC 20 Hz( \mumol m^{-2} s^{-1})');
ylabel('Predicted CO_2 flux EC 1 Hz( \mumol m^{-2} s^{-1})');
title(sprintf('Generalized linear model (CO_2 flux 1 Hz + H) (R² = %.2f)', r2));
grid on;
axis equal;
set(gca, 'FontSize', 12);

%% Daytime vs nighttime separately

DN=data1.ze<90;

figure;
subplot(1,2,1)
regress_plotB(data1.wc_1hz(DN==1),data1.wc(DN==1),data.H(DN==1))
xlim([-20,15])
ylim([-20,15])
xlabel('LGR NEE 1Hz (\mumol m^{-2} s^{-1})')
ylabel('Li-7500 NEE 20 Hz (\mumol m^{-2} s^{-1})')
cc=colorbar();
cc.Label.String = 'H (W m^{-2})';
title('Daytime')

subplot(1,2,2)
regress_plotB(data1.wc_1hz(DN==0),data1.wc(DN==0),data.H(DN==0))
xlim([-20,15])
ylim([-20,15])
xlabel('LGR NEE 1Hz (\mumol m^{-2} s^{-1})')
ylabel('Li-7500 NEE 20 Hz (\mumol m^{-2} s^{-1})')
cc=colorbar();
cc.Label.String = 'H (W m^{-2})';
title('Nighttime')

%% Validation with REA

RAC_dsk=data1.FC_RAC;
fco2v=data1.wc;
fco2v(fco2v<-25)=nan;

Fi=data1.H>00;

figure('Position',[100,100,1000,500])
subplot(1,2,1)
regress_plot(RAC_dsk,fco2v,data1.H,10,-4,-8)
cc=colorbar();
cc.Label.String = 'H (W m^{-2})';
xlabel ('CO_2 flux REA( \mumol m^{-2} s^{-1})')
ylabel ('CO_2 flux EC 20 Hz( \mumol m^{-2} s^{-1})')
title('Relaxed Eddy Accumulation')
xlim([-20,20]);ylim([-20,20])

subplot(1,2,2)
regress_plot(data1.wc_1hz,fco2v,data1.H,10,-4,-8)
cc=colorbar();
cc.Label.String = 'H (W m^{-2})';
xlabel ('CO_2 flux EC 1 Hz( \mumol m^{-2} s^{-1})')
ylabel ('CO_2 flux EC 20 Hz( \mumol m^{-2} s^{-1})')
title('1 Hz eddy covariance')
xlim([-20,20]);ylim([-20,20])
