function regress_plot(pltX0,pltY,subset,tx,ty,ty2)
%figure('position',[10,10,400,400]);
scatter(pltX0,pltY,[],subset,'filled','MarkerFaceAlpha',0.5);hold on;
[a,~,~,~,e]=regress(pltY,[ones(length(pltX0),1),pltX0]);
text(tx,ty,['r^2=' num2str(round(e(1),2)) ',p=' num2str(round(e(3),1))])
text(tx,ty2,['{\ity= }' num2str(round(a(2),2)) '{\itx }+' num2str(round(a(1),0)) ])
if e(3)<0.05;op2=lsline;op2.LineWidth = 1.5;op2.Color = 'k';end
RMSE1 = sqrt(nanmean((pltX0 - pltY).^2));  % Root Mean Squared Error
text(tx,ty2-(ty-ty2),['RMSE= ' num2str(round(RMSE1,2))])
MBE=nanmean(pltY - pltX0);
text(tx,ty2-2*(ty-ty2),['MBE= ' num2str(round(MBE,2))])
grid on
box();
hold off
end