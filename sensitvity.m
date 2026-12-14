function [T_raw,T_el,outPlus,outMinus,sens,x0,y0,z0,alpha0]=sensitvity(a0,b0,c0,d0,e0,f0,pctStep)
params0   = [b0, c0, d0];
paramName = {'b','c','d'};
[x0,y0,z0,alpha0,resnorm0,~] = constrain3(a0,b0,c0,d0,e0,f0,0);
baselineOut = [x0,y0,z0,alpha0,resnorm0];
outName = {'x','y','z','alpha','resnorm'};


nP = numel(params0);
nO = numel(outName);
sens = nan(nO, nP);        % raw d(output)/d(param), central difference
elasticity = nan(nO, nP);  % normalized: (dOutput/Output)/(dParam/Param)

for i = 1:nP
    pPlus  = params0;  pMinus = params0;
    step   = pctStep * abs(params0(i));
    if step == 0, step = pctStep; end   % guard against zero baseline value
    pPlus(i)  = params0(i) + step;
    pMinus(i) = params0(i) - step;

    switch paramName{i}
        case 'b'
            [xp,yp,zp,ap,rp] = constrain3(a0,pPlus(i),c0,d0,e0,f0,0);
            [xm,ym,zm,am,rm] = constrain0(a0,pMinus(i),c0,d0,e0,f0,0);
        case 'c'
            [xp,yp,zp,ap,rp] = constrain0(a0,b0,pPlus(i),d0,e0,f0,0);
            [xm,ym,zm,am,rm] = constrain0(a0,b0,pMinus(i),d0,e0,f0,0);
        case 'd'
            [xp,yp,zp,ap,rp] = constrain0(a0,b0,c0,pPlus(i),e0,f0,0);
            [xm,ym,zm,am,rm] = constrain0(a0,b0,c0,pMinus(i),e0,f0,0);
    end
    
    if isempty(rp); rp=nan;end
    if isempty(rm); rm=nan;end

    outPlus  = [xp,yp,zp,ap,rp];
    outMinus = [xm,ym,zm,am,rm];

    sens(:,i) = (outPlus - outMinus) / (2*step);
    
    for k = 1:nO
        if baselineOut(k) ~= 0
            elasticity(k,i) = sens(k,i) * (params0(i) / baselineOut(k));
        else
            elasticity(k,i) = NaN; % elasticity undefined at zero baseline
        end
    end
    
end

T_raw = array2table(sens, 'RowNames', outName, 'VariableNames', paramName);
T_el = array2table(elasticity, 'RowNames', outName, 'VariableNames', paramName);

end
