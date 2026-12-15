function [] = plotMdl(mdlName,G)
%prFun is either @vM_pred ([pmf,angles] = vM_pred(x,b)) or @BN_pred
dt00 = getDataTable00(mdlName);
if strcmp(mdlName,'vonMises')
    prFun = str2func('spvm_pred');
elseif strcmp(mdlName,'Binomial')
    prFun = str2func('spbn_pred');
end

% Get subject list
subjectIds = getSubjectIds(G);
nSubs = numel(subjectIds);
sup = nan(nSubs,121);
zer = nan(nSubs,121);
com = nan(nSubs,121);
ncm = nan(nSubs,121);
domain = (0:120)';

for iSubject = 1:nSubs
    cSubjectId = subjectIds(iSubject);
    cdt = dt00(dt00.subjectId==char(cSubjectId),:);
    qType = 'Sup';
    sup(iSubject,:) = getPcor(prFun,cdt,qType,domain);
    qType = 'Zer';
    zer(iSubject,:) = getPcor(prFun,cdt,qType,domain);
    qType = 'UnC';
    com(iSubject,:) = getPcor(prFun,cdt,qType,domain);
    qType = 'UnN';
    ncm(iSubject,:) = getPcor(prFun,cdt,qType,domain);
end
figure;

subplot(2,2,1);
plot(domain,sup);
xlim([0,120]);
ylim([0,1]);

subplot(2,2,2);
plot(domain,zer);
xlim([0,120]);
ylim([0,1]);

subplot(2,2,3);
plot(domain,com);
xlim([0,120]);
ylim([0,1]);

subplot(2,2,4);
plot(domain,ncm);
xlim([0,120]);
ylim([0,1]);

return

%x is going to be a range 0->120

function [pCor] = getPcor(prFun,cdt,qType,domain)
as = cdt{cdt.pairType==qType,'EAP_a'};
bs = cdt{cdt.pairType==qType,'EAP_b'};
a = median(as);
b = median(bs);
P =[a,b];
pCor = nan(numel(domain),1);

for ix = 1:numel(domain)
    x = domain(ix);
    [Pmf,binOrAngle] = prFun(P,x);
    Pmf = squeeze(Pmf);% vM: 1x1x6 -> 6x1; BN: stays 1x2
    binOrAngle = squeeze(binOrAngle);
    if numel(binOrAngle) > 2 % von Mises has 6 angle bins
        pCor(ix) = Pmf(abs(binOrAngle) < 1e-6);% bin at 0 rad = correct
    else % binomial                               
        pCor(ix) = Pmf(2); % [incorrect, correct]
    end
end
return

