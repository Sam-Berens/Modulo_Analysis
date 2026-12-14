function [DataTable01] = getDataTable01()
if exist('DataTable01.mat','file')
    DataTable01 = load('DataTable01.mat');
    DataTable01 = DataTable01.DataTable01;
    return
end
G = 'G1';
DataTable01 = get_pNonc(G);
nSubjects = height(DataTable01);

[BN,bnElpds] = getWAIC(G,'Binomial');
[VM,vmElpds] = getWAIC(G,'vonMises');
dWAIC = nan(nSubjects,1);
dWAIC_se = nan(nSubjects,1);
for iSub = 1:nSubjects
    d = bnElpds{iSub}-vmElpds{iSub}; % pointwise elpd difference
    dWAIC(iSub) = -2 * sum(d); % = WAIC_BN - WAIC_vM
    dWAIC_se(iSub) = 2 * sqrt(numel(d) * var(d));
end

DataTable01 = join(DataTable01,BN);
DataTable01 = join(DataTable01,VM);
DataTable01.dWAIC = dWAIC;
DataTable01.dWAIC_se = dWAIC_se;

save('DataTable01.mat','DataTable01');
return