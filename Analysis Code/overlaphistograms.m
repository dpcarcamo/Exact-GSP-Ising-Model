clc
clear

load("comparison_table1.mat")

currentPath = pwd;
folders = split(currentPath, '\');
newPath = join(folders(1:length(folders)-2),"\");

addpath(strcat(newPath{1} , '\Model Data'))

listing = dir(strcat(newPath{1} , '\Stringer Data\Data'));
addpath(strcat(newPath{1} , '\Stringer Data\Data'))




% Add Helper Function to Path
newPath = join(folders(1:length(folders)-1),"\");
addpath(strcat(newPath{1}, '\Helper Function'))


names = table2array(unique(comparisons(:,1)));
exp_name = table2array(unique(comparisons(:,2)));
times = table2array(unique(comparisons(:,3)));

markers = ['o','+','*','x',"square",'diamond','pentagram'];
colors = [[0 0.4470 0.7410];[0.8500 0.3250 0.0980];[0.9290 0.6940 0.1250];[0.4940 0.1840 0.5560];[0.4660 0.6740 0.1880];[0.3010 0.7450 0.9330];[0.6350 0.0780 0.1840];[0.6350 0 1]];

%  Finding Resp and Spont pairs
load("JsGSP.mat")


nametimes = zeros(length(names),length(times),2);
nametimes2 = nan*zeros(length(names),length(times),2);
onametimes = zeros(length(names),length(times),2);
onametimes2 = nan*zeros(length(names),length(times),2);
ord = nan*zeros(length(names),length(times));
for row = 1:size(comparisons,1)

    ename = char(table2array(comparisons(row,2)));
    spt = 1;
    if ename(1:5) == 'spont'
        spt = 2;

    end
    mousename = table2array(comparisons(row,1));
    time = table2array(comparisons(row,3));

    tindx = find(time == times);
    mindx = find(mousename == names);

    if  all(ename(end-4:end) == 'ori32')
        nametimes(mindx,tindx,spt) = row;
        onametimes2(mindx,tindx,spt) = (table2array(comparisons(row,4)) -  table2array(comparisons(row,5)))/(table2array(comparisons(row,9))*log(2));

    else 

        nametimes(mindx,tindx,spt) = row;
        nametimes2(mindx,tindx,spt) = (table2array(comparisons(row,4)) -  table2array(comparisons(row,5)))/(table2array(comparisons(row,9))*log(2));
    
    end
    
end

bnametimes = nametimes ~=0;

simul = bnametimes(:,:,1) + bnametimes(:,:,2) == 2;

[row,col] = find(simul);

figure

rsepdata = [];
spontdata = [];
rsepdata2 = [];
spontdata2 = [];
for ii = 1:length(row)
    respidx = nametimes(row(ii),col(ii),1);
    spontindx = nametimes(row(ii),col(ii),2);
    
    respJ = sparse((full(Js(:,:,respidx))));
    spontJ = sparse((full(Js(:,:,spontindx))));

    brespJ = respJ ~=0;
    bspontJ = spontJ ~=0;

    same = brespJ + bspontJ ==2;

    hold on
    plot(respJ(triu(same)), spontJ(triu(same)), 'b.')

    rsepdata = [rsepdata,respJ(triu(brespJ)).'];
    spontdata = [spontdata,spontJ(triu(bspontJ)).'];

    rsepdata2 = [rsepdata,respJ(triu(same)).'];
    spontdata2 = [spontdata,spontJ(triu(same)).'];
    
end



hold on
plot(linspace(-7,10),linspace(-7,10),'k--')
xlim([-7,10])
ylim([-7,10])
axis square

%%
subplot(3,3,2)
histogram(spontdata,linspace(-7,10,20),'Orientation','horizontal',Normalization='probability'); 
ylim([-7,10])
axis square

subplot(3,3,4)
histogram(rsepdata,linspace(-7,10,20),Normalization='probability')
xlim([-7,10])
axis square

subplot(3,3,3)
histogram(spontdata2,linspace(-7,10,20),'Orientation','horizontal', Normalization='probability'); 
ylim([-7,10])
axis square

subplot(3,3,7)
histogram(rsepdata2,linspace(-7,10,20), Normalization='probability')
xlim([-7,10])
axis square

%%
load("DistancesGSP.mat")

%%
overlapfracav = zeros(10,30000)*nan;
overlapfracrespav = zeros(10,30000)*nan;
overlapfracspontav = zeros(10,30000)*nan;
fracs = zeros(10,30000)*nan;

q = 0.01; %fraction strongest


avNum = 0;
count = 1;

trials = 13;
overlapfrac = zeros(1,trials);
overlapfracresp = zeros(1,trials);
overlapfracspont = zeros(1,trials);

Dtotal = [];

Ds = [];
topos = [];

Dss = [];
toposs = [];

Dsr = [];
toposr = [];
for ii = 1:length(row)
    ii
    respidx = nametimes(row(ii),col(ii),1);
    spontindx = nametimes(row(ii),col(ii),2);
    
    neruon_num_resp = table2array(comparisons(respidx,9));
    neruon_num_spont =table2array(comparisons(spontindx,9));
    avNum = avNum + neruon_num_resp;
 

    respJ = sparse(abs(full(Js(:,:,respidx))));
    spontJ = sparse(abs(full(Js(:,:,spontindx))));
    sortResp = sort(respJ(triu(respJ)~=0));
    sortSpont = sort(spontJ(triu(spontJ)~=0));
    
    sortResp = [0,sortResp.'];
    sortSpont = [0,sortSpont.'];


    indx = round(1+(2*neruon_num_spont -3) *(1-q));
    brespJ = respJ ~= 0;
    bspontJ = spontJ ~=0;

    brespJthres = respJ > sortResp(indx);
    bspontJthres = spontJ > sortSpont(indx);

    Dd = full(Distancess(:,:,respidx));

    Dtotal = [Dtotal, Dd(triu(Dd~=0)).'];
    

    metric = distances(graph(Dd > 0));
    

    samecons = brespJthres + bspontJthres > 1;

    Ds = [Ds, Dd(triu(samecons)).'];
    topos = [topos, metric(triu(samecons)).'];

    samecons = brespJthres + bspontJ > 1;

    Dss = [Dss, Dd(triu(samecons)).'];
    toposs = [toposs, metric(triu(samecons)).'];


    samecons = brespJ + bspontJthres > 1;
    Dsr = [Dsr, Dd(triu(samecons)).'];
    toposr = [toposr, metric(triu(samecons)).'];


    count = count + 1;
end
%%
figure
histogram(Ds)
% figure
% histogram(topos)
figure
histogram(Dss)
%figure
%histogram(toposs)
figure
histogram(Dsr)
%figure
%histogram(toposr)
figure
histogram(Dtotal    )

%%





avNum = 0;
count = 1;

trials = 13;
overlapfrac = zeros(1,trials);
overlapfracresp = zeros(1,trials);
overlapfracspont = zeros(1,trials);


Ds = [];
jijsr = [];
jijss = [];

for ii = 1:length(row)

    ii
    respidx = nametimes(row(ii),col(ii),1);
    spontindx = nametimes(row(ii),col(ii),2);
    
    neruon_num_resp = table2array(comparisons(respidx,9));
    neruon_num_spont =table2array(comparisons(spontindx,9));
    avNum = avNum + neruon_num_resp;
 

    respJ = sparse((full(Js(:,:,respidx))));
    spontJ = sparse((full(Js(:,:,spontindx))));
    sortResp = sort(respJ(triu(respJ)~=0));
    sortSpont = sort(spontJ(triu(spontJ)~=0));
    
    sortResp = sortResp.';
    sortSpont = sortSpont.';

    brespJ = respJ ~= 0;
    bspontJ = spontJ ~=0;

    samecons = brespJ + bspontJ > 1;

    Dd = full(Distancess(:,:,respidx));

    Ds = [Ds, Dd(triu(samecons)).'];
    jijsr = [jijsr, respJ(triu(samecons)).'];
    jijss = [jijss, spontJ(triu(samecons)).'];


end

%%

plot(abs(jijsr),Ds, '.')

%% 
histogram2(abs(jijsr),Ds)

%%
x = abs(jijsr);
nb        = 12;                       % example: 20 bins
bins      = discretize(x, nb);        % which bin each element belongs to
binMeans  = splitapply(@mean, x, bins);
binMeans2  = splitapply(@mean, Ds, bins);
binstds  = splitapply(@std, Ds, bins);

plot(binMeans,binMeans2, '-o')
hold on
%fill([binMeans, fliplr(binMeans)], [binMeans2-binstds, fliplr(binMeans2+binstds)], 1,'FaceAlpha',0.25,'EdgeColor','none');
%
x = abs(jijss);
nb        = 12;                       % example: 20 bins
bins      = discretize(x, nb);        % which bin each element belongs to
binMeans  = splitapply(@mean, x, bins);
binMeans2  = splitapply(@mean, Ds, bins);
binstds  = splitapply(@std, Ds, bins);

plot(binMeans,binMeans2, '-o')
hold on
%fill([binMeans, fliplr(binMeans)], [binMeans2-binstds, fliplr(binMeans2+binstds)], 1,'FaceAlpha',0.25,'EdgeColor','none');
hold off
axis square

axis square