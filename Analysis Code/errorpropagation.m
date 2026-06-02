%% Aftering fiting models to reduced data.

clc
clear

currentPath = pwd;
folders = split(currentPath, '\');
newPath = join(folders(1:length(folders)-2),"\");

addpath(strcat(newPath{1} , '\Model Data'))

listing = dir(strcat(newPath{1} , '\Error Propagation'));
addpath(strcat(newPath{1} , '\Error Propagation'))
load("comparison_table1.mat")



% Add Helper Function to Path
newPath = join(folders(1:length(folders)-1),"\");
addpath(strcat(newPath{1}, '\Helper Function'))

%%

overlapfracav = zeros(10,1000)*nan;
overlapfracrespav = zeros(10,1000)*nan;
overlapfracspontav = zeros(10,1000)*nan;
fracs = zeros(10,1000)*nan;
for i = 3:14
    load(listing(i).name)

    overlapfracav(i, 1:length(f4)) = f1;
    overlapfracrespav(i,1:length(f4)) = f2;
    overlapfracspontav(i,1:length(f4)) = f3;
    fracs(i,1:length(f4)) = f4;
    
    
    % figure
    % plot(f4, f1)
    % hold on
    % plot(f4, f2)
    % plot(f4, f3)
    % hold off
    % 
    % xlabel('Fraction of original connections kept')
    % ylabel('Overlap Fraction between Resp and Spont')
    % legend('Both Thresholded','Response Thresholded', 'Spont. Thresholded')
    % title(num2str(j))
    % ylim([0,1])
    % xlim([0,1])

end


numbins = 100;
frac = linspace(0,1,numbins+1);
vals = zeros(3,numbins);
stds = zeros(3,numbins);
for i = 1:numbins

    bin = (frac(i)<fracs) + (fracs<frac(i+1)) == 2;
    vals(1,i) = mean(overlapfracav(bin));
    vals(2,i) = mean(overlapfracrespav(bin));
    vals(3,i) = mean(overlapfracspontav(bin));

    stds(1,i) = std(overlapfracav(bin));
    stds(2,i) = std(overlapfracrespav(bin));
    stds(3,i) = std(overlapfracspontav(bin));

end

figure
plot(frac(1:numbins)+(1/(2*numbins+2)),vals)


%%

figure
hold on
for i = 3:14
    load(listing(i).name)

    plot(sum(sum(JGSPR.^2))/(4*size(JGSPR,1)-6),sum(sum(JGSPS.^2))/(4*size(JGSPR,1)-6),'b.', 'MarkerSize',20)
    

end


plot(linspace(1.6,3.5),linspace(1.6,3.5))
axis square
hold off

%%


names = table2array(unique(comparisons(:,1)));
exp_name = table2array(unique(comparisons(:,2)));
times = table2array(unique(comparisons(:,3)));

load("comparison_table1.mat")
nametimes = zeros(length(names),length(times),2);
nametimes2 = nan*zeros(length(names),length(times),2);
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

    nametimes(mindx,tindx,spt) = row;
    nametimes2(mindx,tindx,spt) = 1 -  table2array(comparisons(row,5))/table2array(comparisons(row,4));

end

bnametimes = nametimes ~=0;

simul = bnametimes(:,:,1) + bnametimes(:,:,2) == 2;

[row,col] = find(simul);

%%
load("JsGSP.mat")



for jj = 3:15

    load(listing(jj).name)
    expstr = listing(jj).name

    if size(split(expstr,'_'),1) == 5
    
        spliter = split(expstr,'_');
        mna = strcat(spliter{3},'_',spliter{4})
    
        tt = spliter{5}(1:10)


    else

        spliter = split(expstr,'_');
        mna = strcat(spliter{2},'_',spliter{3})
        tt = spliter{4}(1:10)

    end

    mind = find(table2array(comparisons(:,1)) == mna);

    tind = find(table2array(comparisons(:,3)) == tt);
    iter = intersect(mind, tind);

    for ii = 1:length(row)
        respidx = nametimes(row(ii),col(ii),1);
        spontindx = nametimes(row(ii),col(ii),2);   

        if ismember(respidx, iter) & ismember(spontindx, iter)
            respJ = sparse((full(Js(:,:,respidx))));
            spontJ = sparse((full(Js(:,:,spontindx))));
            nn = size(JGSPR,1);

            [f1R,f2R,f3R, f4R] = overlap(respJ(1:nn,1:nn),sparse(JGSPR));
            [f1S,f2S,f3S, f4S] = overlap(spontJ(1:nn,1:nn),sparse(JGSPS));

            figure
            plot(f4R, f1R)
            hold on
            plot(f4R, f2R)
            plot(f4R, f3R)
            hold off

            xlabel('Fraction of original connections kept')
            ylabel('Overlap Fraction between Resp and Spont')
            legend('Both Thresholded','Response Thresholded', 'Spont. Thresholded')

            ylim([0,1])
            xlim([0,1])
            figure
            plot(f4S, f1S)
            hold on
            plot(f4S, f2S)
            plot(f4S, f3S)
            hold off

            xlabel('Fraction of original connections kept')
            ylabel('Overlap Fraction between Resp and Spont')
            legend('Both Thresholded','Response Thresholded', 'Spont. Thresholded')

            ylim([0,1])
            xlim([0,1])
        end
        

    end



end













