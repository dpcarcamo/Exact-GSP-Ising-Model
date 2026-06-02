clear
clc
%

currentPath = pwd;
folders = split(currentPath, '\');
newPath = join(folders(1:length(folders)-2),"\");

addpath(strcat(newPath{1} , '\Stringer Data\Data'))
ExpData = matfile('natimg2800_M170717_MP033_2017-08-20.mat');

%
% Add Helper Function to Path
newPath = join(folders(1:length(folders)-1),"\");
addpath(strcat(newPath{1}, '\Helper Function'))

%

Stim = ExpData.stim;
Response = Stim.resp;
Locations = ExpData.med;

offneuron = find(mean(Response)==0);
Response(:,offneuron) = [];
Locations(offneuron,:) = [];

[normResponse, mu, sigma ]= zscore(Response,1,1);
num_nuerons = size(Response,2);
num_bins = size(Response,1);

binary = (Response - mu)> 2*sigma;
% Spuedo Data
binary(end+1,:) = ones(1,size(binary,2))/2;

% % Filter Data
spiking_patterns = binary.';


datacorr = spiking_patterns*spiking_patterns.'/num_bins;
%datacorr_pseudo = datacorr + ones(num_nuerons)/(num_bins +1);
datacorr_pseudo = datacorr;
datamean = mean(spiking_patterns.');

distanceSMetric = squareform(pdist(Locations));



%%
j = 3;
Data = zeros(3,6,100);
for j = 3:8
    topos = gentopo(j);
    %
    centerspins = [];
    keep = 1:num_nuerons;
    spins = keep   ; 
    keep = [];
    
    
    for k = 1:100
        k
        
        spinidx = randi(length(spins));
        randspin = spins(spinidx);
        spins(spinidx) = [];
    
    
        distanceMetric = distanceSMetric(randspin,:);
        [sortDistances, I] = sort(distanceMetric);
        region   = (distanceMetric <=  sortDistances(j));
    
        if sum(region) > j
            ind = find(max(distanceMetric(region)) == distanceMetric);
            region(ind(1)) = 0;
        end
        
        reduceddatamean = datamean(region);
        reduceddatacorr = datacorr_pseudo(region, region);
        reducedLocation = Locations(region,:);
        
        Hind = sum(Entropy(reduceddatamean));
        
       
        % Find Optimal GSP
        
        
        [hGSP, JGSP, HGSP] = find_GSP_update(reduceddatamean, reduceddatacorr);
    
        Hmin = HGSP;
    
        for i = 1:size(topos,3)
            
            [~,~, H] = GSP_fit_topology(reduceddatamean, reduceddatacorr, topos(:,:,i));
    
            if H <= Hmin
                Hmin = H;
            end
    
        end
        
        %Entropy Drops
        Data(1,j,k) = HGSP;
        Data(2,j,k) = Hmin;
        Data(3,j,k) = Hind;
      
    end
end
%%

plot(1-Data(1,:)./Data(3,:),1-Data(2,:)./Data(3,:),'.')
axis square
xlim([0,0.6])
ylim([0,0.6])

%%

plot(Data(1,:),Data(2,:),'.')
axis square
xlim([0.5,1.1])
ylim([0.5,1.1])
%%

mean((Data(3,:)-Data(1,:))./(Data(3,:)-Data(2,:)),'omitnan')

%%

nums = [3,4,5,6,7,8];
percents = [100,99.73,99.53,98.86,98.81,98.46];

plot(nums,percents)
ylim([0,100])

%%

avgs = [mean((Data(3,3,:)-Data(1,3,:))./(Data(3,3,:)-Data(2,3,:))),mean((Data(3,4,:)-Data(1,4,:))./(Data(3,4,:)-Data(2,4,:))),mean((Data(3,5,:)-Data(1,5,:))./(Data(3,5,:)-Data(2,5,:))),mean((Data(3,6,:)-Data(1,6,:))./(Data(3,6,:)-Data(2,6,:))),mean((Data(3,7,:)-Data(1,7,:))./(Data(3,7,:)-Data(2,7,:))),mean((Data(3,8,:)-Data(1,8,:))./(Data(3,8,:)-Data(2,8,:)),'omitnan')]
stds = [std((Data(3,3,:)-Data(1,3,:))./(Data(3,3,:)-Data(2,3,:))),std((Data(3,4,:)-Data(1,4,:))./(Data(3,4,:)-Data(2,4,:))),std((Data(3,5,:)-Data(1,5,:))./(Data(3,5,:)-Data(2,5,:))),std((Data(3,6,:)-Data(1,6,:))./(Data(3,6,:)-Data(2,6,:))),std((Data(3,7,:)-Data(1,7,:))./(Data(3,7,:)-Data(2,7,:))),std((Data(3,8,:)-Data(1,8,:))./(Data(3,8,:)-Data(2,8,:)),'omitnan')]

errorbar([3:8],avgs,stds,'o')
ylim([0.95,1])
xticks([3:8])

axis square
%%

for i = 1:size(topos,3)
    i
    GSP_fit_topology(reduceddatamean, reduceddatacorr, topos(:,:,i));

end

%%
% A is an N-by-N-by-M array
[N,~,M] = size(topos);

% 1.  Unroll each N×N slice into a row of length N^2
B = reshape(topos, N*N, M).';     % size: M-by-N^2

% 2.  Use UNIQUE on the rows
[~, ia] = unique(B, 'rows', 'stable');

% 3.  Count (and optionally keep) the unique matrices
nUnique      = numel(ia)    % how many distinct slices
uniqueSlices = topos(:,:,ia);     % the unique N×N matrices themselves

%% 
clc
A = addtri(A)
%%

topos = gentopo(8);
function topos = addtri(init)

    sz = size(init,1);
    len = size(init,3);
    freerows = sum(init(:,:,1),2) ==0;
    numnodes = sum(freerows(:,1));

    topos = zeros(sz,sz, len * numnodes * (2*(sz - numnodes) - 3) );

    count = 1;
    for i = 1:len
        topo = init(:,:,i);
        freerows = sum(topo,2) ==0;
        freenode = find(freerows);

        edges = find(triu(topo));
        for node = freenode.'
            
            for edge = edges.'
                
                [row, col] = ind2sub([sz,sz],edge);

                topos(:,:,count) =  topo;
                topos(row, node, count) = 1;
                topos(node, row, count) = 1;
                topos(col, node, count) = 1;
                topos(node, col, count) = 1;

                count = count + 1;
            end
            
        end

        

    end

end

function topos = gentopo(N)
% Number of topos (n*(n - 1)*(2*n - 3)**(n - 4))/2

    topos = zeros(N,N,N*(N-1)/2);
    
    for j = 1:min(2*N, N*(N-1)/2)
        j
        numnodes = N-2;
        einit = find(triu(ones(N)) - diag(diag(ones(N))));
        init = zeros(N);
        init(einit(j)) = 1;
        init = init + init.';
        
        for i = 1:numnodes
            
            init = addtri(init);
    
        end

        [N,~,M] = size(init);

        % 1.  Unroll each N×N slice into a row of length N^2
        B = reshape(init, N*N, M).';     % size: M-by-N^2
        
        % 2.  Use UNIQUE on the rows
        [~, ia] = unique(B, 'rows', 'stable');
        
        % 3.  Count (and optionally keep) the unique matrices
        nUnique      = numel(ia) ;   % how many distinct slices
        init = init(:,:,ia);     % the unique N×N matrices themselves
        
        sz = size(init,3);
        left = (1 + (j-1)*sz );
        right = (sz + (j-1)*sz) ;
        topos(:,:, left:right) = init;

    end

    [N,~,M] = size(topos);

    % 1.  Unroll each N×N slice into a row of length N^2
    B = reshape(topos, N*N, M).';     % size: M-by-N^2
    
    % 2.  Use UNIQUE on the rows
    [~, ia] = unique(B, 'rows', 'stable');
    
    % 3.  Count (and optionally keep) the unique matrices
    nUnique      = numel(ia)    % how many distinct slices
    topos = topos(:,:,ia);     % the unique N×N matrices themselves

end
