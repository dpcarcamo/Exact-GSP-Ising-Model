load('JsGSP.mat')
%%
data = [];
for i = 1:45
    i
    Numneurons = find(sum(full(Js(:,:,1)==0)) == 14500,i) - 1;
   
    J = full(Js(1:Numneurons,1:Numneurons,i));

    bJ = J ~=0;
    pJ = J >0;
    
    data = [sum(pJ)./sum(bJ), data];

end

%%
currentPath = pwd;
folders = split(currentPath, '\');

%
% Add Helper Function to Path
newPath = join(folders(1:length(folders)-1),"\");
addpath(strcat(newPath{1}, '\Helper Function'))


N = 100;
numSpins = N;

J = randn(N);
J = (J + J.')/2;
J = J - diag(diag(J));
sd = std(J(triu(ones(N))==1),0,'all');
J = (J/sd)*4/sqrt(N);
h = -0.5.*sum(J,2);


%

data = zeros(5, 10,numSpins);
M = 0;
count = 1;
for j = 1:100
    j
    J = -abs(randn(N))/10;
    J = (J + J.')/2;
    J = J - diag(diag(J));

    h = -0.5.*sum(J,2);


    [gMean, gCorr] = glauber(J,h,1);
    
    Hind = sum(Entropy(gMean));

    
    [hguess, Jguess, EntModelGSP, EntsGSP] = find_GSP_update(gMean,gCorr);

    bJ = J ~=0;
    pJ = J >0;
    
    bJG = Jguess ~= 0;
    pJG = Jguess > 0;

    data(1,count,:) = sum(pJ)./sum(bJ);
    data(2,count, :) = sum(pJG)./sum(bJG);
  
    count = count + 1;
        
   %

    M = M + 1;
end


%%

N = 100;
numSpins = N;


%

data = zeros(5, 10,numSpins);
M = 0;
count = 1;
for j = 1:100
    j
    [J,~] = RandomGSPIsing(N);
    J = abs(J);
    h = -0.5.*sum(J,2);


    [gMean, gCorr] = correlations_GSP_01(J,h);
    
    Hind = sum(Entropy(gMean));

    
    [hguess, Jguess, EntModelGSP, EntsGSP] = find_GSP_update(gMean,gCorr);

    bJ = J ~=0;
    pJ = J >0;
    
    bJG = Jguess ~= 0;
    pJG = Jguess > 0;

    data(1,count,:) = sum(pJ)./sum(bJ);
    data(2,count, :) = sum(pJG)./sum(bJG);
  
    count = count + 1;
        
   %

    M = M + 1;
end

bJ = J ~=0;
pJ = J >0;

%%
currentPath = pwd;
folders = split(currentPath, '\');

%
% Add Helper Function to Path
newPath = join(folders(1:length(folders)-1),"\");
addpath(strcat(newPath{1}, '\Helper Function'))


N = 1000;
numSpins = N;

J = randn(N);
J = (J + J.')/2;
J = J - diag(diag(J));
sd = std(J(triu(ones(N))==1),0,'all');
J = (J/sd)*4/sqrt(N);
h = -0.5.*sum(J,2);


%

data = zeros(1, 10,2*numSpins-3);
M = 0;
count = 1;
for j = 1:100
    j
    J = abs(randn(N))*4;
    J = (J + J.')/2;
    J = J - diag(diag(J));

    h = -0.5.*sum(J,2);


    [gMean, gCorr] = glauber(J,h,1);
    
    Hind = sum(Entropy(gMean));

    
    [hguess, Jguess, EntModelGSP, EntsGSP] = find_GSP_update(gMean,gCorr);

    bJ = J ~=0;
    pJ = J >0;
    
    bJG = Jguess ~= 0;
    pJG = Jguess > 0;

    data(1,count,:) = Jguess(triu(Jguess)~=0);
    
  
    count = count + 1;
        
   %

    M = M + 1;
end
    