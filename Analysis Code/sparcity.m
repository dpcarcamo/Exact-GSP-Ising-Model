clear
clc


currentPath = pwd;
folders = split(currentPath, '\');
newPath = join(folders(1:length(folders)-2),"\");

% Add Helper Function to Path
newPath = join(folders(1:length(folders)-1),"\");
addpath(strcat(newPath{1}, '\Helper Function'))

%%

N = 1000;
numSpins = N;

J = randn(N);
J = (J + J.')/2;
J = J - diag(diag(J));
sd = std(J(triu(ones(N))==1),0,'all');
J = (J/sd)*4/sqrt(N);
h = -0.5.*sum(J,2);


%

data = zeros(5, N*(N-1)/2+1);
Data = zeros(5, N*(N-1)/2+1);
M = 0;
for j = 1:10
    j
    J = randn(N);
    J = (J + J.')/2;
    J = J - diag(diag(J));
    sd = std(J(triu(ones(N))==1),0,'all');
    J = (J/sd)*4/sqrt(N);
    h = -0.5.*sum(J,2);

    count = 1;
    inds = find(triu(J));
    for i = 1:N*(N-1)/2 + 1
        tic
        i
        %if mod(i,0.1*N*(N-1)/2) == 1 | i == N*(N-1)/2-1
        if any(i == N*(N-1)/2 - floor(logspace(log10(2*N-3),log10(N*(N-1)/2),20)) + 1)
            sd = std(J(triu(ones(N))==1),0,'all');
            if sd ~=0
                J = (J/sd)*4/sqrt(N);
            end
            h = -0.5.*sum(J,2);
            [gMean, gCorr] = glauber(J,h,1);
            
            Hind = sum(Entropy(gMean));
        
            [Jguess, hguess, EntTree, EntsTree] = FindTree(gMean, gCorr);
            
            [hguess, Jguess, EntModelGSP, EntsGSP] = find_GSP_update(gMean,gCorr);
            
            [hguess, Jguess, EntModelRand, EntsRand] = RandomGSPFit(gMean,gCorr);
        
            data(1,count) = (Hind-EntTree)/Hind;
            data(2,count) = (Hind-EntModelGSP)/Hind;
            data(3,count) = (Hind-EntModelRand)/Hind;
            
            data(4,count) = (N*(N-1)/2-i+1)/(N*(N-1)/2);
            data(5,count) = Hind;
            count = count + 1;
        end
     
        
        if ~isempty(inds)
            ii = randi(length(inds));
            ind = inds(ii);
            inds(ii) = [];
            [row, col] = ind2sub([N,N],ind);
            J(row, col) = 0;
            J(col, row) = 0;
            
        end
        
        toc
    end
    %
    Data = Data + data;
    M = M + 1;
end

%%
N = 10;
numSpins = N;

J = randn(N);
J = (J + J.')/2;
J = J - diag(diag(J));
sd = std(J(triu(ones(N))==1),0,'all');
J = (J/sd)*4/sqrt(N);
h = -0.5.*sum(J,2);


%

data = zeros(5, N*(N-1)/2+1);
Data = zeros(5, N*(N-1)/2+1);


M = 0;
for j = 1:20
    j
    J = randn(N);
    J = (J + J.')/2;
    J = J - diag(diag(J));
    sd = std(J(triu(ones(N))==1),0,'all');
    J = (J/sd)*4/sqrt(N);
    h = -0.5.*sum(J,2);

    inds = find(triu(J));
    count = 1;
    i = 1;
    for delta = [0, -diff(flip(floor(logspace(log10(2*N-3),log10(N*(N-1)/2),20)- N+2) ))]
        i = i + delta
        tic
        if delta ~=0
            if ~isempty(inds)
                ii = randperm(length(inds));
                ind = inds(ii(1:delta));
                inds(ii(1:delta)) = [];
                [row, col] = ind2sub([N,N],ind);
                % J(row, col) = 0;
                % J(col, row) = 0;
                J = triu(J);
                J(ind) = 0;
                J = J + J.';
                
            end
        end
        
        sd = std(J(triu(ones(N))==1),0,'all');
        if sd ~=0
            J = (J/sd)*4/sqrt(N);
        end
        h = -0.5.*sum(J,2);
    
        [gMean, gCorr] = glauber(J,h,1);
    
        Hind = sum(Entropy(gMean));
    
        [Jguess, hguess, EntTree, EntsTree] = FindTree(gMean, gCorr);
    
        [hguess, Jguess, EntModelGSP, EntsGSP] = find_GSP_update(gMean,gCorr);
    
        [hguess, Jguess, EntModelRand, EntsRand] = RandomGSPFit(gMean,gCorr);
    
        data(1,count) = (Hind-EntTree)/Hind;
        data(2,count) = (Hind-EntModelGSP)/Hind;
        data(3,count) = (Hind-EntModelRand)/Hind;
    
        data(4,count) = (N*(N-1)/2-i+1)/(N*(N-1)/2);
        data(5,count) = Hind;
        count = count + 1;
        toc
    end
       %
    Data = Data + data;
    M = M + 1;
end
%%
semilogx(data(4,1:count-1),data(1,1:count-1),'-o')
hold on
semilogx(data(4,1:count-1),data(2,1:count-1),'-o')
semilogx(data(4,1:count-1),data(3,1:count-1),'-o')
hold off
%%
semilogx(Data(4,1:count-1)/M,Data(1,1:count-1)/M,'-o')
hold on
semilogx(Data(4,1:count-1)/M,Data(2,1:count-1)/M,'-o')
semilogx(Data(4,1:count-1)/M,Data(3,1:count-1)/M,'-o')
hold off
axis square
%%



plot(data(4,1:count-1).*data(5,1:count-1),data(1,1:count-1),'-o')