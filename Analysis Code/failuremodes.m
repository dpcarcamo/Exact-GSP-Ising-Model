clear
clc


currentPath = pwd;
folders = split(currentPath, '\');
newPath = join(folders(1:length(folders)-2),"\");

% Add Helper Function to Path
newPath = join(folders(1:length(folders)-1),"\");
addpath(strcat(newPath{1}, '\Helper Function'))
%% 
[J,h] = RandomGSPIsing(4);
h = -0.5*sum(J,2);
[ExactMean,ExactCorr,~,~] = correlations_GSP_02(J,h);
[ExactMean,ExactCorr,~, trips] = Exact_Ising(J,h,1);

[hguess, Jguess, ~, ~] = find_GSP_update(ExactMean,ExactCorr);
%%
J = [[0,4,1,3];[0,0,2,0];[0,0,0,1];[0,0,0,0]];
J = J + J.'
h = -0.5*sum(J,2);
[ExactMean,ExactCorr,~,~] = correlations_GSP_02(J,h);
[ExactMean,ExactCorr,~, trips] = Exact_Ising(J,h,1);

[hguess, Jguess, E, Es] = find_GSP_update(ExactMean,ExactCorr);

sum((J~=0) ==  (Jguess~=0),'all') < 16


%%


trials = 100;
data = zeros(5,trials);
for i = 1:trials
    [J,h] = RandomGSPIsing(4);
    %h = -0.5.*sum(J,2);

    [ExactMean,ExactCorr,~, trips] = Exact_Ising(J,h,1);

    Hind = sum(Entropy(ExactMean));

    H = Entropy_GSP(J,h,ExactMean,ExactCorr);

    MI = MI2(ExactMean,ExactCorr);

    MMI = sort(MI(MI~=0),'descend');

    MGSPMI = sort(MI(J~=0),'descend');

    Jmax = sort(abs(J(J~=0)),'descend');
    Jmax = Jmax(1);

    if MMI(1) ~= MGSPMI(1)
        data(8,i) = 1;
    end

    if sum(any((abs(J)>=abs(Jmax)) ~= (MI>=MMI(1)-0.00000001)))
        data(9,i) = 1;
    end



    [hguess, Jguess, Hguess, ~] = find_GSP_update(ExactMean,ExactCorr);

    if sum((J~=0) ==  (Jguess~=0),'all') < 16
        data(1,i) = 1;
    end
    
    [fs,ss] = frustrations(J, ExactMean,ExactCorr, trips);

    data(2,i) = fs(1);
    data(3,i) = fs(2);
    data(4,i) = ss(1);
    data(5,i) = ss(2);
    data(6,i) = (Hind - H)/Hind;
    data(7,i) = (Hind - Hguess)/Hind;
end
data


%%
miss = data(1,:) == 1;
hit = data(1,:) == 0;

figure
hold on
plot(-data(2,hit), data(4,hit), 'bo')
plot(-data(3,hit), data(5,hit), 'bo')


plot(-data(2,miss), data(4,miss), 'ro')

plot(-data(3,miss), data(5,miss), 'ro')

xlabel('Frustration')
ylabel('Synergy')
hold off
axis square
%%

plot(data(1,:),data(8,:), 'o')

function [frustrations,synergy] = frustrations(J, ExactMean,ExactCorr, threepoint)
    [G,D] = decimate_GSP(J);

    num_nuerons = size(J,1);
    frustrations = zeros(size(J,1)-2,1);
    Hind = Entropy(ExactMean);

    Mutual_info = MI2(ExactMean,ExactCorr);
    
    synergy = zeros(num_nuerons-2,1);
    count = 1;
    for keep = D(1:size(D,1)-1,:).'
        

        %Hthree = Entropy_Three(ExactMean(keep), ExactCorr(keep,keep), threepoint(keep(1),keep(2),keep(3)));

        [~, Jtemp, Hthree, ~] = find_GSP_update(ExactMean(keep),ExactCorr(keep,keep));

        frustrations(count) = Jtemp(1,2)*Jtemp(2,3)*Jtemp(1,3);

        % frustrations(count) = Jtemp(keep(1),keep(2))*Jtemp(keep(2),keep(3))*Jtemp(keep(3),keep(1));

        Hdrop = Hind(keep(1)) + Hind(keep(2)) + Hind(keep(3)) - Hthree - Mutual_info(keep(1),keep(2))  - Mutual_info(keep(1),keep(3))  - Mutual_info(keep(3),keep(2));


        synergy(count) = Hdrop;

        count = count + 1;
    
        
    end
end

function [H] = Entropy_Three(mean, corr, threepoint)


    xi = 1;
    xj = 2;
    xk = 3;
    Probs = zeros(2,2,2);

    Probs(2,2,2) = threepoint;
    Probs(1,2,2) = corr(xj,xk) - Probs(2,2,2);
    Probs(2,1,2) = corr(xi,xk) - Probs(2,2,2);
    Probs(1,1,2) = mean(xk) - corr(xi,xk) - corr(xj,xk) + Probs(2,2,2);

    Probs(2,2,1) = corr(xi,xj) - Probs(2,2,2);
    Probs(1,2,1) = mean(xj) - corr(xi,xj) - corr(xj,xk) + Probs(2,2,2);
    Probs(2,1,1) = mean(xi) - corr(xi,xj) - corr(xi,xk) + Probs(2,2,2);
    Probs(1,1,1) = 1 - Probs(2,2,2) - Probs(2,2,1) - Probs(2,1,2) - Probs(1,2,2) - Probs(2,1,1) - Probs(1,2,1) - Probs(1,1,2) ;


    H = real(sum(-Probs.*log(Probs), 'all', "omitnan"));

end