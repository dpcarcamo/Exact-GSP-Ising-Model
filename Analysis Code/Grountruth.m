function [Data] = Grountruth(numSpins)


    trials = 100000/numSpins;
    Data = zeros(trials,4);
    
    tic
    
    
    for i = 1:trials
    
        [J,h] = RandomGSPIsing(numSpins);
        
        [exactGSPmean, exactGSPcorr] = correlations_GSP_01(J,h);
        H = Entropy_GSP(J,h, exactGSPmean, exactGSPcorr);
        Hind = Entropy(exactGSPmean);
        
        [hguess, Jguess, EntModelGSP, ~] = find_GSP_update(exactGSPmean, exactGSPcorr);
        
        
        bJ = (J ~= 0);
        bJguess = (round(Jguess, 7) ~= 0 );
    
        Data(i,1) = EntModelGSP/numSpins;
        Data(i,2) = H/numSpins;
        Data(i,3) = sum(Hind)/numSpins;
        Data(i,4) = sum(bJ(bJguess == 1), "all")/sum(bJ(bJ == 1), "all");
    
    
    end
    
    
    toc
    
    
end
