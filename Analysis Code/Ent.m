function [H] = Ent(J, h, kT)
    

    numSpins = length(h);
    all_possible_spins = 1.*(dec2bin(0:2^numSpins-1) - '0'); % Hack to create all possible binary vectors
    
    z = 0; % Partition Function
    probs = zeros(2^numSpins, 1);
    for i = 1:2^numSpins
    
        spin_set = all_possible_spins(i,:).';
        z = z + exp(-energyIsing(spin_set, J, h)/kT);
    end 
    
    for i = 1:2^numSpins
        spin_set = all_possible_spins(i,:).';
        
        probs(i) =  exp(-energyIsing(spin_set, J, h)/kT);
    end 
    
    probs = probs/z;

    H = sum(-probs.*log2(probs))  ; 

end