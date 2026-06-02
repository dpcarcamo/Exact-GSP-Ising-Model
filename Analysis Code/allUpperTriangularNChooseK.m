function matrices = allUpperTriangularNChooseK(n, k)
    % Get upper triangular indices (excluding diagonal)
    indices = find(triu(ones(n), 1));  
    num_combinations = nchoosek(length(indices), k);  % Number of ways to choose k elements
    combs = nchoosek(indices, k);  % Get all possible selections
    
    % Initialize a 3D array to store all matrices
    matrices = zeros(n, n, num_combinations);  
    
    % Iterate over all combinations and create the corresponding matrices
    for i = 1:num_combinations
        M = zeros(n);
        M(combs(i, :)) = 1;  % Set chosen elements to 1
        matrices(:, :, i) = M;
    end
end
