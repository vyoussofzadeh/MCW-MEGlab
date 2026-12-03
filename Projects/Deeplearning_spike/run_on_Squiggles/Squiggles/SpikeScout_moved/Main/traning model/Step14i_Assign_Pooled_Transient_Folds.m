function patientFold = Step14i_Assign_Pooled_Transient_Folds(patientCounts, K, seed)
% Assign whole patients to folds using marked and reference-negative counts.
validateattributes(patientCounts, {'numeric'}, ...
    {'2d','ncols',2,'nonempty','real','finite','integer','nonnegative'}, ...
    mfilename, 'patientCounts');
validateattributes(K, {'numeric'}, ...
    {'scalar','real','finite','integer','>=',2,'<=',size(patientCounts,1)}, mfilename, 'K');
validateattributes(seed, {'numeric'}, ...
    {'scalar','real','finite','integer','nonnegative','<=',double(intmax('uint32'))}, ...
    mfilename, 'seed');
K = double(K);
patientCounts = double(patientCounts);
hasClass = patientCounts > 0;
assert(all(any(hasClass,2)), 'Step14i:EmptyPatient', ...
    'Every patient must have at least one marked or reference-negative window.');

patientsWithClass = sum(hasClass,1);
assert(all(patientsWithClass >= K), 'Step14i:FoldClassCoverage', ...
    ['Each class needs at least %d distinct patients to appear in every fold. ' ...
     'Found %d with marked windows and %d with reference-negative windows.'], ...
    K, patientsWithClass(1), patientsWithClass(2));

originalRng = rng;
restoreRng = onCleanup(@() rng(originalRng)); %#ok<NASGU>
rng(double(seed), 'twister');

% Normalize each class by its expected count in one fold so the more
% frequent class does not dominate the balancing criterion.
scaledCounts = patientCounts ./ (sum(patientCounts,1) / K);
strata = {find(all(hasClass,2)), ...
    find(hasClass(:,1) & ~hasClass(:,2)), ...
    find(hasClass(:,2) & ~hasClass(:,1))};
patientFold = zeros(size(patientCounts,1),1);
foldPatients = zeros(K,1);
foldLoad = zeros(K,2);

% Spread patients with both classes first. Then assign each block within a
% stratum to distinct folds, starting with its largest patients.
for s = 1:numel(strata)
    rows = strata{s};
    [~, order] = sortrows([-sum(scaledCounts(rows,:),2), rand(numel(rows),1)], [1 2]);
    rows = rows(order);
    for first = 1:K:numel(rows)
        available = randperm(K).';
        for row = rows(first:min(first + K - 1,numel(rows))).'
            fillsClass = sum(foldLoad(available,:) == 0 & hasClass(row,:),2);
            eligible = available(fillsClass == max(fillsClass));
            patientLoad = foldPatients(eligible);
            eligible = eligible(patientLoad == min(patientLoad));

            % Minimize the added squared class load among eligible folds.
            current = foldLoad(eligible,:);
            projected = current + scaledCounts(row,:);
            [~, best] = min(sum(projected.^2 - current.^2,2));
            fold = eligible(best);
            patientFold(row) = fold;
            foldPatients(fold) = foldPatients(fold) + 1;
            foldLoad(fold,:) = projected(best,:);
            available(available == fold) = [];
        end
    end
end

assert(all(foldLoad(:) > 0), 'Step14i:FoldClassCoverage', ...
    'The fold assignment did not put both classes in every fold.');
end
