% Run from MATLAB: matlab_reference
% Produces the same ten workload names and matrix data as minimat_bench.
n = 180;
idx = (0:n*n-1)';
A = reshape(mod(idx*17,101)/101,n,n) + n*eye(n);
B = reshape(mod(idx*31,103)/103,n,n);
names = {'matrix_multiply','matrix_multiply_repeat','elementwise_add', ...
    'elementwise_multiply','broadcast_row','transpose','copy_on_write', ...
    'linear_index','solve','inverse'};
jobs = {@() A*B, @() A*B+A*B+A*B, @() A+B, @() A.*B, ...
    @() A+zeros(1,n), @() A.', @() cow_workload(A), ...
    @() sum(A(1:7:end)), @() A\zeros(n,1), @() inv(A)};
fprintf('workload,median_ms\n');
for k = 1:numel(names)
    jobs{k}();
    samples = zeros(1,5);
    for repeat = 1:5
        started = tic;
        jobs{k}();
        samples(repeat) = toc(started)*1000;
    end
    fprintf('%s,%.9f\n',names{k},median(samples));
end

function x = cow_workload(A)
    x = A;
    x(1) = 42;
end

