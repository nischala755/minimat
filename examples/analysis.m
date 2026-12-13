% A small reproducible matrix analysis
function y = energy(x)
  y = sum(x .* x, 1);
end

A = [4,1;1,3];
b = [1;2];
x = A \ b;
residual = A*x-b;
disp(x);
disp(energy(residual));

% Build a grid through singleton expansion
row = 1:4;
column = [10;20;30];
grid = column + row;
disp(grid);

% Select values and store results in a cell array
large = grid(grid > 22);
results = {x, large, eig(A), svd(A)};
disp(results{2});

score = 0;
for k = 1:numel(large)
  score = score + large(k);
end
if score > 100
  disp(score);
elseif score > 0
  disp(score);
else
  disp(0);
end

