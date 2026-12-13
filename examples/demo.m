% MiniMAT language and array demo
function y = square(x)
  y = x * x;
end
A = [4,7;2,6];
b = [1;0];
A \ b
inv(A)
eig([2,0;0,3])
svd([2,0;0,3])
A .* 2
A(A > 3)
A(1) = 10;
A
C = {1,[2,3]};
C{2}
reshape(1:6,2,3)
total = 0;
for i = 1:5
  total = total + square(i);
end
total
if total == 55
  1
else
  0
end

