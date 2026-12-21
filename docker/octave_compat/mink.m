function [B, I] = mink(A, k)
% MINK  Minimal Octave stand-in for MATLAB's mink on a vector:
%   the K smallest elements of A in ascending order and their indices.
  [B, I] = sort(A(:), 'ascend');
  k = min(double(k), numel(B));
  B = B(1:k);
  I = I(1:k);
  if isrow(A)
    B = B.'; I = I.';
  end
end
