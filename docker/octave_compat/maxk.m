function [B, I] = maxk(A, k)
% MAXK  Minimal Octave stand-in for MATLAB's maxk on a vector:
%   the K largest elements of A in descending order and their indices.
  [B, I] = sort(A(:), 'descend');
  k = min(double(k), numel(B));
  B = B(1:k);
  I = I(1:k);
  if isrow(A)
    B = B.'; I = I.';
  end
end
