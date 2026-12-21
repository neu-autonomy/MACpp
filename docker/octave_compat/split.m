function parts = split(str, delim)
% SPLIT  Minimal Octave stand-in for MATLAB's split on a single char row.
%   With no delimiter, splits on runs of whitespace (MATLAB default).
  if nargin < 2
    parts = regexp(strtrim(str), '\s+', 'split')';
  else
    parts = strsplit(str, delim)';
  end
end
