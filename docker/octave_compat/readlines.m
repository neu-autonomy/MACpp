function lines = readlines(filename)
% READLINES  Minimal Octave stand-in for MATLAB's readlines (R2020b+).
%   Returns a column cell array of the lines of FILENAME (no newline chars).
%   Only defined when Octave lacks a builtin readlines.
  txt = fileread(filename);
  lines = regexp(txt, '\r?\n', 'split')';
end
