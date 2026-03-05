function v = getfield_def(S, name, def)
    if isfield(S, name), v = S.(name); else, v = def; end
end