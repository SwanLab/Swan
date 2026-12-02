function pairs = voigtPairs(nDim)
diagonal    = repmat((1:nDim)',1,2);
offDiagonal = flipud(nchoosek(1:nDim,2));
pairs       = [diagonal;offDiagonal];
end