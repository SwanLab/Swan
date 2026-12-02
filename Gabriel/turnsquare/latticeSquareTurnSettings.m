function s = latticeSquareTurnSettings()
s = latticeXiSettings();
s.cellTransformation = 'SquareTurn';
s.dataset.a          = linspace(-1,1,33);
s.dataset.folder     = 'latticeSquareTurnDataset';
end