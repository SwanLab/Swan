function s = latticeQuarterTurnSettings()
s = latticeXiSettings();
s.cellTransformation = 'QuarterTurn';
s.dataset.a          = linspace(0,1,33);
s.dataset.folder     = 'latticeQuarterTurnDataset';
end