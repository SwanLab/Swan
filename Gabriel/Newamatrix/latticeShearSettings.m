function s = latticeShearSettings()
s = latticeXiSettings();
s.cellTransformation = 'Shear';
s.dataset.a          = linspace(-2,2,41);
s.dataset.folder     = 'latticeShearDataset';
end