clc,clear,close all
load('CirclePerimeter.mat')
phi = phi(:,1);

figure(1)
tiledlayout(3,3)
nexttile
plot(phi,squeeze(mat(1,1,1,1,:)),'.')
title('C11')
nexttile
plot(phi,squeeze(mat(1,1,2,2,:)),'.')
title('C12')
nexttile
plot(phi,squeeze(mat(1,1,1,2,:)),'.')
title('C13')
nexttile
plot(phi,squeeze(mat(2,2,1,1,:)),'.')
title('C21')
nexttile
plot(phi,squeeze(mat(2,2,2,2,:)),'.')
title('C22')
nexttile
plot(phi,squeeze(mat(2,2,1,2,:)),'.')
title('C23')
nexttile
plot(phi,squeeze(mat(1,2,1,1,:)),'.')
title('C31')
nexttile
plot(phi,squeeze(mat(1,2,2,2,:)),'.')
title('C32')
nexttile
plot(phi,squeeze(mat(1,2,1,2,:)),'.')
title('C33')

figure(2)
tiledlayout(3,3)
nexttile
hold on
plot(phi,squeeze(mat(1,1,1,1,:)),'.')
fplot(degradation.fun(1,1,1,1,:),[0,1])
title('C11')
nexttile
hold on
plot(phi,squeeze(mat(1,1,2,2,:)),'.')
fplot(degradation.fun(1,1,2,2,:),[0,1])
title('C12')
nexttile
hold on
plot(phi,squeeze(mat(1,1,1,2,:)),'.')
fplot(degradation.fun(1,1,1,2,:),[0,1])
title('C13')
nexttile
hold on
plot(phi,squeeze(mat(2,2,1,1,:)),'.')
fplot(degradation.fun(2,2,1,1,:),[0,1])
title('C21')
nexttile
hold on
plot(phi,squeeze(mat(2,2,2,2,:)),'.')
fplot(degradation.fun(2,2,2,2,:),[0,1])
title('C22')
nexttile
hold on
plot(phi,squeeze(mat(2,2,1,2,:)),'.')
fplot(degradation.fun(2,2,1,2,:),[0,1])
title('C23')
nexttile
hold on
plot(phi,squeeze(mat(1,2,1,1,:)),'.')
fplot(degradation.fun(1,2,1,1,:),[0,1])
title('C31')
nexttile
hold on
plot(phi,squeeze(mat(1,2,2,2,:)),'.')
fplot(degradation.fun(1,2,2,2,:),[0,1])
title('C32')
nexttile
hold on
plot(phi,squeeze(mat(1,2,1,2,:)),'.')
fplot(degradation.fun(1,2,1,2,:),[0,1])
title('C33')

figure(3)
tiledlayout(3,3)
nexttile
fplot(degradation.fun(1,1,1,1,:),[0,1])
title('C11')
nexttile
fplot(degradation.fun(1,1,2,2,:),[0,1])
title('C12')
nexttile
fplot(degradation.fun(1,1,1,2,:),[0,1])
title('C13')
nexttile
fplot(degradation.fun(2,2,1,1,:),[0,1])
title('C21')
nexttile
fplot(degradation.fun(2,2,2,2,:),[0,1])
title('C22')
nexttile
fplot(degradation.fun(2,2,1,2,:),[0,1])
title('C23')
nexttile
fplot(degradation.fun(1,2,1,1,:),[0,1])
title('C31')
nexttile
fplot(degradation.fun(1,2,2,2,:),[0,1])
title('C32')
nexttile
fplot(degradation.fun(1,2,1,2,:),[0,1])
title('C33')

%% Comparative with Rao et al. (2022)
clc,clear,close all
load('CSC_bo_50.mat')
phi = phi(:,1);
phi = max(dens./max(dens),0)

k = Isotropic2dElasticMaterial.computeKappaFromYoungAndPoisson(1,0.3,2);
m = Isotropic2dElasticMaterial.computeMuFromYoungAndPoisson(1,0.3);
l = Isotropic2dElasticMaterial.computeLambdaFromShearAndBulk(m,k,2);

lambda = reshape(l,[1 1 1 1]);
mu     = reshape(m,[1 1 1 1]);
I      = repmat(eye4D(2),[1 1 1 1]);
IxI    = repmat(kronEye(2),[1 1 1 1]);
mat(:,:,:,:,1) = 2*mu.*I + lambda.*IxI;

% prescription = slmset('plot','on','decreasing','on','interiorknots','free','knots',20,...
%                        'leftvalue',2*C22,'rightvalue',0,'concavedown','on');
% 
% prescription = slmset('plot','on','decreasing','on','knots',0:0.025:1,...
%                        'leftvalue',2*C22,'rightvalue',0);

C = cell(2,2,2,2);
Cmat = zeros(2,2,2,2,length(phi));
CmatCOV = zeros(2,2,2,2,length(phi));
dCmat = zeros(2,2,2,2,length(phi));
d2Cmat = zeros(2,2,2,2,length(phi));

idx = 1;
for i=1:2
    for j=1:2
        for k=1:2
            for l=1:2
                prescription = slmset('decreasing','on','knots',0:0.010:1,...
                    'leftvalue',mat(i,j,k,l,1));
                if i~=1 || j~=1 || k~=1 || l~=1
                    C{i,j,k,l} = slmengine(phi.^idx,squeeze(mat(i,j,k,l,:)),prescription,'rightvalue',0);
                else
                    C{i,j,k,l} = slmengine(phi.^idx,squeeze(mat(i,j,k,l,:)),prescription);
                end
                Cmat(i,j,k,l,:) = slmeval(phi,C{i,j,k,l});
                dCmat(i,j,k,l,:) = slmeval(phi,C{i,j,k,l},1);
                d2Cmat(i,j,k,l,:) = slmeval(phi,C{i,j,k,l},2);
            end
        end
    end
end

save('CSC_slm.mat','Cmat','dCmat','d2Cmat','phi');

figure(6)
hold on
plot(phi.^(1/idx),2.*squeeze(Cmat(1,1,1,1,:)),'Color','R','LineWidth',2)
plot(phi.^(1/idx),2.*squeeze(Cmat(2,2,2,2,:)),'Color','B','LineWidth',2)
plot(phi.^(1/idx),2.*squeeze(Cmat(2,2,1,1,:)),'Color','G','LineWidth',2)
plot(phi.^(1/idx),2.*squeeze(Cmat(1,2,1,2,:)),'Color','K','LineWidth',2)
plot(phi,2.*squeeze(mat(1,1,1,1,:)),'*','Color','R')
plot(phi,2.*squeeze(mat(2,2,2,2,:)),'*','Color','B')
plot(phi,2.*squeeze(mat(2,2,1,1,:)),'*','Color','G')
plot(phi,2.*squeeze(mat(1,2,1,2,:)),'*','Color','K')
lgd = legend('C1111','C2222','C2211','C1212')

fontsize(lgd,14,'points')
box on
grid on
xlabel('$\phi$ [-]','Interpreter','latex')

figure(7)
hold on
plot(phi,2.*squeeze(Cmat(1,1,1,1,:)),'Color','R','LineWidth',2)
plot(phi,2.*squeeze(Cmat(2,2,2,2,:)),'Color','B','LineWidth',2)
plot(phi,2.*squeeze(Cmat(2,2,1,1,:)),'Color','G','LineWidth',2)
plot(phi,2.*squeeze(Cmat(1,2,1,2,:)),'Color','K','LineWidth',2)
lgd = legend('C1111','C2222','C2211','C1212')
title('Change of variable in phi values')

% phiA = phi(:,1);
% figure(8)
% hold on
% f1 = plot(phiA,2.*squeeze(mat(1,1,1,1,:)),'Color','R')
% f2 = plot(phiA,2.*squeeze(mat(2,2,2,2,:)),'Color','B')
% f3 = plot(phiA,2.*squeeze(mat(2,2,1,1,:)),'Color','G')
% f4 = plot(phiA,2.*squeeze(mat(1,2,1,2,:)),'Color','K')
% title('Change of variable in phi values')
% 
% phiB = dens./max(dens)
% f5 = plot(phiB,2.*squeeze(mat(1,1,1,1,:)),'--','Color','R')
% plot(phiB,2.*squeeze(mat(2,2,2,2,:)),'--','Color','B')
% plot(phiB,2.*squeeze(mat(2,2,1,1,:)),'--','Color','G')
% plot(phiB,2.*squeeze(mat(1,2,1,2,:)),'--','Color','K')
% lgd = legend([f1,f2,f3,f4,f5],'C1111 (radius)','C2222','C2211','C1212','C1111 (density)')
%% Full tensor
load('ESC_bo_1_bigger.mat')
phi = phi(:,1);

figure(4)
hold on
f1 = plot(phi,squeeze(mat(1,1,1,1,:)),'-','Color','R')
f2 = plot(phi,squeeze(mat(2,2,2,2,:)),'-','Color','B')
f3 = plot(phi,squeeze(mat(2,2,1,1,:)),'-','Color','G')
f4 = plot(phi,squeeze(mat(1,2,1,2,:)),'-','Color','K')
legend([f1,f2,f3,f4],'C1111','C2222','C2211','C1212')
title('Ellipse Crack Set')
xlim([0 1])

%% Full tensor + comparison
figure(5)
hold on

load('ESC_XX_1.mat')
phi = phi(:,1);
plot(phi,2.*squeeze(mat(1,1,1,1,:)),'-X','Color','R');
plot(phi,2.*squeeze(mat(2,2,2,2,:)),'-X','Color','B');
plot(phi,2.*squeeze(mat(2,2,1,1,:)),'-X','Color','G');
plot(phi,2.*squeeze(mat(1,2,1,2,:)),'-X','Color','K');

load('ESC_XX_3.mat')
phi = phi(:,1);
f1 = plot(phi,2.*squeeze(mat(1,1,1,1,:)),'Color','R');
f2 = plot(phi,2.*squeeze(mat(2,2,2,2,:)),'Color','B');
f3 = plot(phi,2.*squeeze(mat(2,2,1,1,:)),'Color','G');
f4 = plot(phi,2.*squeeze(mat(1,2,1,2,:)),'Color','K');

load('ESC_XX_10.mat')
phi = phi(:,1);
f5 = plot(phi,2.*squeeze(mat(1,1,1,1,:)),'--','Color','R');
plot(phi,2.*squeeze(mat(2,2,2,2,:)),'--','Color','B')
plot(phi,2.*squeeze(mat(2,2,1,1,:)),'--','Color','G')
plot(phi,2.*squeeze(mat(1,2,1,2,:)),'--','Color','K')

load('ESC_XX_20.mat')
phi = phi(:,1);
f6 = plot(phi,2.*squeeze(mat(1,1,1,1,:)),'-o','Color','R','MarkerIndices',1:10:101);
plot(phi,2.*squeeze(mat(2,2,2,2,:)),'-o','Color','B','MarkerIndices',1:10:101)
plot(phi,2.*squeeze(mat(2,2,1,1,:)),'-o','Color','G','MarkerIndices',1:10:101)
plot(phi,2.*squeeze(mat(1,2,1,2,:)),'-o','Color','K','MarkerIndices',1:10:101)

legend([f1,f2,f3,f4,f5,f6],'C1111 (n=3)','C2222','C2211','C1212','(n=10)','(n=20)')
title(' Ellipse Set Crack (Boundary + Overlap)')


%% Comparison
figure(6)
hold on

% load('RSC_XX_1.mat')
% phi = phi(:,1);
% plot(phi,2.*squeeze(mat(2,2,2,2,:)));

load('RSC_bo_3.mat')
phi = phi(:,1);
plot(phi,2.*squeeze(mat(2,2,2,2,:)));

load('RSC_bo_10.mat')
phi = phi(:,1);
plot(phi,2.*squeeze(mat(2,2,2,2,:)));

load('RSC_bo_20.mat')
phi = phi(:,1);
plot(phi,2.*squeeze(mat(2,2,2,2,:)));


legend('n=1','n=3','n=10','n=20')
title('Rectangle Set Crack (Boundary + Overlap)')


%% 



% figure(5)
% hold on
% fplot(@(x) 2.*degradation.fun{1,1,1,1}(x),[0,1],'Color','R')
% fplot(@(x) 2.*degradation.fun{2,2,2,2}(x),[0,1],'Color','B')
% fplot(@(x) 2.*degradation.fun{2,2,1,1}(x),[0,1],'Color','G')
% fplot(@(x) 2.*degradation.fun{1,2,1,2}(x),[0,1],'Color','K')
% legend('C1111','C2222','C2211','C1212')
% 
% figure(6)
% hold on
% plot(phi,2.*squeeze(Cmat(1,1,1,1,:)),'Color','R','LineWidth',2)
% plot(phi,2.*squeeze(Cmat(2,2,2,2,:)),'Color','B','LineWidth',2)
% plot(phi,2.*squeeze(Cmat(2,2,1,1,:)),'Color','G','LineWidth',2)
% plot(phi,2.*squeeze(Cmat(1,2,1,2,:)),'Color','K','LineWidth',2)
% lgd = legend('C1111','C2222','C2211','C1212')
% fontsize(lgd,14,'points')
% box on
% grid on
% xlabel('$\phi$ [-]','Interpreter','latex')
% exportgraphics(gcf,'transparent.eps',...   % since R2020a
%     'ContentType','vector',...
%     'BackgroundColor','none')
% 
% figure(100)
% hold on
% fplot(@(x) 2.*degradation.fun{1,1,1,1}(x),[0,1],'--','Color','R')
% fplot(@(x) 2.*degradation.fun{2,2,2,2}(x),[0,1],'--','Color','B')
% fplot(@(x) 2.*degradation.fun{2,2,1,1}(x),[0,1],'--','Color','G')
% fplot(@(x) 2.*degradation.fun{1,2,1,2}(x),[0,1],'--','Color','K')
% plot(phi,2.*squeeze(Cmat(1,1,1,1,:)),'Color','R')
% plot(phi,2.*squeeze(Cmat(2,2,2,2,:)),'Color','B')
% plot(phi,2.*squeeze(Cmat(2,2,1,1,:)),'Color','G')
% plot(phi,2.*squeeze(Cmat(1,2,1,2,:)),'Color','K')
% legend('C1111 (fitting)','C2222','C2211','C1212','C1111 (splines)','C2222','C2211','C1212')
% 
% figure(7)
% hold on
% plot(phi,squeeze(dCmat(1,1,1,1,:)),'Color','R')
% plot(phi,squeeze(dCmat(2,2,2,2,:)),'Color','B')
% plot(phi,squeeze(dCmat(2,2,1,1,:)),'Color','G')
% plot(phi,squeeze(dCmat(1,2,1,2,:)),'Color','K')
% legend('dC1111','dC2222','dC2211','dC1212')
% 
% figure(8)
% hold on
% plot(phi,squeeze(d2Cmat(1,1,1,1,:)),'Color','R')
% plot(phi,squeeze(d2Cmat(2,2,2,2,:)),'Color','B')
% plot(phi,squeeze(d2Cmat(2,2,1,1,:)),'Color','G')
% plot(phi,squeeze(d2Cmat(1,2,1,2,:)),'Color','K')
% legend('dC1111','dC2222','dC2211','dC1212')







