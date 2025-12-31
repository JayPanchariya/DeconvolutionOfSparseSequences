clear all; close all

K = 10;
sigma_noise = 0.0001;%0.001;

Fe = 50; Te = 1/Fe;
Nh = 60; th = 0:Nh-1;
Nx = 200; tx = 0:Nx-1;

rng('default')

% ondelette h
f0 = 0.1;
t0 = 30;
s2 = 40;
h = cos(2*pi*f0*th).*exp(-(th-t0).^2/2/s2);
% 
% % disp('Ondelette de référence');
% figure(1); plot(th*Te,h,'linewidth',2)
% title('Ondelette h');
% xlabel('Temps ($\mu$s)','interpreter','latex');
% set(gca,'fontsize',16);
% % ind1 = 70;
% % pause


%%
Nx = 560;

H = convmtx(h,Nx);
% H = H(:,Nh/2:end-Nh/2);

% version "colonne"
H = H(:,Nh+1:end-Nh);

Nx = size(H,2);

ind_spikes  = sort(randperm(Nx,K));
x  = zeros(Nx,1);
x(ind_spikes) = randn(K,1);

y0 = H*x;
y = y0 + sigma_noise*randn(size(y0));


figure(2);
subplot 121
% plot(y0);
plot(y)
hold on
stem(Nh/2+ind_spikes,x(ind_spikes),'r','linewidth',2)
legend('data','truth','location','southwest');
% set(gca,'ylim',[-2,2]);
title('Convolved sparse sequence');


subplot 122
xinv = (H'*H)\(H'*y);
xinv(abs(xinv)<1e-8) = 0;
indNZ_inv = find(xinv~=0);
plot(indNZ_inv,xinv(indNZ_inv),'b','linewidth',2,'markersize',12)
hold on
stem(ind_spikes,x(ind_spikes),'r--','linewidth',2)
legend('least-squares','truth','location','southwest');
% set(gca,'ylim',[-2,2]);
title('Least-Squares solution');

%%
figure,
lambda = sort(eig(H'*H),'descend');
subplot 121, 
plot(lambda,'linewidth',2), title('eigenvalues of H''H')
subplot(122)
plot(1./(lambda),'linewidth',2), title('eigenvalues of (H''H)^{-1}')

