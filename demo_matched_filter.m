% Demo filtrage adapté
clear all
close all

v = ver;
release_ver = v(1).Release;

switch release_ver
    case '(R2007b)'
        ver_matlab = 'old'
    otherwise
        ver_matlab = 'new'
end

Fe = 50;
Te = 1/Fe;


Nh = 60;
th = 0:Nh-1;
Nx = 200;
tx = 0:Nx-1;
if ver_matlab == 'old'
    rand('seed',0);
    randn('seed',0);
else
    rng('default')
end

% ondelette
f0 = 0.1;
t0 = 30;
s2 = 40;
h = cos(2*pi*f0*th).*exp(-(th-t0).^2/2/s2);

disp('Ondelette de référence');
figure(1); plot(th*Te,h,'linewidth',2)
title('Ondelette h');
xlabel(sprintf('Temps (micro s)'));
set(gca,'fontsize',16);
ind1 = 70;
pause

%% faire varier sigmab

disp('Localisation de pics par filtrage adapté, en fonction du niveau de bruit');

ind1 = 100;
% ind2 = 120;

x = zeros(Nx,1);
x(ind1) = 1;
% x(ind2) = 1;

ind_true = [ind1]%,ind2];
x_true = x(ind_true);
y = conv(x,h); y = y(Nh/2+1:end-Nh/2+1);


corr_y_h =  xcorr(y,h)/norm(h)^2;
corr_y_h = corr_y_h(Nx-Nh/2:end-Nh/2);


 figure(2);
% subplot(1,3,1);
% hold on
% % stem(tx(ind_true)*Te,x_true,'or','linewidth',2)
% plot(tx*Te,y,'linewidth',2)
% title('Convolution y = h*x');
% legend('x','y');
% set(gca,'ylim',[-1.5,1.5]);
% xlabel('Temps (s)');
% 
% subplot(2,2,2);
% hold on
% stem(tx(ind_true)*Te,x_true,'or','linewidth',2)
% plot(tx*Te,corr_y_h,'linewidth',2)
% title('Filtre adapte H''y');
% legend('x','corr(y,h)');
% xlabel('temps');
% set(gca,'fontsize',22,'box','on');


for RSB_dB = 20:-5:-30
    
    sigmab = sqrt(sum(y.^2)/Nx*10^(-RSB_dB/10));
    z = y + sigmab*randn(Nx,1);
    
    z(1:100) = 0;
    z(120:end) = 0;
    
    subplot(1,2,1);
    set(gca,'fontsize',22);
    hold off
    stem(tx(ind_true)*Te,x_true,'or','linewidth',2)
    plot(tx*Te,z,'linewidth',2)
    hold on
    % plot(tx*Te,y,'r','linewidth',2);
%     title(sprintf('Donnees bruitees z = h*x + b, SNR = %g dB',RSB_dB));
    legend('x','z');
%     set(gca,'ylim',[-1.5,1.5]);
    xlabel('Temps (s)');
    set(gca,'fontsize',22,'box','on');
    corr_z_h = xcorr(z,h)/norm(h)^2;
    corr_z_h = corr_z_h(Nx-Nh/2:end-Nh/2);
    
    subplot(1,2,2);
    hold off
%     stem(tx(ind_true)*Te,x_true,'or','linewidth',2)
    plot(tx*Te,abs(corr_z_h),'linewidth',2)
    hold on
    title('Filtre adapte |H''z|');
    legend('x','corr(z,h)');
%       set(gca,'ylim',[-1.5,1.5]);
    xlabel('Temps (s)');
   set(gca,'fontsize',22,'box','on');
    pause
    
end


%% faire varier ind2

disp('Localisation de pics par filtrage adapté, en fonction de l''écartement des pics');
% pause
sigmab = 0;

ind1 = 70;

a1 = 1;
a2 = 0.5;

ind_deb = 120;

for ind2 = ind_deb:-1:ind1-(ind_deb-ind1)
    
    x = zeros(Nx,1);
    x(ind1) = a1;
    x(ind2) = a2;
    
    ind_true = [ind1,ind2];
    x_true = x(ind_true);
    y = conv(x,h); y = y(Nh/2+1:end-Nh/2+1);
    
    x1 = zeros(Nx,1);
    x1(ind1) = a1;
    y1 = conv(x1,h); y1 = y1(Nh/2+1:end-Nh/2+1);
    
    x2 = zeros(Nx,1);
    x2(ind2) = a2;
    y2 = conv(x2,h); y2 = y2(Nh/2+1:end-Nh/2+1);
    
   
    corr_y_h =  xcorr(y,h)/norm(h)^2;
    corr_y_h = corr_y_h(Nx-Nh/2:end-Nh/2);
    
    figure(3);
    subplot(1,2,1);
    hold off
    stem(tx(ind_true)*Te,x_true,'or','linewidth',2)
    hold on
    plot(tx*Te,y,'b','linewidth',2)
%         plot(tx,y1,'k--','linewidth',2);
%      plot(tx,y2,'k--','linewidth',2);
   

    title('Convolution y = h*x');
    legend('x','y');
    xlabel('temps');
        set(gca,'fontsize',22,'box','on','ylim',[-1.5,1.5]);

    
    subplot(1,2,2);
    hold off
    stem(tx(ind_true)*Te,x_true,'or','linewidth',2)
    hold on
    plot(tx*Te,abs(corr_y_h),'b','linewidth',2)
    title('Filtre adapte |H''y|');
    legend('x','corr(y,h)');
    xlabel('temps');
    set(gca,'fontsize',22,'box','on','ylim',[-1.5,1.5]);
    z = y + sigmab*randn(Nx,1);
    
%     subplot(1,2,1);
%     set(gca,'fontsize',22);
%     hold off
%     stem(tx(ind_true),x_true,'or','linewidth',2)
%     hold on
%     plot(tx,z);
%     title('Donnees bruitees z = h*x + b');
%     legend('x','z');
%     xlabel('temps');
%     set(gca,'fontsize',22,'box','on','ylim',[-1.5,1.5]);
% 
%     corr_z_h = xcorr(z,h)/norm(h)^2;
%     corr_z_h = corr_z_h(Nx-Nh/2:end-Nh/2);
%     
%     subplot(1,2,2);
%     hold off
%     stem(tx(ind_true),x_true,'or','linewidth',2)
%     hold on
%     plot(tx,abs(corr_z_h),'linewidth',2)
%     title('Filtre adapte |H''z|');
%     legend('x','corr(z,h)');
%     xlabel('temps');
%     set(gca,'fontsize',22,'box','on','ylim',[-1.5,1.5]);
    drawnow
    pause;
    
    
end


%% 
%Cote mal pose

rng(0);
H = convmtx(h,560);
H = H(:,30:end-30);

ind  = sort(randperm(560,10));
x  = zeros(560,1);
x(ind) = randn(10,1);

y0 = H*x;
figure,
plot(y0);

hold on
stem(x,'r')

y = y0 + .01*randn(size(y0));

figure
plot(y0);
hold on
plot(y,'k')


figure
xinv = H\y;
stem(xinv)