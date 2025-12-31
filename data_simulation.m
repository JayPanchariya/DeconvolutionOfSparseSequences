clear all
close all
clc
%%
Snr = 30;
load('dataNDT.mat')
z=conv(x,h);
N=length(z);
num=sum((z).^2)*10^(-Snr/10);
sigma=sqrt(num/N);
eps=sigma*randn(N,1);
z_Noisy=eps+z;

x_LS=(H'*H)\(H'*z);
x_LS_Noisy=(H' * H) \ (H' * z_Noisy);
%%
figure;
subplot(2,1,1);
plot(z);
title('Noise-free data z = Hxstar');
subplot(2,1,2);
plot(z_Noisy);
title(sprintf('Noisy data (SNR = %.1f dB)', Snr));
exportgraphics(gcf,'data_signals.png','Resolution',300);

figure;
plot(x); hold on;
plot(x_LS); hold on;
plot(x_LS_Noisy);
title('Least-squares solutions vs true x^\star');
legend('True x^\star','LS (noise-free)','LS (noisy)');
% exportgraphics(gcf,'LS_solutions.png','Resolution',300);

%% regularized solution
function z_star=soft_thres(z,mu)
z_star = sign(z) .* max(abs(z) - mu, 0);
end


function x_hat = ista(H,z,lambda,Q)
x_hat=zeros(size(H,2),1);
C=max(abs(eig(H'*H)));
tau=lambda/(2*C);

for q=1:Q
    x_hat=soft_thres(x_hat+(1/C)*H'*(z-H*x_hat),tau);
end

end

lambda=[0.001,0.01,0.1,1];
for l=1:length(lambda)
    x_ISTA = ista(H,z,lambda(l),10);
    x_ISTA_Noisy = ista(H,z_Noisy,lambda(l),10);
    figure;
    plot(x); hold on;
    plot(x_ISTA); hold on;
    plot(x_ISTA_Noisy);
    title(sprintf('Noisy data (lambda = %.1f )', lambda(l)));
    legend('True x^\star','ISTA (noise-free)','ISTA (noisy)');
end
%%

function x_hat = ista_conv(h,z,lambda,Q)
    h=h(:);
    N=length(z);
    P1=length(h);
    M=N-P1+1;
    x_hat=zeros(M,1);
    hminus = flip(h);
    C=max(abs(fft(h, N)).^2);
    tau=lambda/(2*C);

    for q = 1:Q
        Hx = conv(h, x_hat);    
        u  = z - Hx;             
        y  = conv(u, hminus, 'valid'); 
        x_hat = soft_thres(x_hat + (1/C)*y, tau);
    end
end


lambda=[0.001,0.01,0.1,1];
for l=1:length(lambda)
    x_ISTA = ista_conv(h,z,lambda(l),1000);
    x_ISTAconv = ista_conv(h, z, lambda(l), 1000);
    figure;
    plot(x); hold on;
    plot(x_ISTA); hold on;
    plot(x_ISTA_Noisy);
    title(sprintf('Noisy data (lambda = %.1f )', lambda(l)));
    legend('True x^\star','ISTAconv (noise-free)','ISTAconv (noisy)');
end
%%
load("data_aluminum.mat")
fs=100e6;
c =6380;

z1=z1(:);
z2=z2(:);

[~,i0] = max(abs(z1(1:min(length(z1),round(5e-6*fs)))));
W=300;
i1=max(1,i0-W);
i2=min(length(z1),i0+W);
h_al=z1(i1:i2);
h_al=h_al .* hann(length(h_al));
h_al=h_al / max(abs(h_al));

mu_list=[0.0001 0.0003 0.001 0.003 0.01 0.03 0.1];
Q=400;

best_mu1=NaN;
best_dn1=NaN;
best_x1 = [];
for mu = mu_list
    x1 = ista_conv(h_al, z1, mu, Q);
    [~,locs]= findpeaks(abs(x1),"MinPeakProminence",0.15*max(abs(x1)),"MinPeakDistance",round(0.2e-6*fs));
    if numel(locs)>= 3
        best_mu1= mu;
        best_dn1= median(diff(locs));
        best_x1= x1;
        break
    end
end

figure; plot(best_x1);
title(sprintf("z1 deconv (mu=%.4f), dn=%.1f samples", best_mu1, best_dn1));

best_mu2=NaN; 
best_dn2=NaN; 
best_x2=[];
for mu=mu_list
    x2=ista_conv(h_al, z2, mu, Q);
    [~,locs]=findpeaks(abs(x2),"MinPeakProminence",0.15*max(abs(x2)),"MinPeakDistance",round(0.1e-6*fs));
    if numel(locs)>=3
        best_mu2=mu;
        best_dn2=median(diff(locs));
        best_x2=x2;
        break
    end
end

figure; plot(best_x2);
title(sprintf("z2 deconv (mu=%.4f), dn=%.1f samples", best_mu2, best_dn2));

fprintf("z1: mu=%.4f, dn=%.1f samples\n", best_mu1, best_dn1);
fprintf("z2: mu=%.4f, dn=%.1f samples\n", best_mu2, best_dn2);


































%%





























%%
% figure;
% subplot(3,1,1);
% stem(x);
% title('True sparse sequence x^\star');
% subplot(3,1,2);
% stem(x_LS);
% title('Least-squares solution (noise-free data)');
% subplot(3,1,3);
% stem(x_LS_Noisy);
% title(sprintf('Least-squares solution (SNR = %.1f dB)', Snr));
% exportgraphics(gcf,'LS_solutions.png','Resolution',300);e

% function x_hat = ista(H,z,lambda,Q)
%     [~,M] = size(H);
%     x_hat = zeros(M,1);
% 
%     C = norm(H)^2;
% 
%     tau = lambda/(2*C);
% 
%     for q = 1:Q
%         x_hat = soft_thres( x_hat + (1/C) * (H'*(z - H*x_hat)), tau );
%     end
% end


% hminus=h(end:-1:1);
% 
% u=z-H*x;
% y=conv(u,hminus,'valid');
% 
% function x_hat = fista(H,z,lambda,Q)
% x_hat=zeros(size(H,2),1);
% u=z-H*x_hat;
% y=conv(u,hminus,'valid');
% C=max(abs(eig(H'*H)));
% tau=lambda/(2*C);
% 
% for q=1:Q
%     x_hat=soft_thres(x_hat+(1/C)*y,tau);
% end
% 
% end
% 
% 
% function x_hat = ista_conv(h,z,lambda,Q)
%     h = h(:);
%     N = length(z);
%     P1 = length(h);
%     M = N-P1+1;
%     x_hat = zeros(M,1);
%     hminus = flipud(h);
%     C = max(abs(fft(h, N)).^2);
%     tau = lambda/(2*C);
% 
%     for q = 1:Q
%         Hx = conv(h, x_hat);    
%         u  = z - Hx;             
%         y  = conv(u, hminus, 'valid'); 
%         x_hat = soft_thres(x_hat + (1/C)*y, tau);
%     end
% end
