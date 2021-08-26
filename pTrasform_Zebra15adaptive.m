close all;
clear all;
clc;

% rng(41001);
addpath './pLaplace';

f = imread('zebra_media_gmu.jpg');
f = double(rgb2gray(f));
% f = imresize(f,0.16);
f = imresize(f,0.04);
f = f - mean(f(:));
f = double(f)/double(max(f(:)));
u = f;
u = u - mean(u(:));
[row,col] = size(f);
h=figure();imshow(f,[])
h.InnerPosition(3)=col;
drawnow;
h.InnerPosition(4)=floor(h.InnerPosition(3)*90/64);
ha = gca;
set(ha,'position',[0 0 1 1]); 
h = gcf;
set(h,'color','w');

uini = u;



p = 1.5;
Delta_pu = lapi(u,p);
Jini = -Delta_pu(:)'*u(:);
J = Jini;

ut = lapi(u,p);
delta = 0.001;
% numOitr =1200000;
numOitr =80000;
uT = zeros([length(u(:)),numOitr]);
dtT = zeros([1,numOitr]);
tic
hwait = waitbar(0,'message');
for iii=1:1:numOitr
    if(mod(iii,numOitr/20)==0)
       figure(26)
       subplot(1,2,1);imagesc(u);colorbar;
       subplot(1,2,2);imagesc(ut);colorbar;
       drawnow;
        waitbar(iii/(numOitr),hwait,num2str(100*iii/(numOitr)));
    end
    uT(:,iii) = u(:);
    ut = lapi(u,p);
    dt = -delta*(ut(:)'*u(:))/(norm(ut(:))^2);
    dtT(iii) = dt;
    u = u + ut*dt;
    
end
close(hwait);
T = cumsum(dtT);
toc
%%


%% derivative
tic
duT = uT;
for iii=1:1:3
    duT = duT(:,2:1:end)-duT(:,1:1:end-1);
    duT = duT./dtT(iii:1:end-1);
end
toc

%%
T = T(1+3:1:end);
dtT = dtT(1:1:end-3);
phi = duT.*(T.^2);
phi = -phi/2;
testF = sum(phi.*dtT,2);
testF = reshape(testF,row,col);
figure();imshow(testF,[]);
figure();imagesc(f);colorbar;
figure();imagesc(testF);colorbar;
% figure();imagesc(testF+f);colorbar;
figure();imagesc(testF-f);colorbar;
% [~,~,numOitr]= size(FuT);
% % T = [0,T(1:end-1)];
% for iii=1:1:numOitr
%     phi(:,:,iii) = -FuT(:,:,iii)*((T(iii)).^(alpha))/gamma(alpha+1);
% end
% N =100
% phi = zeros(size(FuT));
% [~,~,numOitr]= size(FuT);
% % T = [0,T(1:end-1)];
% for iii=1:1:numOitr
%     phi(:,:,iii) = -FuT(:,:,iii)*((T(iii)).^(alpha))/gamma(alpha+1);
% end



%h = figure('Name',['der = ',num2str(alpha+1)]);plot(T,spec1);
%h.Children.Children(1).LineWidth = 8;
%grid on;
%h.Children.FontSize = 60;
%h.Children.TickLabelInterpreter = 'Latex';
%h.Children.YLim = [0,1.05*max(spec1)];
%h.Children.XLim = [T(1) 6.5];
%h.Children.XTick = [0:ceil(6.5/5):6.5];

%%
%%
%h = figure('Name',['the spectrum der = ',num2str(alpha+1)]);plot(T,spec1);
%h.Children.Children(1).LineWidth = 8;
%grid on;
%h.Children.FontSize = 60;
%h.Children.TickLabelInterpreter = 'Latex';
%h.Children.YLim = [0,1.05*max(spec1)];
%h.Children.XLim = [T(1) 4.2];
% h.Children.XLim = [T(1) 4.2];
%h.Children.XTick = [0:ceil(4.2/5):4.2];
% h.Children.XTick = [0:ceil(4.2/5):4.2];
%pause(0.00001);
%frame_h = get(handle(gcf),'JavaFrame');
%set(frame_h,'Maximized',1);
%drawnow
%ax_s=gca; outerpos = ax_s.OuterPosition;
%ti = ax_s.TightInset;
%left = outerpos(1) + ti(1);
%bottom = outerpos(2) + ti(2);
%ax_width = outerpos(3) - ti(1) - ti(3);
%ax_height = outerpos(4) - ti(2) - ti(4);
%ax_s.Position = [left bottom ax_width ax_height];

%% Reconstruction

% fsh = zeros(size(u));
% for iii=1:1:numOitr
%    fsh = fsh + phi(:,:,iii)*dt;
% end
% fsh = sum(phi,3)*dt;
% fsh = -real(fsh);%+imag(fsh);
% 
% h = figure('Name','residue');imagesc(uini - fsh);
% h.Children.XTick = [1028];
% h.Children.YTick = [1028];
% h = figure('Name','sh');imagesc(fsh);
% h.Children.XTick = [1028];
% h.Children.YTick = [1028];
% h= figure('Name','source');imagesc(uini);
% h.Children.XTick = [1028];
% h.Children.YTick = [1028];
% h=figure();imshow(fsh,[])
% h.InnerPosition(3)=col;
% drawnow;
% 
% 
% alecDec = 300;
% newPhi=zeros(size(f));
% for iii=1:1:numOitr/alecDec
%     newPhi(:,:,iii) = sum(phi(:,:,alecDec*(iii-1)+1:1:alecDec*iii),3);
% end
% phi = newPhi;
% T = dt*[0:alecDec:numOitr-1];
% [~,~,numOitr]= size(phi);
% for iii=1:1:numOitr
%     tempPhi = phi(:,:,iii);
%     spec1(iii) = abs(tempPhi(:)'*f(:));
% end
% minLen = min(length(T),length(spec1));
% T = T(1:1:minLen);
% spec1 = spec1(1:1:minLen);
% %     h.InnerPosition(4)=col;
% %ha = gca;
% %h.InnerPosition(4)=floor(h.InnerPosition(3)*row/col);
% %set(ha,'position',[0 0 1 1]); %[left bottom width height]
% %     set(ha,'OuterPosition',[0 0 1 1]); %[left bottom width height]
% %     set(ha,'Units','pixels');
% %     pos=get(ha,'position');
% %h = gcf;
% %set(h,'color','w');
% 
% %% filtering
% maxT = 82;
% tPoints = [0.015 0.075 0.2 1]*maxT;
% for kkk=1:1:length(tPoints)
%     fsh = zeros(size(u));
%     if kkk==1
%         firstInd = 1;
%         [lastInd] = find(abs(T-tPoints(1))==min(abs(T-tPoints(1))));
%     else
%         firstInd = find(abs(T-tPoints(kkk-1))==min(abs(T-tPoints(kkk-1))));
%         firstInd = firstInd(1);
%         lastInd = find(abs(T-tPoints(kkk))==min(abs(T-tPoints(kkk))));
%         lastInd = lastInd(end);
%     end
%     kkk
%     
%     for iii=firstInd:1:lastInd
%         fsh = fsh + phi(:,:,iii)*dt;
%     end
%     
%     fsh = -real(fsh);%+imag(fsh);
%     [row,col] = size(fsh);
% %     figure();imagesc(fsh);
%     h=figure();imshow(fsh,[])
%     h.InnerPosition(3)=col;
%     drawnow;
%     %     h.InnerPosition(4)=col;
%     ha = gca;
%     h.InnerPosition(4)=floor(h.InnerPosition(3)*row/col);
%     set(ha,'position',[0 0 1 1]); %[left bottom width height]
%     %     set(ha,'OuterPosition',[0 0 1 1]); %[left bottom width height]
%     %     set(ha,'Units','pixels');
%     %     pos=get(ha,'position');
%     h = gcf;
%     set(h,'color','w');
%     %     pos_fig=get(h,'OuterPosition');
%     %     set(h,'OuterPosition',[pos_fig(1:2) pos(3:4)]);
%     figure(86);plot(T(firstInd:1:end),spec1(firstInd:1:end));hold on;
% end
% 
% h=figure(86);hold off;
% for iii=1:1:length(h.Children.Children)
%     h.Children.Children(iii).LineWidth = 8;
% end
% grid on;
% h.Children.FontSize = 35;
% h.Children.TickLabelInterpreter = 'Latex';
% % h.Children.YLim = [0,1.05*max(spec1)];
% h.Children.YLim = [0,10*max(spec1)];
% h.Children.YScale = 'log';
% h.Children.XLim = [T(1) maxT+0.01];
% h.Children.XTick = [0:ceil((maxT+0.1)/5):maxT+0.1];
% h.Children.YLabel.String = '$|S(t)|$';
% h.Children.XLabel.String = '$t$';
% h.Children.XLabel.Interpreter = 'latex';
% h.Children.YLabel.Interpreter = 'latex';
% 
% h.Children.YTick = 10.^[floor(-log(max(spec1))-1):ceil((log(max(spec1)))/7):log(max(spec1))+1];
% % h.Children.XTick = [0:ceil(4.2/5):4.2];
% pause(0.00001);
% frame_h = get(handle(gcf),'JavaFrame');
% set(frame_h,'Maximized',1);
% drawnow
% ax_s=gca; outerpos = ax_s.OuterPosition;
% ti = ax_s.TightInset;
% left = outerpos(1) + ti(1);
% bottom = outerpos(2) + ti(2);
% ax_width = outerpos(3) - ti(1) - ti(3);
% ax_height = outerpos(4) - ti(2) - ti(4);
% ax_s.Position = [left bottom ax_width ax_height];
% h = legend(['$0\%-1.5\%$'],['$1.5\%-7.5\%$'],['$7.5\%-20\%$'],['$20\%-100\%$']);
% h.Interpreter = 'Latex';
% 
% 
