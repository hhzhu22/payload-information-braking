function draw24(which)
% Primary artwork, R2018b. Standalone. Does not change the base workspace.
if nargin<1,which=4:24;end
base=fileparts(mfilename('fullpath')); dest=fullfile(base,'art');
if ~exist(dest,'dir'),mkdir(dest);end
logid=fopen(fullfile(dest,'matlab24.log'),'a');
fin=onCleanup(@()fclose(logid));
fprintf(logid,'\n%s | MATLAB %s | %s\n',datestr(now,30),version,computer);
% Fixed semantic palettes. D is reserved for the comparison laws.
D=[0 72 245;242 36 28;0 174 60;139 38 170;199 125 0;60 154 208;57 65 77]/255;
M=[5 126 123;98 65 174;212 86 0;50 105 186]/255;
G=[165 13 100;0 82 151;5 133 117]/255;
C=D;
nm={'Selector','Predict','RNMPC','DOB','Adapt','SetID','CT'};
R=@(x)dlmread(fullfile(base,'plot',[x '.csv']),',');
try
if any(which==4)
 C=M;
 f=sheet(179);x=dlmread(fullfile(base,'plot','F04a.csv'),',',1,0);
 assert(isequal(size(x),[3801 10]))
 a=panel([.091 .206 .393 .628]);axis([305.7 325.3 .860 1.026]);hor(1)
 t=x(:,1);keep=find(t==floor(t));
 stairs(t(keep),x(keep,2),'Color',[.52 .52 .52],'LineWidth',0.747)
 stairs(t(keep),x(keep,3),'Color',[.52 .52 .52],'LineWidth',0.747)
 h2=line13(t,x(:,5),C,1);h1=line13(t,x(:,4),C,2);
 % Only the crossing is annotated. Both traces use the entire grid.
 set(a,'XTick',[306 310 315 320 325],'YTick',[.88 .92 .96 1])
 lab('Entry time  T  (ms)','Certified loss bound')
 key([h1 h2],{'\delta = 0','\delta = -0.0095 N m'},[.091 .871 .393 .087],true)
 letter(f,.012,.924,'(a)')
 text(313.5,.981,'307.705 ms','FontSize',9)
 plot([313.3 307.705],[.983 .999905],'k-','LineWidth',0.531)
 text(306.7,.885,'Whole ticks','FontSize',8.9,'Color',[.27 .27 .27])
 plot([313 315.89],[.886 .941325],'k-','Color',[.38 .38 .38],'LineWidth',0.522)
 a=panel([.590 .206 .393 .628]);axis([.128 .201 .866 .934])
 t=R('biaslim');t(1,1)=.128;
 h1=plot([.128 .201],[t(1,4) t(1,4)],'Color',C(1,:),'LineWidth',1.215);
 for i=1:5
  h2=plot(t(i,1:2),t(i,[3 3]),'Color',C(2,:),'LineWidth',1.008);
  plot(t(i,2),t(i,3),'o','MarkerSize',4.23,'MarkerFaceColor','w','Color',C(2,:),'LineWidth',0.666)
  if i>1,plot(t(i,1),t(i,3),'o','MarkerSize',3.87,'MarkerFaceColor',C(2,:),'Color',C(2,:),'LineWidth',0.666);end
  if i<5,plot(t(i,[2 2]),t([i i+1],3),':','Color',C(2,:),'LineWidth',0.693);end
 end
 % A filled marker is the attained value at the jump.
 set(a,'XTick',.13:.02:.19,'YTick',.87:.015:.93)
 lab('Offset bound (N m)','Bound at 325 ms')
 key([h2 h1],{'First reading','Contrast'},[.590 .871 .393 .087],true)
 letter(f,.507,.924,'(b)')
 text(.131,.922,'Equal bounds','FontSize',9.1);
 text(.131,.915,'0.1471 to 0.1597','FontSize',8.4);
 plot([.151 .153],[.91 .880],'k-','LineWidth',0.54)
 emit(f,dest,'F04_margin',logid)
end
if any(which==5)
 f=sheet(252);C=M;
 x=R('F05_paired');mdata=R('F05_mass');Z=R('F05_extra');
 assert(isequal(size(Z),[1017 3201])&&sum(Z(:))==sum(x(:,3))&&sum(x(:,4))==0&&sum(Z(:))==3387268);
 a=panel([.091 .617 .393 .274]);axis([-1.32 1.32 -1.3 36.5]);
 h1=line13(x(:,1),x(:,2)/512.16,C,2);h2=line13(x(:,1),sum(x(:,2:3),2)/512.16,C,3);
 h3=line13([-1.27 1.27],[0 0],C,1);
 % Continuous lines join computed offset evaluations.
 set(a,'XTick',[-1.27 -.6 0 .6 1.27],'YTick',0:10:30);
 lab('Common offset  \beta  (N m)','Failures (%)');letter(f,.01,.936,'(a)')
 key([h1 h2 h3],{'27 ms','45 ms','Contrast'},[.092 .922 .38 .05],true)
 % Two equal-scale windows contain every nonzero cell. No interpolation.
 windows=[589 1017 1 1201;1 429 2001 3201];
 recorded=zeros(size(Z));fullX=.599875+(0:3201)*.00025;fullY=-1.27125+(0:1017)*.0025;
 for b5=1:2
  rows=windows(b5,1):windows(b5,2);cols=windows(b5,3):windows(b5,4);
  r5=[.576+.202*(b5-1) .617 .149 .274];a=panel(r5);
  grid5vector(a,Z(rows,cols),fullX(cols(1)),fullY(rows(1)));
  recorded(rows,cols)=Z(rows,cols);
  axis([fullX(cols(1)) fullX(cols(end)+1) fullY(rows(1)) fullY(rows(end)+1)]);
  set(a,'YDir','normal','FontSize',8.4,'TickLength',[.018 .018]);
  if b5==1
   set(a,'XTick',[.6 .7 .8 .9],'YTick',[.2 .7 1.2]);
   ylabel('\beta  (N m)','FontSize',9.2);letter(f,.503,.936,'(b)');
  else
   set(a,'XTick',[1.1 1.2 1.3 1.4],'YTick',[-1.2 -.7 -.2]);
   cb=colorbar;set(cb,'Units','normalized','Position',[.940 .617 .015 .274],'FontSize',8.4,'Ticks',0:4:16);
   set(a,'Position',r5);
  end
 end
 assert(isequal(recorded,Z));assert(sum(recorded(:))==3387268)
 fprintf(logid,'F05 all %d cells verified including the zero exterior. Positive and negative windows: %d and %d.\n',numel(Z),sum(sum(Z(589:end,1:1201))),sum(sum(Z(1:429,2001:end))));
 annotation(f,'textbox',[.542 .902 .419 .065],'String','Failures only at 45 ms','HorizontalAlignment','center','VerticalAlignment','middle','FontName','Times New Roman','FontSize',9.6,'EdgeColor','none','Margin',0);
 annotation(f,'textbox',[.586 .513 .330 .053],'String','Payload (kg)','HorizontalAlignment','center','VerticalAlignment','middle','FontName','Times New Roman','FontSize',9.6,'EdgeColor','none','Margin',0);
 a=panel([.091 .147 .393 .274]);axis([.592 1.408 .19 1.88]);hor(1)
 m=mdata(:,1);assert(numel(m)==3201);
 h1=line13(m,mdata(:,2),C,2);h2=line13(m,mdata(:,3),C,3);
 h3=line13(m,mdata(:,6),C,1);
 key([h1 h2 h3],{'-1.27','+1.27','Contrast'},[.092 .450 .386 .05],true)
 set(a,'XTick',.6:.2:1.4,'YTick',[.4 .7 1 1.3 1.6])
 lab('Payload (kg)','Worst observed loss');letter(f,.01,.462,'(c)')
 for j=1:2
  left=.590+.207*(j-1);
  a=panel([left .147 .186 .274]);
  lo=943+106*(j-1);k=round(4000*m)/4;ix=find(k>=lo&k<=lo+7);assert(numel(ix)==29);
  axis([lo-.45 lo+7.45 -1 17]);set(a,'XTick',lo+1:2:lo+7,'YTick',0:4:16,'FontSize',8.6)
  h1=stairs(k(ix),mdata(ix,8),'Color',C(1,:),'LineWidth',1.07);h2=stairs(k(ix),mdata(ix,9),'Color',C(4,:),'LineWidth',1.07);
  % Transitions are shown only at tested masses.
  if j==1
   ylabel('Heavy choices (of 16)');letter(f,.5,.462,'(d)')
  else
   set(a,'YTickLabel',[]);key([h1 h2],{'Sign','Balanced'},[.640 .450 .289 .05],true);
  end
 end
 annotation(f,'textbox',[.656 .003 .26 .061],'String','Payload (g)','HorizontalAlignment','center','FontName','Times New Roman','FontSize',9.6,'EdgeColor','none','Margin',0)
 emit(f,dest,'F05_work',logid)
end
if any(which==7)
 C=G;
 f=sheet(211);x=dlmread(fullfile(base,'plot','B_aligned.csv'),',',1,0);
 q=dlmread(fullfile(base,'plot','B_pairs_L.csv'),',',1,0);
 assert(size(q,1)==2400 && sum(q(:,5)<0)==2399 && sum(q(:,5)<0 & q(:,6)>0)==1915 && sum(q(:,7))==334);
 assert(isequal(q(:,8),q(:,9)) && sum(q(:,8))==2379);
 % Equal plot boxes. The archive stores direct = 1, four-step = 4.
 a=panel([.091 .177 .393 .661]);axis([47 153 -4 105]);
 plot([47 92],[50 50],'k--','LineWidth',.612,'HandleVisibility','off');
 for k=1:2
   j=3-k;z=x(x(:,1)==1 & x(:,3)==3*k-2,:);z=sortrows(z,2);
   assert(isequal(z(:,2),(48:152)'))
   h(k)=line13(z(:,2),z(:,4)/24,C,j);
 end
 set(a,'XTick',[48 64 80 96 112 128 152],'YTick',0:25:100);
 lab('Switch time  s  (ms)','Failures (%)');letter(f,.008,.911,'(a)')
 key(h,{'Direct','Four ticks'},[.118 .866 .335 .080],true);clear h
 a2=panel([.292 .280 .170 .302]);axis([75.7 83.3 10 94]);hor(50)
 for k=1:2
   j=3-k;z=x(x(:,1)==1 & x(:,3)==3*k-2 & x(:,2)>=76 & x(:,2)<=83,:);z=sortrows(z,2);
   line13(z(:,2),z(:,4)/24,C,j);dots(z(:,2),z(:,4)/24,1:8,C,j)
 end
 set(a2,'XTick',[76 79 83],'YTick',[25 50 75],'FontSize',8.1)
 a=panel([.590 .177 .393 .661]);axis([-7.7 .42 -.49 1.18]);hor(0);ver(0);
 set(a,'XTick',-7:1:0,'YTick',[-.4 0 .4 .8 1.1]);
 ii=q(:,7)==1;h1=plot(q(~ii,5),q(~ii,6),'.','MarkerSize',3.9,'Color',[0 .368 .607]);
 h2=plot(q(ii,5),q(ii,6),'o','MarkerSize',2.8,'LineWidth',.55,'Color',[.763 .302 0]);
 key([h1 h2],{'Other pairs','Entry to late'},[.607 .866 .360 .080],true)
 lab('D_T  (mrad/s)','D_{pk}  (mrad/s)');letter(f,.512,.911,'(b)')
 emit(f,dest,'F07_timing',logid)
end

C=D;
if any(which==11)
 clear h;f=sheet(258);z=R('G_incidence');t=z(:,1);
 pairs=dlmread(fullfile(base,'plot','onset_pairs.csv'),',',1,0);
 ev=dlmread(fullfile(base,'plot','onset_events.csv'),',',1,0);
 a=panel([.093 .557 .886 .340]);axis([151 421 -2 49])
 h(1)=line13([153 420],[0 0],C,1);
 for j=2:3
  ar=sort(ev(ev(:,2)==j-1,12));n=numel(ar);
  [tx,ty]=stairs([153;ar;420],[0;(1:n)';n]);h(j)=line13(tx,ty,C,j);
  dots(ar,(1:n)',4:5:n,C,j);
 end
 set(a,'XTick',[153 180 210 240 270 300 330 360 390 420],'YTick',0:10:40)
 ylabel('Cumulative count');tag('(a)');xlabel('Time (ms)')
 key(h,nm(1:3),[.221 .921 .57 .064],true);clear h
 a=panel([.093 .133 .474 .256]);axis([149 421 -.3 11.4])
 for j=2:3
  y=z(:,2*j);ii=y>0;tt=t(ii);vv=y(ii);
  for k=1:numel(tt)
   plot([tt(k) tt(k)],[0 vv(k)],'-','LineWidth',0.9,'Color',C(j,:));
  end
  if j==2,plot(tt,vv,'s','MarkerSize',4.32,'Color',C(j,:),'MarkerFaceColor','w','LineWidth',0.72);
  else,plot(tt,vv,'^','MarkerSize',3.42,'Color',C(j,:),'MarkerFaceColor',C(j,:),'LineWidth',0.63);end
 end
 set(a,'XTick',[153 200 250 300 350 420],'YTick',0:5:10)
 lab('First violating tick (ms)','New cases');letter(f,.012,.398,'(b)')
 a=panel([.695 .133 .284 .256]);set(a,'YScale','log');axis([0 27 .01 240])
 hor(1);w=sortrows(pairs(pairs(:,10)==0,:),6);
 assert(size(w,1)==26)
 for j=1:26
  ix=2+(w(j,11)<0);mk='s';if ix==3,mk='^';end
  fc='w';if w(j,9)==1,fc=C(ix,:);end
  plot(j,w(j,6),mk,'Color',C(ix,:),'LineWidth',0.774,'MarkerFaceColor',fc,'MarkerSize',3.87);
 end
 set(a,'XTick',[1 5 10 15 20 26],'YTick',[.01 1 100],'YTickLabel',{'0.01','1','100'})
 lab('Pair rank','Time gap (ms)');letter(f,.580,.398,'(c)')
 emit(f,dest,'F11_onset',logid)
end



time18(which,base,dest,C,logid);
two18(which,base,dest,C,logid);
if any(which==14)
 clear h;f=sheet(357);x=R('signed');t=x(:,1);
 for j=1:6
  a=panel([.108+.49*mod(j-1,2) .109+.293*(2-floor((j-1)/2)) .36 .205]);
  for k=1:3,h(k)=line13(t,x(:,j+1+6*(k-1)),C,k);end
  xlim([0 160]);hor(0);set(a,'XTick',0:40:160)
  text(.93,.78,['Joint ' num2str(j)],'Units','normalized','HorizontalAlignment','right','FontSize',9.4)
  if j>4,xlabel('Time (ms)');end
  if mod(j,2)==1,ylabel('Velocity (mrad/s)');end
 end
 key(h,nm(1:3),[.223 .921 .609 .056],true);clear h
 emit(f,dest,'S04_joints',logid)
end
if any(which==15)
 C=[211 85 4;59 78 103]/255; f=sheet(320);x=R('torque');t=x(:,1);
 for j=1:3
  for k=1:2
   a=panel([.115+.48*(k-1) .126+.283*(3-j) .365 .206]);
   ix=1+(j-1)*12+k;v=x(:,ix+6);y=x(:,ix);
   h1=stairs(t,v,'Color',C(2,:),'LineWidth',0.954);h2=stairs(t,y,'Color',C(1,:),'LineWidth',0.99);
   xlim([0 110]);if j==3,xlabel('Time (ms)');end
   if k==1,ylabel([nm{j} ' (N m)']);end
   if j==1,title(['Joint ' num2str(k)],'FontSize',10);end
  end
 end
 key([h1 h2],{'Command u_k','Incoming torque \tau_{k-1}'},[.194 .938 .662 .043],true)
 emit(f,dest,'S05_input',logid);C=D;
end
if any(which==16)
 f=sheet(274);x=R('peaks_sorted');n=size(x,1);
 a=panel([.103 .155 .432 .697]);set(a,'XScale','log','YScale','log');axis([.07 2.7 .00022 1.4]);ver(.5)
 for j=1:7
  y=(n:-1:1)'/n;h(j)=stairs(flipud(x(:,j+1)),flipud(y),'LineWidth',0.972,'Color',C(j,:));
 end
 set(a,'XTick',[.1 .2 .5 1 2],'YTick',[.001 .01 .1 1]);lab('Peak speed (mrad/s)','Fraction at or above peak')
 key(h,nm,[.049 .898 .91 .055],true);clear h
 x=R('contrast');
 for k=1:2
  a=panel([.695 .174+.389*(2-k) .261 .253]);ix=(1:3)+3*(k-1);
  for j=1:3
   i=ix(j);plot(x(i,2:3),[j j],'-','LineWidth',1.26,'Color',C(i+1,:));plot(x(i,1),j,'o','Color',C(i+1,:),'MarkerFaceColor',C(i+1,:),'MarkerSize',3.87);
  end
  set(a,'YDir','reverse','YLim',[.45 3.55],'YTick',1:3,'YTickLabel',nm(ix+1))
  if k==1,xlim([.02 .07]);title('Mean paired difference','FontSize',9.5);else,xlim([0 .64]);xlabel('Other - selector (mrad/s)');end
 end
 emit(f,dest,'S06_distribution',logid)
end
if any(which==17)
 clear h;f=sheet(345);x=R('profile');t=x(:,1);v=R('exemplar');
 for j=1:3
  a=panel([.135 .108+.287*(3-j) .83 .213]);
  for k=1:3
   if j==3,h(k)=line13(v(v(:,1)>=153,1),v(v(:,1)>=153,k+1),C,k);
   else,h(k)=line13(t,x(:,(k-1)*5+1+j),C,k);end
  end
  xlim([153 419]);set(a,'XTick',[153 200 250 300 350 400]);if j==3, xlabel('Time (ms)');end
  if j==1,ylabel({'Median speed','(mrad/s)'});elseif j==2,ylabel({'P95 speed','(mrad/s)'});else,ylabel({'Position error','(mrad)'});end
 end
 key(h,nm(1:3),[.20 .92 .65 .06],true);emit(f,dest,'S07_profile',logid);clear h
end
if any(which==18)
 f=sheet(308);x=R('update');a=panel([.125 .146 .836 .72]);hold on;
 scatter(x(:,1),x(:,2),5.67,[.52 .60 .67],'filled');ii=x(:,3)==1;scatter(x(ii,1),x(ii,2),7.29,[.78 .15 .44],'filled');
 lab('Change in absolute mass error (g)','Change in peak speed (mrad/s)');hor(0);ver(0);
 key([],{'Unchanged classification','New failure'},[.16 .898 .74 .068],true);
 emit(f,dest,'S08_pairs',logid);
end
if any(which==19)
 f=sheet(323);stimulus(R('step'),1,C,[170 275],'(a)  Step',false);
 stimulus(R('sinusoid'),2,C,[170 400],'(b)  Sinusoid',false);
 emit(f,dest,'S09_dist',logid)
end
if any(which==20)
 f=sheet(320);stimulus(R('age'),1,C,[170 420],'(a)  Changing command age',true);
 stimulus(R('age8'),2,C,[170 420],'(b)  Paired violation',true);
 emit(f,dest,'S10_age',logid)
end
if any(which==21)
 f=sheet(310);e=-100:100;u=-20:20;
 for j=1:3
  a=panel([.122 .134+.293*(3-j) .733 .217]);
  m=[8 10 12];y=R(['mass' num2str(m(j))]);imagesc(u,e,y,[0 70]);set(a,'YDir','normal','XTick',-20:10:20,'YTick',[-100 0 100]);
  axis([-20.5 20.5 -100.5 100.5]);colormap(a,cmap13());ver(0);ylabel('Error (g)');
  text(.86,.81,sprintf('%.1f kg',m(j)*.1),'Units','normalized','FontSize',9.1,'BackgroundColor','w')
  if j==3,xlabel('s - L (ms)');end
 end
 cb=colorbar;set(cb,'Position',[.89 .136 .023 .8]);ylabel(cb,'Change in peak speed (mrad/s)')
 emit(f,dest,'S11_maps',logid)
end
if any(which==22)
 f=sheet(293);
 for j=1:2
  if j==1,x=R('pulse');span=[176 212];else,x=R('square');span=[333 370];end
  for k=1:2
   a=panel([.118+.49*(j-1) .138+.411*(2-k) .357 .277]);u=x(:,1);take=u>=span(1)&u<=span(2)&abs(round(u)-u)<1e-7;
   for m=1:3
    v=x(:,4*m+2);if k==2,v=x(:,4*m+3);end
    h(m)=stairs(u(take),v(take),'Color',C(m,:),'LineWidth',0.972);
   end
   xlim(span)
   if k==1
    ylabel({'Command change','(\muN m)'});if j==1,title('Pulse','FontSize',10);else,title('Square wave','FontSize',10);end
   else
    ylabel({'Joint 2 command','(N m)'});xlabel('Time (ms)')
   end
  end
 end
 key(h,nm(1:3),[.204 .925 .61 .044],true);clear h
 emit(f,dest,'S12_commands',logid)
end
if any(which==23)
 f=sheet(205);C=M;clear h
 a=panel([.106 .21 .351 .635]);axis([309 352 .255 1.25]);hor(1)
 x=R('example');x=x(x(:,1)<=352,:);h1=line13(x(:,1),x(:,2),C,2);h2=line13(x(:,1),x(:,3),C,1);
 set(a,'XTick',[309 320 330 340 352],'YTick',[.3 .5 .7 1 1.2])
 key([h1 h2],{'Single, -1.27','Contrast'},[.082 .887 .406 .085],true)
 lab('Time (ms)','Instantaneous loss');letter(f,.012,.919,'(a)')
 C=G;x=dlmread(fullfile(base,'plot','B_aligned.csv'),',',1,0);
 a=panel([.604 .21 .356 .635]);axis([-20.5 4.5 -3 104]);ver(0);
 for k=1:2
  j=3-k;z=sortrows(x(x(:,1)==0 & x(:,3)==1+3*(k-1)&x(:,2)>=-20,:),2);t=z(:,2);
  h(k)=line13(t,z(:,6)/24,C,j);dots(t,z(:,6)/24,1:numel(t),C,j)
 end
 set(a,'XTick',-20:4:4,'YTick',0:25:100);lab('s - L (ms)','Failures (%)');letter(f,.50,.92,'(b)')
 z=sortrows(x(x(:,1)==0&x(:,3)==1&x(:,2)>=-20,:),2);plot(z(:,2),z(:,4)/24,'k-','LineWidth',.95)
 text(-19,85,'Direct, total','FontSize',9.3);text(-15,40,'Late only','FontSize',9.3)
 key(h,{'Direct','Four ticks'},[.62 .887 .325 .085],true)
 emit(f,dest,'S13_checks',logid)
end
fprintf(logid,'VERIFIED requested artwork\n');
catch err
 fprintf(logid,'%s\n',getReport(err,'extended','hyperlinks','off'));rethrow(err)
end
end


function f=sheet(H)
f=figure('Visible','off','Units','points','Position',[22 22 470 H],'Color','w','Renderer','painters','PaperUnits','points','PaperSize',[470 H],'PaperPosition',[0 0 470 H]);
set(f,'DefaultAxesFontName','Times New Roman','DefaultTextFontName','Times New Roman','DefaultAxesFontSize',9.6,'DefaultTextFontSize',9.6,'DefaultAxesLineWidth',.67,'DefaultAxesTickDir','in','DefaultAxesBox','on','DefaultAxesLayer','top')
end
function a=panel(rect)
a=axes('Units','normalized','Position',rect,'XColor',[.1 .1 .1],'YColor',[.1 .1 .1],'ZColor',[.1 .1 .1]);
hold(a,'on');set(a,'TickLength',[.013 .018]);
end
function h=line13(t,y,C,j)

h=plot(t,y,'-','LineWidth',1.071,'Color',C(j,:));
end
function dots(t,y,idx,C,j)
st='os^dv<>';
plot(t(idx),y(idx),st(j),'LineStyle','none','Color',C(j,:),'LineWidth',0.783,'MarkerFaceColor','w','MarkerSize',3.87,'HandleVisibility','off');
end
function hor(y)
plot(xlim,[y y],'k--','LineWidth',0.612,'HandleVisibility','off')
end
function ver(t)
plot([t t],ylim,':','Color',[.2 .2 .2],'LineWidth',0.702,'HandleVisibility','off')
end
function lab(x,y)
xlabel(x);ylabel(y)
end
function letter(f,x,y,s)
annotation(f,'textbox',[x y-.031 .057 .057],'String',s,'FitBoxToText','on','FontSize',10,'FontWeight','bold','FontName','Times New Roman','Margin',0,'EdgeColor','none')
end
function tag(s)
a=gca;r=a.Position;letter(gcf,.016,r(2)+r(4)-.013,s);
end
function key(h,n,pos,wide)
if isempty(h),lg=legend(n);else,lg=legend(h,n);end
if nargin>3&&wide,set(lg,'Orientation','horizontal');end
set(lg,'Box','off','FontSize',9.25,'FontName','Times New Roman','AutoUpdate','off');
if ~wide || abs(pos(2)-.839)<1e-5 || abs(pos(2)-.868)<1e-5
 set(lg,'Box','on','LineWidth',.50,'EdgeColor',[.12 .12 .12],'Color','white');
end
lg.ItemTokenSize=[17 8];set(lg,'Units','normalized','Position',pos)
end
function c=blue18(n)
% ColorBrewer Blues 9. Only the palette, never the sampled data, is interpolated.
b=[247 251 255;222 235 247;198 219 239;158 202 225;107 174 214;66 146 198;33 113 181;8 81 156;8 48 107]/255;
c=interp1(0:8,b,linspace(0,8,n));
end
function c=cmap13()
c=interp1([0 .25 .48 .74 1],[.96 .973 .988;.64 .847 .88;.20 .66 .67;.055 .38 .57;.12 .13 .35],linspace(0,1,240));
end
function stimulus(x,k,C,t,head,age)
l=.113+.492*(k-1);width=.363;ind=x(:,1)>=t(1)&x(:,1)<=t(2);
a=panel([l .743 width .139]);nd=x(:,1);
if age
 sel=abs(nd-round(nd))<1e-7;stairs(nd(sel),x(sel,3),'k-','LineWidth',1.035);ylim([1.6 4.4]);set(a,'YTick',2:4);ylabel('Age (ms)')
else
 sel=abs(nd-round(nd))<1e-7;stairs(nd(sel),x(sel,2),'k-','LineWidth',1.035);ylim([-68 68]);set(a,'YTick',[-50 0 50]);ylabel({'Torque','(\muN m)'})
end
xlim(t);title(head,'FontSize',10.1,'FontWeight','normal')
for p=1:2
 if p==1,a=panel([l .426 width .224]);else,a=panel([l .122 width .202]);end
 for j=1:3
  cc=4+(j-1)*4;v=x(:,cc);
  if p==2,v=x(:,cc+1);if age,v=v/1e3;end;end
  h(j)=line13(nd(ind),v(ind),C,j);
 end
 xlim(t);if p==2,lim=ylim;ylim([-.04 1.08]*lim(2));end
 if p==1,ylim([0 .62]);hor(.5);ylabel({'Speed','(mrad/s)'});
 else
  if age,ylabel({'Paired change','(mrad/s)'});else,ylabel({'Paired change','(\murad/s)'});end
  xlabel('Time (ms)')
 end
end
if k==2,key(h,{'Selector','Predict','RNMPC'},[.215 .94 .62 .047],true);end
end
function emit(f,ds,n,id)
drawnow;
ln=findall(f,'Type','line');
for j=1:numel(ln)
 cc=get(ln(j),'Color');if numel(cc)==3 && cc(1)==0 && cc(3)==0 && cc(2)>0,assert(cc(2)==1);end
end
sf=findall(f,'type','surface');
for j=1:numel(sf),assert(strcmpi(get(sf(j),'EdgeColor'),'none'));end
path=fullfile(ds,n);
if strcmp(n,'F08_grid')
 assert(numel(sf)==2)
 for k=1:2
  assert(isequal(get(sf(k),'FaceAlpha'),1) && strcmpi(get(sf(k),'EdgeColor'),'none'))
  assert(strcmpi(get(get(sf(k),'Parent'),'Box'),'off'))
 end
 set(f,'Renderer','opengl','InvertHardcopy','off');
 drawnow
 print(f,[path '.pdf'],'-dpdf','-opengl','-r600');
 fprintf(id,'Two solid surfaces: FaceAlpha=1, EdgeColor=none, Box=off. 600 dpi OpenGL.\n');
else
 print(f,[path '.pdf'],'-dpdf','-painters','-r600');
end
savefig(f,[path '.fig']);
n1=numel(findall(f,'type','axes'));close(f);
g=openfig([path '.fig'],'invisible');n2=numel(findall(g,'type','axes'));assert(n1>0&&n2==n1);
if strcmp(n,'F08_grid')
 ss=findall(g,'Type','surface');assert(numel(ss)==2);
 for k=1:2,assert(get(ss(k),'FaceAlpha')==1&&strcmpi(get(ss(k),'EdgeColor'),'none'));end
end
close(g)
fprintf(id,'%s axes=%d PDF and FIG verified\n',n,n1);
disp(['Saved ' n]);
end


function time18(which,base,dest,C,logid)
readT=@(s)dlmread(fullfile(base,'plot',['t' s '.csv']),',',1,0);
nm={'Selector','Predict','RNMPC'};
if any(which==6)
 D=C;Q=[211 85 4;59 78 103]/255;M=[132 43 172;0 132 112]/255; f=sheet(348);x=readT('06k');y=readT('06');z=readT('06rate');k=x(:,1);t=y(:,1);
 ticks=[205 210 216 219 225 232 238 243 252 260 269];
 for j=1:4
  pos=[.786 .181;.564 .181;.342 .181;.120 .181];
  C=M;if j==2,C=Q;end
  a=panel([.135 pos(j,1) .826 pos(j,2)]);xlim([205 269]);set(a,'XTick',ticks)
  if j~=4,set(a,'XTickLabel',[]);end
  if j==1
   ylim([1.355 1.405]);hor(1.4);ver(216);ver(232);
   h1=stairs(k,x(:,2),'Color',C(2,:),'LineWidth',1.098);
   h2=stairs(k,x(:,3),'Color',C(1,:),'LineWidth',1.098);
   dots(k,x(:,3),find(k==216|k==232),C,1);
   set(a,'YTick',[1.36 1.38 1.4]);ylabel('Mass (kg)');tag('(a)')
   key([h1 h2],{'Frozen','Updated'},[.652 .839 .278 .048],true);
  elseif j==2
   ylim([-6 98]);ver(216);ver(219);ver(232);
   h1=stairs(k,x(:,4),'Color',C(2,:),'LineWidth',1.035);
   h2=stairs(k,x(:,5),'Color',C(1,:),'LineWidth',1.107);
   for d=1:2
    ix=k>=(216+3*(d-1));xx=k(ix);yy=x(ix,3+d);
    plot(xx,yy,'.','Color',C(3-d,:),'MarkerSize',4.05,'HandleVisibility','off');
   end
   set(a,'YTick',[0 30 60 90]);ylabel({'Torque change','(mN m)'});tag('(b)')
   key([h1 h2],{'Issued','Applied'},[.749 .636 .175 .086],false)
  elseif j==3
   ylim([-.04 .995]);
   patch([237.475 252.644 252.644 237.475],[.5 .5 .995 .995],[1 .941 .864],'EdgeColor','none','HandleVisibility','off');
   hor(.5);ver(216);ver(219);ver(232);
   line13(t,y(:,2),C,2);line13(t,y(:,3),C,1);
   [~,iu]=max(y(:,3));[~,ifz]=max(y(:,2));dots(t,y(:,3),iu,C,1);dots(t,y(:,2),ifz,C,2)
   text(244.4,.84,'243 ms','Color',C(1,:),'FontSize',9.3)
   text(254,.669,'252 ms','Color',C(2,:),'FontSize',9.3)
   text(206,.62,'Limit','FontSize',9);text(220.3,.79,'15.169 ms','FontSize',9.1,'Color',[.59 .24 .04])
   set(a,'YTick',[0 .25 .5 .75]);ylabel({'Speed norm','(mrad/s)'});tag('(c)')
  else
   ylim([-.155 .155]);hor(0);ver(216);ver(219);ver(232)
   line13(z(:,1),z(:,2),C,2);line13(z(:,1),z(:,3),C,1);
   set(a,'YTick',[-.1 0 .1]);lab('Time (ms)',{'Speed slope','(rad/s^2)'});tag('(d)')
  end
 end
 ax=findall(f,'Type','axes');assert(numel(ax)==4);
 for m=1:4
  pp=get(ax(m),'Position');assert(abs(pp(3)-.826)<1e-5 && abs(pp(4)-.181)<1e-5);
 end
 fprintf(logid,'Fig. 6 all four axes: width 0.826, height 0.181\n');
 emit(f,dest,'F06_update',logid)
 C=D;
end
if any(which==9)
 f=sheet(190);x=readT('09');t=x(:,1);u=x(:,2:4);
 a=panel([.099 .190 .872 .751]);axis([0 153 -35 555]);hor(0)
 for j=1:3
  h(j)=line13(t,u(:,j),C,j);
 end
 set(a,'XTick',[0 20 40 60 80 100 120 153]);lab('Time (ms)','Joint 1 velocity (mrad/s)')
 key(h,nm,[.706 .711 .221 .207],false);clear h
 rectangle('Position',[60 -12 45 45],'EdgeColor',[.25 .25 .25],'LineWidth',0.63)
 plot([60 60.36],[33 104.84],'k-','LineWidth',0.495);plot([105 142.83],[33 104.84],'k-','LineWidth',0.495)
 a=panel([.443 .368 .470 .318]);axis([60 105 -9 30]);hor(0)
 ii=t>=60&t<=105;
 for j=1:3
  line13(t(ii),u(ii,j),C,j);[~,at]=min(u(:,j));dots(t,u(:,j),at,C,j)
 end
 set(a,'XTick',[60 70 80 90 100 105],'YTick',[-8 0 10 20 30],'FontSize',8.8)
 text(73,21,'Zero crossings (ms)','FontSize',9.1);text(73,13,'66.485 / 73.662 / 73.103','FontSize',8.8)
 emit(f,dest,'F09_brake',logid)
end
if any(which==10)
 f=sheet(243);x=readT('10');t=x(:,1);u=x(:,2:4);
 y=readT('10peak');z=readT('10rate');cc=readT('_cross');
 assert(size(y,1)==7001 && max(abs(y(:,1)-(395:.001:402)'))<1e-8);
 assert(size(x,1)==26701 && max(abs(t-(153:.01:420)'))<1e-8);
 [am,jm]=max(y(:,3:4),[],1);
 assert(all(abs(y(jm,1)-399)<1e-8) && all(abs(am-[.6348 .6236])<.000051))
 assert(max(y(:,2))<.425 && all(abs(max(u,[],1)-[.3393 .6348 .6236])<.000051))
 main=[.099 .148 .872 .743]; zoom=[.260 .606 .396 .253];
 a=panel(main);axis([153 420 0 .95]);hor(.5);
 for j=1:3,h(j)=line13(t,u(:,j),C,j);end
 set(h(3),'LineStyle','--','LineWidth',.93)
 set(a,'XTick',[153 200 250 300 350 390 420],'YTick',[0 .2 .4 .5 .6 .8])
 ylabel('Speed norm (mrad/s)');xlabel('Time (ms)')
 key(h,nm,[.297 .918 .469 .060],true);clear h
 text(158,.540,'Limit','FontSize',9)
 rectangle('Position',[395 .425 7 .257],'EdgeColor',[.19 .19 .19],'LineWidth',.655)
 % Guide lines join the exact time/speed window with its magnification.
 projx=@(t0) main(1)+main(3)*(t0-153)/267;projy=@(v0) main(2)+main(4)*v0/.95;
 for k=0:1
   annotation(f,'line',[zoom(1)+zoom(3) projx(395+7*k)],[zoom(2)+zoom(4)*k projy(.682)],'LineWidth',.61,'Color',[.26 .26 .26])
 end
 a=panel(zoom);axis([395 402 .425 .682]);hor(.5);ver(399)
 for j=2:3
  hh=line13(y(:,1),y(:,j+1),C,j);if j==3,set(hh,'LineStyle','--','LineWidth',.93);end
  d=cc(cc(:,1)==10 & cc(:,2)==j,:); xx=(d(:,8)+d(:,9))/2;
  assert(numel(xx)==2)
  dots(xx,ones(size(xx))*.5,1:numel(xx),C,j)
 end
 set(a,'XTick',[395 397 399 401 402],'YTick',[.45 .5 .55 .6 .65],'FontSize',8.7)
 text(395.24,.640,'399 ms','FontSize',9)
 emit(f,dest,'F10_late',logid)
end
if any(which==24)
 f=sheet(169);z=readT('10rate');
 a=panel([.132 .217 .829 .625]);axis([390 406 -.145 .093]);hor(0);ver(399)
 ii=z(:,1)>=390&z(:,1)<=406;
 for j=2:3
  h(j-1)=line13(z(ii,1),z(ii,j+1),C,j);
  if j==3,set(h(j-1),'LineStyle','--','LineWidth',.93);end
 end
 set(a,'XTick',[390 392 394 396 398 399 400 402 404 406],'YTick',[-.1 -.05 0 .05])
 lab('Time (ms)','Speed slope (rad/s^2)');
 key(h,nm(2:3),[.361 .878 .365 .088],true); clear h
 emit(f,dest,'S15_slope',logid)
end

if any(which==12)
 f=sheet(309);
 for col=1:2
  if col==1
   s='pulse';head='(a)  Rectangular pulse';tx=170:10:220;
  else
   s='square';head='(b)  Square wave';tx=[170 210 250 290 330 370 400];
  end
  x=readT(['12' s 'k']);y=readT(['12' s]);k=x(:,1);t=y(:,1);
  l=.111+.490*(col-1);w=.378;
  a=panel([l .749 w .125]);stairs(k,x(:,2),'k-','LineWidth',0.999)
  axis([k(1) k(end) -68 68]);set(a,'XTick',tx,'XTickLabel',[],'YTick',[-50 0 50])
  ylabel({'Input','(\muN m)'});title(head,'FontSize',10.4,'FontWeight','normal')
  a=panel([l .461 w .232]);
  for j=1:3
   [sx,sy]=stairs(k,x(:,2+j));line13(sx,sy,C,j);
  end
  xlim([k(1) k(end)]);set(a,'XTick',tx,'XTickLabel',[])
  if col==1,ylim([-4 73]);set(a,'YTick',0:20:60);else,ylim([-60 1220]);set(a,'YTick',[0 350 700 1050]);end
  ylabel({'Drive change','(\muN m)'})
  a=panel([l .121 w .282]);
  for j=1:3
   h(j)=line13(t,y(:,j+1),C,j);
  end
  xlim([k(1) k(end)]);set(a,'XTick',tx)
  if col==1,ylim([-.015 .36]);set(a,'YTick',0:.1:.3);else,ylim([-.05 1.35]);set(a,'YTick',0:.3:1.2);end
  lab('Time (ms)',{'Velocity change','(\murad/s)'})
  if col==2,key(h,nm,[.214 .938 .61 .053],true);end
 end
 emit(f,dest,'F12_wave',logid)
end
end

function two18(which,base,dest,C,logid)
% R2018b, independent matrices in row-major CSV order. Common helpers in draw24.
R=@(x) dlmread(fullfile(base,'plot',['grid' x '.csv']),',');
if any(which==8)
 f=sheet(399);t=-20:20;err=-100:100;Q=R('8slice');
 for j=1:2
  off=(j-1)*.49; a=panel([.058+off .655 .414 .282]);
  if j==1
   y=R('8a');level=[10 70];ticks=10:20:70;zlab='Peak change (mrad/s)';
   edge=[.10 .20 .39]; viewang=[28 24];
  else
   y=R('8b');level=[-1.5 3];ticks=-1:1:3;zlab='Timing effect (mrad/s)';
   edge=[.13 .17 .22]; viewang=[32 26];
  end
  assert(isequal(size(y),[201 41]))
  surf(t,err,y,'FaceColor','interp','FaceAlpha',1,'FaceLighting','none','EdgeColor','none','LineStyle','none');
  if j==1
   colormap(a,parula(256));
  else
   colormap(a,interp1([-1.5 -.8 0 1.5 3],[.13 .30 .65;.35 .65 .87;.99 .99 .96;.98 .51 .29;.70 .05 .12],linspace(-1.5,3,451)));
  end
  caxis(a,level);set(a,'YDir','reverse');view(viewang);grid(a,'off');box(a,'off');set(a,'Layer','bottom','SortMethod','depth','Color',[1 1 1]);
  pbaspect([1.65 1 1]);plot3(t,-100*ones(size(t)),y(1,:),'-','Color',edge,'LineWidth',1.12);
  set(a,'XLim',[-20 20],'YLim',[-100 100],'ZLim',level,'XTick',[-20 0 20],'YTick',[-100 0 100],'ZTick',ticks,'FontSize',8.8)
  xlabel('s - L (ms)');ylabel('Error (g)');lettertitle=title(zlab,'FontSize',9.6,'FontWeight','normal');set(lettertitle,'Units','normalized','Position',[.5 1.08 0]);
  letter(f,.008+off,.969,sprintf('(%c)',96+j));
  % Orthographic projection at the fixed views above on the 470 x 399 pt sheet.
  % Join the s-L=20 ms end of the e=-100 g row to its own strip.
  tip=[385 102;841 165]; px=tip(j,1)/940;py=1-tip(j,2)/798;
  rail=.498+.486*(j-1);ink=.78*edge+.22;
  annotation(f,'line',[px rail],[py py],'Color',ink,'LineWidth',.66);
  annotation(f,'line',[rail rail],[py .582],'Color',ink,'LineWidth',.66);
  annotation(f,'arrow',[rail .476+off],[.582 .551],'HeadStyle','vback2','HeadLength',4.5,'HeadWidth',4.5,'Color',ink,'LineWidth',.66);
  annotation(f,'ellipse',[px-.0036 py-.0036*470/399 .0072 .0072*470/399],'Color',edge,'FaceColor',edge,'LineWidth',.5);
  az=panel([.096+off .451 .380 .100]);
  if j==1,axis([-20 20 64.55 67.85]);set(az,'YTick',65:67);else,axis([-20 20 -1.65 3.35]);set(az,'YTick',[-1 0 1 2 3]);hor(0);end
  ver(0);plot(t,y(1,:),'-','Color',edge,'LineWidth',1.05);
  set(az,'XTick',-20:10:20,'FontSize',8.1);
  text(18.8,0.845*max(ylim)+.155*min(ylim),'e = -100 g','FontSize',8.3,'HorizontalAlignment','right','Color',edge)
  ylabel('mrad/s','FontSize',8.6);xlabel('s - L (ms)','FontSize',8.6);
 end
 D=C;C=[0 130 130;80 84 99;211 89 8]/255; a=panel([.096 .098 .380 .220]);axis([-100 100 -3 71]);hor(0);ver(0)
 xx=Q(:,1);
 for j=1:3
  z=3*j;fill([xx;flipud(xx)],[Q(:,z-1);flipud(Q(:,z+1))],.81+.19*C(j,:),'EdgeColor','none','HandleVisibility','off');
 end
 for j=1:3
  z=3*j;h(j)=line13(xx,Q(:,z),C,j);
  mk='os^';idx=find(mod(xx+90,20)==0);
  assert(numel(idx)==10)
  set(h(j),'Marker',mk(j),'MarkerIndices',idx,'MarkerSize',3.4,'MarkerFaceColor','white','LineWidth',.96);
 end
 set(a,'XTick',[-100 -50 0 50 100],'YTick',0:20:60)
 lab('Report error (g)','Peak change (mrad/s)');letter(f,.010,.348,'(c)')
 key(h,{'0.8 kg','1.0 kg','1.2 kg'},[.083 .338 .408 .043],true);clear h
 a=panel([.586 .098 .322 .220]);Q=R('8pass');b=dlmread(fullfile(base,'plot','edgeE.csv'),',');
 assert(isequal(size(Q),[481 41]))
 imagesc(t,-6:.025:6,Q,[-.5 12.5]);colormap(a,parula(13));axis([-20.5 20.5 -6.0125 6.0125]);
 set(a,'YDir','normal','XTick',-20:10:20,'YTick',-6:3:6)
 for k=2:3
  plot(t,b(:,k),'k-','LineWidth',1.08);
  % all 41 true sampled boundaries
 end
 ver(0);lab('s - L (ms)','Report error (g)');letter(f,.500,.348,'(d)')
 title('Histories passing at 1 kg','FontSize',9.8,'FontWeight','normal')
 cb=colorbar;set(cb,'Units','normalized','Position',[.919 .098 .017 .220],'FontSize',8.6,'Ticks',0:3:12);
 set(a,'Position',[.586 .098 .322 .220]);
 emit(f,dest,'F08_grid',logid);C=D;
end
if any(which==13)
 f=sheet(375);centres=[192 470 748]/940; span=212/940; x=0:.05:2;q=dlmread(fullfile(base,'plot','edgeF.csv'),',');cuts=R('13cuts');nm={'Selector','Predict','RNMPC'};
 for j=1:3
  y=R(['13m' num2str(j-1)])/120;assert(isequal(size(y),[41 41]) && max(y(:))<=.55);r=[centres(j)-span/2 .647 span span*470/375];globalrect(j,:)=r;
  a=panel(r);imagesc(x,x,y,[0 .55]);set(a,'YDir','normal','XTick',0:.5:2,'XTickLabel',{'0','','1','','2'},'YTick',0:.5:2,'TickLength',[.02 .02],'FontSize',8.7);
  colormap(a,parula(128));axis([-.025 2.025 -.025 2.025]);
  plot([1 1],[-.05 2.05],'k:','LineWidth',0.621);plot([-.05 2.05],[1 1],'k:','LineWidth',0.621);
  plot([0 2],[0 2],'k:','LineWidth',0.621);
  z=q(q(:,1)==j-1,:);v=z(:,6);u=v;sel=z(:,2)==1;
  v(sel)=mean(z(sel,7:8),2);u(~sel)=mean(z(~sel,7:8),2);
  plot(u,v,'ko','MarkerFaceColor','w','MarkerSize',3.69,'LineWidth',0.711)
  rectangle('Position',[1.19375 1.19375 .2125 .2125],'EdgeColor','w','LineWidth',0.828);
  % The three enlargements are separate, leaving all cells visible.
  title(nm{j},'FontSize',10.2,'FontWeight','normal');if j==1,ylabel('Velocity error');end
  if j==3
   cb=colorbar;set(cb,'Units','normalized','Position',[.928 .647 .014 .283],'FontSize',8.1,'Ticks',0:.1:.5);set(a,'Position',r)
  end
 end
 for j=1:3
  zz=dlmread(fullfile(base,'plot',sprintf('patch%d.csv',j-1)),',');
  assert(isequal(size(zz),[17 17]))
  zh=.173;zw=zh*375/470; r=[centres(j)-zw/2 .412 zw zh]; a=panel(r);
  assert(abs(r(3)*470-r(4)*375)<1e-9)
  assert(max(zz(:))<=48);imagesc(a,[1.2 1.4],[1.2 1.4],zz/120,[0 .40]);pal=blue18(61);colormap(a,[1 1 1;pal(14:61,:)]);
  axis([1.19375 1.40625 1.19375 1.40625]);set(a,'YDir','normal','YTick',[1.2 1.3 1.4],'XTick',[1.2 1.3 1.4],'LineWidth',0.603,'Box','on','FontSize',8.7)
  if j==1,ylabel('Velocity error');end
  if j==2,xlabel('Torque disturbance multiplier');end
  if j==3
   cb=colorbar;set(cb,'Units','normalized','Position',[r(1)+zw+.015 .412 .014 zh],'FontSize',8.1,'Ticks',0:.1:.4);set(a,'Position',r)
  end
  % Cell edges at half a local spacing beyond the first and last centres.
  % Both axes have equal scales in points. Switch guide ink at the plot boundary.
  gr=globalrect(j,:);assert(abs(gr(3)*470-gr(4)*375)<1e-9)
  frac=([1.19375 1.40625]+.025)/2.05;
  sy=gr(2)+gr(4)*frac(1);dy=r(2)+r(4);
  for m=1:2
   sx=gr(1)+frac(m)*gr(3);dx=r(1)+(m-1)*r(3);
   mid=sx+(dx-sx)*(sy-gr(2))/(sy-dy);
   annotation(f,'line',[sx mid],[sy gr(2)],'Color',[.91 .95 1],'LineWidth',.57);
   annotation(f,'line',[mid dx],[gr(2) dy],'Color',[.27 .34 .43],'LineWidth',.59);
  end
 end
 for k=1:3
  rr=globalrect(k,:);rr([2 4])=[.097 .176];
  a=panel(rr);axis([-.025 2.025 -.025 .525]);
  if k==2,ylim([-.02 .32]);end
  ver(1);set(a,'XTick',0:.5:2,'YTick',0:.1:.5,'FontSize',9);
  h=gobjects(1,3);for j=3:-1:1
   y=cuts(:,1+(k-1)*3+j)/120;
   h(j)=line13(cuts(:,1),y,C,j);
   % The 81 points are connected without additional symbols.
  end
  if k==1,xlabel('Velocity error alone');ylabel('Failure fraction');end
  if k==2,xlabel('Torque alone');end
  if k==3,xlabel('Equal multipliers');end
  if k==3
   lg=legend(a,h,nm,'Orientation','horizontal','Box','off','FontName','Times New Roman','FontSize',9.25,'AutoUpdate','off');
   lg.ItemTokenSize=[17 8];set(lg,'Units','normalized');drawnow;
   ll=lg.Position;ll(1)=centres(2)-ll(3)/2;ll(2)=.300-ll(4)/2;lg.Position=ll;
  end
  drawnow;pos=a.Position;assert(max(abs(pos([1 3])-globalrect(k,[1 3])))<1e-6);
  fprintf(logid,'Column %d, left and right in points: %.3f %.3f\n',k,470*pos(1),470*(pos(1)+pos(3)));
  clear h
 end
 emit(f,dest,'F13_joint',logid)
end
end



function grid5vector(a,Z,lowerX,lowerY)
% Exact union of cell footprints for each integer threshold, without contours,
% interpolation or a bitmap. The audit checks the recovered value at every cell.
cm=blue18(17);cm(1,:)=[1 1 1];colormap(a,cm);caxis(a,[-.5 16.5]);
set(a,'Color',cm(1,:),'SortMethod','childorder');setappdata(a,'CellCounts',Z)
ny=size(Z,1);nx=size(Z,2);restored=zeros(ny,nx);
xedge=lowerX+(0:nx)*.00025;
yedge=lowerY+(0:ny)*.0025;
for level=1:16
  d=diff([zeros(ny,1) double(Z>=level) zeros(ny,1)],1,2);
  [L,r]=find(d'==1);[R,s]=find(d'==-1);
  assert(isequal(r,s))
  nc=sum(d==1,2);
  for band=1:max(nc)
    rr=find(nc>=band);
    at=cumsum(nc)-nc+band;
    first=L(at(rr));last=R(at(rr));
    cut=[1;find(diff(rr)~=1|first(2:end)>=last(1:end-1)|last(2:end)<=first(1:end-1))+1;numel(rr)+1];
    for seg=1:numel(cut)-1
      g=cut(seg):cut(seg+1)-1;
      for i=g
         restored(rr(i),first(i):last(i)-1)=level;
      end
      low=repelem(xedge(first(g)),2);high=repelem(xedge(last(g)),2);
      yy=reshape([yedge(rr(g));yedge(rr(g)+1)],1,[]);
      xx=[low fliplr(high)]; yy=[yy fliplr(yy)];
      patch(a,xx,yy,cm(level+1,:),'EdgeColor','none','LineStyle','none');
    end
  end
end
assert(isequal(restored,Z))
end
