clear,clc
tic
%% 导入数据
inddis=0.5;
alfaa=0.02;
belta=1e-15;

w = 2.2;
lambda = 2.2;

sigema_0=0.9;
sigema_k=0.01;
sigema_c=0;

MAXGEN = 200;

level=5e-2;%噪声范围

%构造膜层结构
obj_tn = 15*ones(1,8);%每层"xx"nm*（1，xx层）
% obj_tn=[16 14.5 15 15 15 15 15 15];
obj_tn=[obj_tn 30];

cons=10;


%------------------------------------------------------------------------------------------------------------------------
%% sigma
%线性
sigma_change=@(sigema_0,sigema_k,i,inddis,sigema_c)sigema_0+sigema_k*(i*inddis);
%常数
% sigma_change=@(sigema_0,sigema_k,i,inddis,sigema_c)sigema_0;
%开根号
% sigma_change=@(sigema_0,sigema_k,i,inddis,sigema_c)sqrt(sigema_0+sigema_k*(i*inddis)^2);
%指数
% sigma_change=@(sigema_0,sigema_k,i,inddis,sigema_c)sigema_k*sigema_0^(sigema_c*(i*inddis));
%------------------------------------------------------------------------------------------------------------------------
%% 卷积
wide=sum(obj_tn);
% tn = round(obj_tn);  %四舍五入
tn=obj_tn;
layer=length(tn);
z0=zeros(1,layer+1);
for i=1:length(z0)       %分层位置
    if i==1
        z0(1,i)=0; %起始层
    else
        z0(1,i)=z0(1,1)+sum(tn(1:i-1));
    end
end

%x1为深度，y为成分分布
x1=z0(1):inddis:z0(end);
y=zeros(1,round((z0(end)-z0(1))/inddis+1));
if length(x1) == length(y)
    y=y;
else
    y=zeros(1,round((z0(end)-z0(1))/inddis));
end

for i=1:1:layer               %建立层结构——奇数浓度为0，偶数浓度为1，层结构奇偶交错
    len=round((z0(i+1)-z0(i))/inddis);
    if mod(i,2)==1     %奇数层膜层时
        for k=1:1:len
            y(round((z0(i)-z0(1))/inddis)+k)=0;%第一层是0浓度层这边就是0，否则是1
        end
    else %偶数
        for k=1:1:len
            y(round((z0(i)-z0(1))/inddis)+k)=1;
        end
    end
end

ra2=x1';
y=y';
depth_data=y;
n=length(ra2);
c=zeros(n);

%% 卷积
for i=1:1:length(ra2)
    sigema=sigma_change(sigema_0,sigema_k,i,inddis,sigema_c);
    delta=ceil(max([w,sigema,lambda]));
    sigwx=-w:inddis:cons*delta;
    gw=exp(-(sigwx+w)/w)/w;
    sigsx=-cons*delta:inddis:cons*delta;
    gsigema=exp(-sigsx.^2/(2*(sigema.^2)))/(sqrt(2*pi)*sigema);
    siglx=-cons*delta:inddis:0;
    glambda=exp(siglx/lambda)/lambda;
    sigy=conv(conv(gw,gsigema),glambda);
    if  floor((cons*delta+w)/inddis)==0
        sigy=sigy(ceil((cons*delta+w)/inddis):floor((3*cons*delta+w)/inddis));
    else
        sigy=sigy(floor((1*cons*delta+w)/inddis):floor((3*cons*delta+w)/inddis));%取样
    end
    tms=sum(sigy)*inddis;
    sigy=sigy./tms;
    sigy=fliplr(sigy);%∫gXdz的时候分辨率函数和X还要进行一次卷积（翻转）
    
    if i<=cons*delta/inddis
        for k=1:1:floor((length(sigy)+1)/2-1+i)
            c(i,k)=sigy(floor((length(sigy)+1)/2)-i+k);
        end
    elseif i>floor(cons*delta/inddis) && i<floor(n-cons*delta/inddis)
        for k=1:1:2*cons*delta/inddis
            c(i,i-floor(cons*delta/inddis)+k)=sigy(k);
        end
    else
        for k=1:1:n-i+floor(cons*delta/inddis)
            c(i,i-floor(cons*delta/inddis)+k)=sigy(k);
        end
    end
end
result=c*depth_data*inddis;%c*depth=∫gX,缺dz，所以result=c*depth_data*inddis
fit=result;   %fit=拟合结果

% figure
% plot(ra2,y,ra2,fit,'r')
% hold on
%--------------------------------------------------------------------------
if level==0
    HR=0;
else
%加HR噪声
num=floor(length(fit)/2); %一半数据点
geintA=randi(length(fit),1,num);%generated random number
for i=1:1:num
    rand_zf = 2*rand() - 1;     %随机生成-1~1的数
    fit(geintA(i),1)=fit(geintA(i),1)+level*rand_zf;
end

fit(fit>1)=1;%物理的自然边界（浓度不可能大于一也不可能小于零）
fit(fit<0)=0;
end
T_fun=@(A,x,n,alpha,beta,D)1/2*norm(A*x-n,2)^2+alpha*sum(((D*x/inddis).^2+beta^2).^0.5);



%% MRI反卷积
trace_tao = zeros(1,MAXGEN); %tao跟踪，据此向量查看迭代次数是否够
trace_wucha=zeros(1,MAXGEN); %误差跟踪

%反卷积
D=eye(n)+diag(-ones(n-1,1),1);
D=D(1:n-1,:);
f=zeros(n,1);
tvg=fit;%tvg=tv+g
for j=1:MAXGEN
    re=c*f-tvg;   % AX-n, A为c,f为X,b为tvg
    trace_wucha(j) = sqrt(sum(re.^2)/(wide/inddis));%反卷积误差算法，切记下面的误差和这个不一样
    grad_tv = D'*diag(((D*f/inddis).^2+belta^2).^(-1/2))*D*f/inddis;   % L(X)*X
    grad = c'*re + alfaa*grad_tv;%Gradient vector
    Hessian= c'*c+alfaa*D'*diag(((D*f/inddis).^2+belta^2).^(-1/2))*D/inddis;%+alfaa*D'*diag(2*(D*f/inddis).^2)*(-0.5*(((D*f).^2+belta^2).^(-3/2)))*D/inddis;%Hessian matrix
    S=-Hessian\grad;  % Hessian的逆*梯度

    %沿方向S一维搜索(0.618法)
    inf=0.0001;
    sup=4.1;
    g1 = 0.618;
    g2 = 0.382;
    L = 0.001;%精度
    lambda0 = inf + (sup - inf)*g2;
    u = inf + (sup - inf)*g1;
    r = inf;     %2022/2/23添加
    for i=1:20
        T_lambda = T_fun(c,f+lambda0*S,tvg,alfaa,belta,D);
        T_u = T_fun(c,f+u*S,tvg,alfaa,belta,D);
        if T_lambda>T_u
            inf = lambda0;
            lambda0 = u;
            u = inf + g1*(sup-inf);
        elseif T_lambda<=T_u
            sup = u;
            u = lambda0;
            lambda0 = inf + g2*(sup-inf);
        end
        if (sup-inf)<L
            break
        end
    end
    btt = 1/2*(sup+inf);
    if T_fun(c,f+btt*S,tvg,alfaa,belta,D)<T_fun(c,f+r*S,tvg,alfaa,belta,D)     %2022/2/23添加
        btt = 1/2*(sup+inf);
    else
        btt = r;
    end
    trace_tao(j) = btt;
    %     wucha_RMSE = sqrt(sum((conA0(201:201+604)-f_wucha).^2)/length(ra2))/10;     % 误差采样点(可根据要求更改)
    %     trace_wucha(1,i) = wucha_RMSE;
    f = f+btt*S;    % 迭代公式
end

%--------------------------------------------------------------------------
%数据处理
f_out = f/inddis;%f=Xdz，所以要除以inddis
f_out(f_out>1)=1;%自然边界
f_out(f_out<0)=0;
f_out=smooth(f_out,'rloess');%画图要好看
wucha=100*sqrt(sum((f_out-y).^2)/(wide/inddis));   %原始膜层结构误差计算
disp(['误差=' num2str(wucha) '%']);
%% 画图
con_after_deconv=c*f; %二次卷积
figure
stairs(x1,y,'k--','LineWidth',1)
hold on
%plot(ra2,f_out,'r');
plot(ra2,fit,'g',ra2,f_out,'r',ra2,con_after_deconv,'ob')
legend(sprintf('原始膜层结构 %.2f'), sprintf ...
    ('卷积结果 %.2f'),sprintf('反卷积结果 %.2f') ...
    ,sprintf('反卷积后的卷积 %.2f'))
xlabel('深度（nm）')
ylabel('浓度')


toc
%需要的时候复制下面语句可以关闭所有窗口
% close all