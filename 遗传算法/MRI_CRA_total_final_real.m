clear,clc
tic
tic
%% 导入参数

%读取Excle哪几列数据
lie1=1;%此为z轴
lie2=2;%此为I轴

alfa_CRAS=0.09216;  %0.01~0.1
% belta_CRAS=1e-2;
belta_CRAS=0.13112;  %0.01~0.2

alfa_MRI=0.68524;  %0.01~0.2
belta_MRI=0.99522;  %1e-1~1e-2

inddis=1;
%MRI
w = 0.00001;
lambda = 0.00001;
sigema_0=2.5;
sigema_k=0.014;
sigema_c=0.05;
cons=35;
%CRA
b_FR=6;
p_FR=1.11;
q_main=2;
%------------------------------------------------------------------------------------------------------------------------
%构造膜层结构
obj_tn = [25.9 24.7 26.5 24.0 26.9 24.3 26.6 25.2 27.4 25.4 27.2 25.1 27.8 25.9 27.8];%和为390.7
obj_tn=[obj_tn 105];%495.7-390.7=105

%反卷积参数
MAXGEN_CRAS = 600;
MAXGEN_MRI = 600;
%% sigma
%线性
sigma_change=@(sigema_0,sigema_k,i,inddis,sigema_c)sigema_0+sigema_k*(i*inddis);
%常数
% sigma_change=@(sigema_0,sigema_k,i,inddis,sigema_c)0.1;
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
% y=zeros(1,sum(tn)/inddis+1);
z0=zeros(1,layer+1);
for i=1:length(z0)       %分层位置
    if i==1
        z0(1,i)=0; %起始层
    else
        z0(1,i)=z0(1,1)+sum(tn(1:i-1));
    end
end

y=zeros(1,round((z0(end)-z0(1))/inddis+1));
for i=1:1:layer               %建立层结构——奇数浓度为0，偶数浓度为1，层结构奇偶交错
    len=round((z0(i+1)-z0(i))/inddis);
    if mod(i,2)==1     %奇数
        for k=1:1:len
            y(round((z0(i)-z0(1))/inddis)+k)=1;%第一层是0浓度层这边就是0，否则是1
        end
    else %偶数
        for k=1:1:len
            y(round((z0(i)-z0(1))/inddis)+k)=0;
        end
    end
end
%x1为深度，y为成分分布
x1=z0(1):inddis:z0(end);
ra2=x1';
y=y';
if length(y)==length(x1)
    eeeeeeeeeeeeeee=1;
else
    y=y(1:end-1);
end
depth_data=y;
tcra=ra2./q_main;

%MRI卷积
n=length(ra2);
c=zeros(n);
for i=1:1:n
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
        sigy=sigy(floor((cons*delta+w)/inddis):floor((3*cons*delta+w)/inddis));%取样
    end
    tms=sum(sigy)*inddis;
    sigy=sigy./tms;
    sigy=fliplr(sigy);%∫gxdz的g翻转
    delta=ceil(max([w,sigma_change(sigema_0,sigema_k,i,inddis,sigema_c),lambda]));
    gap = cons*(ceil(max([w,sigma_change(sigema_0,sigema_k,i,inddis,sigema_c),lambda]))-delta);    %修改了sigma变化函数，2023/3/29
    sigy = sigy(gap+1:end-gap);                                   % 切除gap，2022/2/23添加
    if i<=cons*delta/inddis
        for k=1:1:(length(sigy)+1)/2-1+i
            c(i,k)=sigy(floor((length(sigy)+1)/2)-i+k);
        end
    elseif i>cons*delta/inddis && i<n-cons*delta/inddis
        for k=1:1:2*cons*delta/inddis
            c(i,i-floor(cons*delta/inddis)+k)=sigy(k);
        end
    else
        for k=1:1:n-i+cons*delta/inddis
            c(i,i-floor(cons*delta/inddis)+k)=sigy(k);
        end
    end
end
I_MRI=c*depth_data*inddis;

% CRA卷积
n=length(ra2);
A=zeros(n);  %CRAS的分辨率矩阵
dz=inddis;
g2=@(r)r.*(b_FR+2).*(1+(p_FR-1).*(r.^b_FR)).*q_main./(1+r)./(b_FR+2.*p_FR);
% g2=@(r)r.*(((b_FR+2).*(1+(p_FR-1).*(r.^b_FR)))./(b_FR+2.*p_FR)).^2.*q_main;
z=@(t,r,b_FR,p_FR,q_main)((b_FR+2).*(1+(p_FR-1).*(r.^b_FR)).*q_main.*t./(b_FR+2.*p_FR));
r=@(z,t,b_FR,p_FR,q_main)nthroot(abs(((z.*(b_FR+2.*p_FR))./(b_FR+2)./q_main./t-1)./(p_FR-1)),b_FR);
%CRAS分辨率矩阵
if p_FR<1    %凸坑
    for i=2:1:n
        %解决extend部分
        if z(tcra(i),0,b_FR,p_FR,q_main)<(n-1)*dz  %底点没超过膜层总厚度
            e=ceil((z(tcra(i),0,b_FR,p_FR,q_main)-(i-1)*dz)/dz);   %extend
            up=r((i+e-2)*dz,tcra(i),b_FR,p_FR,q_main);  %((i-1)+e)-1
            I_change=integral(g2,0,up);
            A(i,i+e-1)=I_change;
            for h=1:1:e-1
                down=up;
                up=r((i+e-2-h)*dz,tcra(i),b_FR,p_FR,q_main);
                I_change=integral(g2,down,up);
                A(i,i+e-1-h)=I_change;
            end
        else       %底点超过了膜层总厚度
            e=n-i;
            if e>0
                for L=1:1:e
                    up=r((i-2+L)*dz,tcra(i),b_FR,p_FR,q_main); %(i-1)+(L-1)
                    down=r((i-1+L)*dz,tcra(i),b_FR,p_FR,q_main);
                    I_change=integral(g2,down,up);
                    A(i,i-1+L)=I_change;%
                end
                I_change=integral(g2,0,down);
                A(i,n)=I_change;%
            end
            I_change=integral(g2,0,r((n-1)*dz,tcra(i),b_FR,p_FR,q_main));
            A(n,n)=I_change;%
        end
        %解决p=1上面的部分
        k=1;
        while (i-1-k)*dz>z(tcra(i),1,b_FR,p_FR,q_main)    %(i-1)dz为i交界处的深度
            down=r((i-k)*dz,tcra(i),b_FR,p_FR,q_main);
            up=r((i-1-k)*dz,tcra(i),b_FR,p_FR,q_main);
            I_change=integral(g2,down,up);
            A(i,i-k)=I_change;
            k=k+1;
        end
        down=up;
        I_change=integral(g2,down,1);
        A(i,i-k)=I_change;
    end
    I_change=integral(g2,0,1);
    A(1,1)=I_change;

elseif p_FR>1   %凹坑
    for i=2:1:n
        e=ceil(((i-1)*dz-z(tcra(i),0,b_FR,p_FR,q_main))/dz);
        up=r((i-e)*dz,tcra(i),b_FR,p_FR,q_main);  %((i-1)+e))+1
        I_change=integral(g2,0,up);
        A(i,i-e)=I_change;
        for h=1:1:e-1
            down=up;
            up=r((i-e+h)*dz,tcra(i),b_FR,p_FR,q_main);  %(i-1)+e+2
            I_change=integral(g2,down,up);
            A(i,i-e+h)=I_change;
        end

        k=1;
        while (i-1+k)*dz<z(tcra(i),1,b_FR,p_FR,q_main) && (i-1+k)*dz<=(n-1)*dz  %r=1超过了这层 && 没穿
            down=r((i-2+k)*dz,tcra(i),b_FR,p_FR,q_main);
            up=r((i-1+k)*dz,tcra(i),b_FR,p_FR,q_main);
            I_change=integral(g2,down,up);
            A(i,i-1+k)=I_change;
            k=k+1;
        end

        down=up;
        I_change=integral(g2,down,1);
        A(i,i-1+k)=I_change;%
    end
    I_change=integral(g2,0,1);
    A(1,1)=I_change;
elseif p_FR==1
    A=diag(ones(n,1));
end


%A的∫gxdx积分归一化;
for i=1:1:n
    zong=sum(A(i,:))*inddis;
    A(i,:)=A(i,:)./zong;
end
% 构造I_MRI-cra
fit=A*I_MRI*inddis;


fit(fit>1)=1;%简化版的判断语句
fit(fit<0)=0;


%%  导入数据
Cr=xlsread("C:\Users\27514\Desktop\反卷积更换数据.xlsx");
ra2_ex = Cr(:,lie1);%深度
data = Cr(:,lie2);%信号强度
% data = data/100;%信号强度归一化
ra2_ex = ra2_ex';
data = data';
wide_ex=max(ra2_ex);
% % %------------------------------------------------------------------------------------------------------------------------
%去除奇异值
ra2_ex = ra2_ex(isfinite(ra2_ex));%去除奇异值
data = data(isfinite(data));
% data=smooth(data,'rloess');%光滑之后可能会报错
%一维插值
x1_ex=ra2_ex;
y1_ex=data;
ra2_ex=0:inddis:max(ra2_ex);
data=interp1(x1_ex,y1_ex,ra2_ex,'spline');
data(data>1)=1;%简化版的判断语句
data(data<0)=0;
data=data';



% %导入后数据，查看卷积结果与实验数据是否拟合（调参数使用）
% figure
% plot(ra2,y,ra2,fit,ra2_ex,data,'o')
% 
% hold on
% plot(ra2,fit,'g',ra2,data,'o')%实验数据&反卷积结果
% 
wucha_conv=100*sqrt(sum((fit - data).^2)/length(data));%卷积误差算法
disp(['实验卷积误差=' num2str(wucha_conv) '%']);

% figure
% plot(ra2,fit,'k--',ra2,data,'g')%卷积结果&实验数据
% legend(sprintf('卷积结果'), sprintf ...
%     ('实验数据'))
% aaaaa=11111;
%% CRA反卷积
trace_tao_CRAS = zeros(1,MAXGEN_CRAS);           %tao跟踪
trace_wucha_CRAS = zeros(1,MAXGEN_CRAS);        %误差跟踪

wucha0_CRAS=zeros(1,MAXGEN_CRAS);%MAXGEN迭代次数
D_CRAS=eye(n)+diag(-ones(n-1,1),1);
D_CRAS=D_CRAS(1:n-1,:);
f_CRAS=zeros(n,1);
tvg_CRAS=data;%tvg=tv+g
%
T_fun=@(A,x,n,alpha,beta,D)1/2*norm(A*x-n,2)^2+alpha*sum(((D*x).^2+beta^2).^0.5);
%------------------------------------------------------------------------------------------------------------------------
for j=1:MAXGEN_CRAS
    re_CRAS=A*f_CRAS-tvg_CRAS;   % AX-b, A为A,f为X,b为tvg
    wucha0_CRAS(j) = sqrt(sum(re_CRAS.^2)/(wide/inddis));%反卷积误差算法
    grad_tv_CRAS = D_CRAS'*diag(((D_CRAS*f_CRAS/dz).^2+belta_CRAS^2).^(-1/2))*D_CRAS*f_CRAS/dz;   % L(X)*X
    grad_CRAS = A'*re_CRAS + alfa_CRAS*grad_tv_CRAS;%Gradient vector
    Hessian_CRAS= A'*A+alfa_CRAS*D_CRAS'*diag(((D_CRAS*f_CRAS/dz).^2+belta_CRAS^2).^(-1/2))*D_CRAS/dz;%+alfa_cra*D'*diag(2*(D*f/dz).^2)*(-0.5*(((D*f).^2+nelta^2).^(-3/2)))*D/dz;%Hessian matrix
    S_CRAS=-Hessian_CRAS\grad_CRAS;  % Hessian的逆*梯度

    %沿方向S一维搜索(0.618法)
    inf=0.0001;
    sup=5.1;
    g1 = 0.618;
    g2 = 0.382;
    L = 0.001;%精度
    lambda0 = inf + (sup - inf)*g2;
    u = inf + (sup - inf)*g1;
    r = inf;     %2022/2/23添加
    for i=1:20
        T_lambda = T_fun(A,f_CRAS+lambda0*S_CRAS,tvg_CRAS,alfa_CRAS,belta_CRAS,D_CRAS);
        T_u = T_fun(A,f_CRAS+u*S_CRAS,tvg_CRAS,alfa_CRAS,belta_CRAS,D_CRAS);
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
    if T_fun(A,f_CRAS+btt*S_CRAS,tvg_CRAS,alfa_CRAS,belta_CRAS,D_CRAS)<T_fun(A,f_CRAS+r*S_CRAS,tvg_CRAS,alfa_CRAS,belta_CRAS,D_CRAS)     %2022/2/23添加
        btt = 1/2*(sup+inf);
    else
        btt = r;
    end
    trace_tao_CRAS(j) = btt;
    f_CRAS = f_CRAS+btt*S_CRAS;
end


f_out_CRAS = f_CRAS/inddis;
f_out_CRAS(f_out_CRAS>1)=1;%简化版的判断语句
f_out_CRAS(f_out_CRAS<0)=0;
wucha_CRAS=100*sqrt(sum((f_out_CRAS - I_MRI).^2)/length(f_out_CRAS));%卷积误差算法
disp(['坑道反卷积误差=' num2str(wucha_CRAS) '%']);

% %% 画图
% figure
% plot(ra2,I_MRI,'k',ra2,data,'g',ra2,f_out_CRAS,'r--')%实验数据&反卷积结果
% legend(sprintf('第一次卷积结果'), sprintf ...
%     ('实验数据'),sprintf('第一次反卷结果'))
% 
% 
% legend(sprintf('alfa= %.1e', alfa_CRAS), sprintf ...
%     ('belta = %.1e', belta_CRAS),sprintf('wucha= %.2f', wucha_CRAS))
toc
%% MRI反卷积
trace_tao_MRI = zeros(1,MAXGEN_MRI);           %tao跟踪
trace_wucha_MRI = zeros(1,MAXGEN_MRI);        %误差跟踪

wucha0_MRI=zeros(1,MAXGEN_MRI);%MAXGEN迭代次数

%反卷积
D_MRI=eye(n)+diag(-ones(n-1,1),1);
D_MRI=D_MRI(1:n-1,:);
f_MRI=zeros(n,1);
tvg_MRI=f_out_CRAS;%tvg=tv+g
for j=1:MAXGEN_MRI
    re_MRI=c*f_MRI-tvg_MRI;   % AX-n, A为c,f为X,b为tvg
    wucha0_MRI(j) = sqrt(sum(re_MRI.^2)/(wide/inddis));%反卷积误差算法
    grad_tv_MRI = D_MRI'*diag(((D_MRI*f_MRI/inddis).^2+belta_MRI^2).^(-1/2))*D_MRI*f_MRI/inddis;   % L(X)*X
    grad_MRI = c'*re_MRI + alfa_MRI*grad_tv_MRI;%Gradient vector
    Hessian_MRI= c'*c+alfa_MRI*D_MRI'*diag(((D_MRI*f_MRI/inddis).^2+belta_MRI^2).^(-1/2))*D_MRI/inddis;%+alfaa_MRI*D'*diag(2*(D*f/inddis).^2)*(-0.5*(((D*f).^2+belta_MRI^2).^(-3/2)))*D/inddis;%Hessian matrix
    S_MRI=-Hessian_MRI\grad_MRI;  % Hessian的逆*梯度

    %沿方向S一维搜索(0.618法)
    inf=0.0001;
    sup=5.1;
    g1 = 0.618;
    g2 = 0.382;
    L = 0.001;%精度
    lambda0 = inf + (sup - inf)*g2;
    u = inf + (sup - inf)*g1;
    r = inf;     %2022/2/23添加
    for i=1:20
        T_lambda = T_fun(c,f_MRI+lambda0*S_MRI,tvg_MRI,alfa_MRI,belta_MRI,D_MRI);
        T_u = T_fun(c,f_MRI+u*S_MRI,tvg_MRI,alfa_MRI,belta_MRI,D_MRI);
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
    if T_fun(c,f_MRI+btt*S_MRI,tvg_MRI,alfa_MRI,belta_MRI,D_MRI)<T_fun(c,f_MRI+r*S_MRI,tvg_MRI,alfa_MRI,belta_MRI,D_MRI)     %2022/2/23添加
        btt = 1/2*(sup+inf);
    else
        btt = r;
    end
    trace_tao_MRI(j) = btt;
    %     wucha_RMSE = sqrt(sum((conA0(201:201+604)-f_wucha).^2)/length(ra2))/10;     % 误差采样点(可根据要求更改)
    %     trace_wucha(1,i) = wucha_RMSE;
    f_MRI = f_MRI+btt*S_MRI;    % 迭代公式
end
%--------------------------------------------------------------------------
%数据处理
f_out = f_MRI/inddis;
f_out(f_out>1)=1;%简化版的判断语句
f_out(f_out<0)=0;
f_out=smooth(f_out,'rloess');
% wucha_MRI=100*sqrt(sum((f_out - y).^2)/length(f_out));%方波误差算法
% disp(['MRI反卷积误差=' num2str(wucha_MRI) '%']);
con_after_deconv=A*(c*f_out*inddis)*inddis;
wucha_MRI=100*sqrt(sum((con_after_deconv - data).^2)/length(con_after_deconv));%卷积误差算法
disp(['二次卷积误差=' num2str(wucha_MRI) '%']);
%% 画图
% figure
% stairs(x1,y,'k--','LineWidth',1)
% hold on
% plot(ra2,f_out_CRAS,'g',ra2,f_out_MRI,'r')%实验数据&反卷积结果
% legend(sprintf('原始膜层结构'), sprintf ...
%     ('第一次反卷结果'),sprintf('第二次反卷结果'))
% % % legend(sprintf('alfa= %.1e', alfa_MRI), sprintf ...
% % %     ('belta = %.1e', belta_MRI),sprintf('wucha= %.2e', wucha_MRI))

figure
stairs(x1,y,'k--','LineWidth',1)
hold on
ra2_ex=ra2_ex';
plot(ra2,fit,'g',ra2,f_out,'r',ra2_ex,data,'o',ra2,con_after_deconv,'b')

%显示物性参数
legend(sprintf('原始膜层结构 %.2f'), sprintf ...
    ('模拟数据 (b=%.1f, p=%.1f, σ0=%.1f, σk=%.2f)', b_FR, p_FR',sigema_0,sigema_k),sprintf('反卷积结果 %.2f') ...
    ,sprintf('实验数据 %.2f'),sprintf('反卷积后的卷积 %.2f'))
text(5, -0.1, ['inddis: ', num2str(inddis),'%'], 'FontSize', 12, 'Color', 'r');
text(5, 1.05, ['wucha: ', num2str(wucha_MRI),'%'], 'FontSize', 12, 'Color', 'r');

figure
stairs(x1,y,'k--','LineWidth',1)
hold on
plot(ra2_ex,data,'o',ra2,f_out,'r')

%显示ab2，用来调ab2范围
% legend(sprintf('原始膜层结构 (alfa= %.1e)', alfa_MRI), sprintf ...
%     ('实验数据 (belta = %.1e)', belta_MRI),sprintf('反卷积结果 (wucha= %.2f)', wucha_MRI))
legend(sprintf('原始膜层结构 (alfa= %.1e)', alfa_MRI), sprintf ...
    ('实验数据 (belta = %.1e)', belta_MRI),sprintf('反卷积结果 (wucha= %.2f)', wucha_MRI))
text(5, -0.1, ['inddis: ', num2str(inddis),'%'], 'FontSize', 12, 'Color', 'r');
text(5, 1.05, ['wucha: ', num2str(wucha_MRI)], 'FontSize', 12, 'Color', 'r');
x_00=x1';
toc