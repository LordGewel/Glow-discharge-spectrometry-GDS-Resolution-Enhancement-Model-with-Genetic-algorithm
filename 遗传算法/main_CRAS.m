clc;
clear;   
tic
%先优化CRAS，再优化MRI
%% PART 1 设置基础参数
N = 80 ;  %种群内个体数目，80
N_chrom = 2; %染色体节点数，优化两个参数，故染色体节点为2
iter = 50 ; %迭代次数，也就是一共有多少代,50
MP=10;
mut =0.001+(0.1-0.001)*rand(MP,1);   %突变概率
acr = 0.7+(0.9-0.7)*rand(MP,1); %交叉概率
best = 1;
chrom_range = [1e-4 1e-1 ;1e-4 1e-1];%每个节点的值的区间
chrom = zeros(N, N_chrom);%存放染色体的矩阵
fitness = zeros(N, 1);%存放染色体的适应度
fitness_ave = zeros(1, iter);%存放每一代的平均适应度
fitness_best = zeros(1, iter);%存放每一代的最优适应度
chrom_best = zeros(1, N_chrom+1);%存放当前代的最优染色体与适应度
%% PART 2  初始化，用于生成第一代个体，并计算其适应度函数
chrom = Initialize(N, N_chrom, chrom_range); %初始化染色体
fitness = CalFitness_CRAS(chrom, N, N_chrom); %计算适应度
chrom_best = FindBest(chrom, fitness, N_chrom); %寻找最优染色体
fitness_best(1) = chrom_best(end); %将当前最优存入矩阵当中
fitness_ave(1) = CalAveFitness(fitness); %将当前平均适应度存入矩阵当中
%% PART 3 用于生成其余各代，一共迭代多少步就一共有多少代
for t = 2:iter
    chrom = MutChrom(chrom, mut, N, N_chrom, chrom_range, t, iter); %变异
    chrom = AcrChrom(chrom, acr, N, N_chrom); %交叉
    fitness = CalFitness_CRAS(chrom, N, N_chrom); %计算适应度
    chrom_best_temp = FindBest(chrom, fitness, N_chrom); %寻找最优染色体
    if chrom_best_temp(end)>chrom_best(end) %替换掉当前储存的最优
        chrom_best = chrom_best_temp;
    end
    %%替换掉最劣
    [chrom, fitness] = ReplaceWorse(chrom, chrom_best, fitness);
    fitness_best(t) = chrom_best(end); %将当前最优存入矩阵当中
    fitness_ave(t) = CalAveFitness(fitness); %将当前平均适应度存入矩阵当中
end

%% PART 4 作图
% 适应度已被计算且存储在 fitness 矩阵中
% 参数值存储在 chrom 矩阵中
figure(1);
plot(1:iter, fitness_best, 'g', 'LineWidth', 2);
xlabel('进化代数', 'FontSize', 12);
ylabel('最优适应度变化', 'FontSize', 12);

title('进化过程图', 'FontSize', 14);

%% PART 5 输出结果
disp(['最优染色体为', num2str(chrom_best(1:end-1))]);
disp(['最优适应度为', num2str(chrom_best(end))]);
disp(['坑道反卷积误差',num2str((1/chrom_best(end))-1e-4)]);

toc