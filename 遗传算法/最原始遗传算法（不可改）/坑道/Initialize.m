%% 种群初始化
function chrom_new = Initialize(N, N_chrom, chrom_range)
chrom_new = rand(N, N_chrom);
% chrom_range是一个2x2的矩阵，第一行是a的定义域，第二行是b的定义域
a_min = chrom_range(1, 1);
a_max = chrom_range(1, 2);
b_min = chrom_range(2, 1);
b_max = chrom_range(2, 2);


% 随机生成N个(a, b)组合
a_values = a_min + (a_max - a_min) * rand(N, 1);
b_values = b_min + (b_max - b_min) * rand(N, 1);

% 初始化种群矩阵，每一行是一个(a, b)组合
chrom_new = zeros(N, 2);

% 填充种群矩阵
for i = 1:N
    chrom_new(i, 1) = a_values(i);
    chrom_new(i, 2) = b_values(i);
end
end
