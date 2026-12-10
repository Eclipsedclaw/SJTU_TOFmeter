

clear; close all; clc;
tic
RecName = 'E:\系统相关资料\20X20探测器\Energy.txt';
RecStore = datastore(RecName, 'ReadVariableNames', false, ...
    'TreatAsMissing', 'NA', 'MissingValue', 0);
RecStore.Delimiter = ' ';
RecStore.NumHeaderLines = 0;
RecStore.ReadSize = 'file';
tblData = read(RecStore);
Energy  = table2array(tblData);
Singledata = Energy(:, 1:5);
en_win = 2000;    %
enmax  = 20000;   %
nn = 0;           % offset = 0
N = size(Singledata,1);
Sum     = zeros(N, 3);
% 1) 计算 ch2~ch5
ch2 = Singledata(:,2);
ch3 = Singledata(:,3);
ch4 = Singledata(:,4);
ch5 = Singledata(:,5);
% 2) 计算 s 和 ensum
s = ch2 + ch3 + ch4 + ch5;
val1 = ((ch2 + ch3 - ch4 - ch5)./ s) + 1;  % Nx1
val2 = ((ch2 + ch5 - ch3 - ch4)./ s) + 1;  % Nx1
xx = floor(val1 * 256);
yy = floor(val2 * 256);
mask = (s > 2000) & (xx>=1) & (xx<=512) & (yy>=1) & (yy<=512);
%   只对有效点进行累加
xx_valid = xx(mask);
yy_valid = yy(mask);
countmap = accumarray([xx_valid, yy_valid], 1, [512,512]);
Sum(:,1) = s;
Sum(:,2) = xx;
Sum(:,3) = yy;
% 显示原始散点图
figure;
imagesc(countmap);
toc

%% 寻峰算法
countmap_1=countmap;
M=countmap_1;
sigma = 160; 
M_smooth = imgaussfilt(M, sigma);
epsVal = 1e-6;           % 防止分母=0
M_smooth_safe = max(M_smooth, epsVal);
M_flat = M ./ M_smooth_safe;
sigma = 1;        
kernelSize = 15;   
M_filtered = imgaussfilt(M_flat, sigma, 'FilterSize', kernelSize);
sigma =1;
countmapSmooth = imgaussfilt(M_filtered, sigma);
pixel=20;
peakX = zeros(pixel*pixel, 1);
peakY = zeros(pixel*pixel, 1);
tempMap = countmapSmooth;
dd1 = 8;%置零范围需根据实际散点图进行调整
for i = 1:pixel*pixel
    [valMax, linIdx] = max(tempMap(:));
    if valMax <= 0
        break;
    end
    [rowMax, colMax] = ind2sub(size(tempMap), linIdx);
    if (rowMax-256)^2+(colMax-256)^2>150*150
        dd=dd1*1.01;
    else
        dd=dd1;
    end
    % 记录坐标
    peakX(i) = colMax;
    peakY(i) = rowMax;
    % 做边界保护
    rowStart = round(max(1, rowMax - dd));
    rowEnd   = round(min(512, rowMax + dd));
    colStart = round(max(1, colMax - dd));
    colEnd   = round(min(512, colMax + dd));
    % 置零
    tempMap(rowStart:rowEnd, colStart:colEnd) = 0;
end
figure
imagesc(countmap);
% 在原 countmap 图上标出这些峰
hold on;
scatter(peakX, peakY, 'r*', 'DisplayName','256个peak');
%% 绘制总能谱
en_lower = 2000;
enmax1=20000;
en_upper = enmax1;

idx2 = (Sum(:, 1) > en_lower) & (Sum(:, 1) < en_upper);
nEventInRange = sum(idx2);
en = Sum(idx2, 1);

%2) 画个 en 的直方图
figure
histogram(en,1000);
title('Energy distribution in [1000,pixel000]');

%% 3) 构建 energy 矩阵 (基于像素划分)
pixel = 20;
enmax2 = 20000;
enmin2 = 2000;    
indexMatrix=BPET_area_sorting_Npixel(peakX,peakY,pixel);
xcenter=peakX(indexMatrix);
ycenter=peakY(indexMatrix);
xmid1=zeros(pixel,(pixel-1));ymid1=zeros(pixel,(pixel-1));xmid2=zeros((pixel-1),pixel);ymid2=zeros((pixel-1),pixel);
for i=1:pixel
    for j=1:(pixel-1)
        xmid1(i,j)=xcenter(i,j)/2+xcenter(i,j+1)/2;
        ymid1(i,j)=ycenter(i,j)/2+ycenter(i,j+1)/2;
    end
end
for i=1:(pixel-1)
    for j=1:pixel
        xmid2(i,j)=xcenter(i,j)/2+xcenter(i+1,j)/2;
        ymid2(i,j)=ycenter(i,j)/2+ycenter(i+1,j)/2;
    end
end
xpoint=zeros((pixel+1));ypoint=zeros((pixel+1));
xnode=zeros((pixel-1));ynode=zeros((pixel-1));
for i=1:(pixel-1)
    for j=1:(pixel-1)
        [xnode(i,j),ynode(i,j)]=get_node([xmid1(i,j),ymid1(i,j)],[xmid1(i+1,j),ymid1(i+1,j)],[xmid2(i,j),ymid2(i,j)],[xmid2(i,j+1),ymid2(i,j+1)]);
    end
end
xpoint(2:pixel,2:pixel)=xnode;
ypoint(2:pixel,2:pixel)=ynode;
xcc=zeros(pixel-1,2);
for i=1:pixel-1
    xcc(i,1)=mean(xcenter(1,i:i+1));
    xcc(i,2)=mean(xcenter(pixel,i:i+1));
end
xpoint(1,2:pixel)=xcc(:,1);
xpoint((pixel+1),2:pixel)=xcc(:,2);
ycc=zeros(pixel-1,2);
for i=1:pixel-1
    ycc(i,1)=mean(ycenter(i:i+1,1));
    ycc(i,2)=mean(ycenter(i:i+1,pixel));
end
xpoint(:,1)=0.5;
xpoint(:,(pixel+1))=512;
ypoint(2:pixel,1)=ycc(:,1);
ypoint(2:pixel,(pixel+1))=ycc(:,2);
ypoint(1,:)=0.5;
ypoint((pixel+1),:)=512;


figure
imagesc(countmap)
hold on
plot(xpoint,ypoint,'r')
hold on
plot(xpoint',ypoint','r')
%%
area = cell(pixel);
for i = 1:pixel
    for j = 1:pixel
        xv = [xpoint(i,j), xpoint(i+1,j), xpoint(i+1,j+1), xpoint(i,j+1)];
        yv = [ypoint(i,j), ypoint(i+1,j), ypoint(i+1,j+1), ypoint(i,j+1)];
        mask = poly2mask(xv, yv, 4096, 4096);
        [inY, inX] = find(mask);
        area{i,j} = [inX, inY];
    end
end
idd=zeros(512);
for i=1:pixel
    for j=1:pixel
        idd(area{i,j}(:,1),area{i,j}(:,2))=(i-1)*pixel+j;
    end
end
id=zeros(512*512,3);
final_id=zeros(512);
for i=1:pixel
    for j=1:pixel
        A=area{i,j};
        [num,~]=size(A);
        for k=1:num
            final_id(A(k,1),A(k,2))=(j-1)*pixel+i;
            id(512*(A(k,2)-1)+A(k,1),1)=(i-1)*pixel+j;
        end
    end
end
for i=1:512*512
    id(i,2)=ceil(id(i,1)/pixel);%y
    id(i,3)=mod(id(i,1)-1,pixel)+1;%x
end
final=id(:,2:3);% 位置分区解码
enbin=20;
energy = zeros(pixel*pixel, enmax2/enbin);
for i=1:length(Sum)
    if Sum(i,2)<512&&Sum(i,3)<512&&Sum(i,2)>=0&&Sum(i,3)>=0&&Sum(i,1)>enmin2&&Sum(i,1)<enmax2
        pid=Sum(i,2)*512+Sum(i,3)+1;
        en1=round(Sum(i,1)/enbin);
        energy((final(pid,1)-1)*pixel+final(pid,2),en1)=energy((final(pid,1)-1)*pixel+final(pid,2),en1)+1;
    end
end
energy_peak = zeros(pixel*pixel, 1);
for i = 1:pixel*pixel
    [~, pkIdx] = max(energy(i,:));  % 找该行最大值列号
    energy_peak(i) = pkIdx;
end


energy = zeros(pixel,pixel, enmax2/enbin);
for i=1:length(Sum)
    if Sum(i,2)<512&&Sum(i,3)<512&&Sum(i,2)>=0&&Sum(i,3)>=0&&Sum(i,1)>enmin2&&Sum(i,1)<enmax2
        pid=Sum(i,2)*512+Sum(i,3)+1;
        en1=round(Sum(i,1)/enbin);
        energy(final(pid,1),final(pid,2),en1)=energy(final(pid,1),final(pid,2),en1)+1;
    end
end
energy_peak = zeros(pixel,pixel);
for i = 1:pixel
    for j=1:pixel
    [~, pkIdx] = max(energy(i,j,:));  % 找该行最大值列号
    energy_peak(i,j) = pkIdx;
    end
end
imagesc(energy_peak')

%% 拟合像素能谱
tt = 12;  % 拟合峰值附近范围,可根据进行调整。
N  = pixel*pixel;
M  = size(energy,2);  
% 预分配
en_res      = zeros(N,1);          
fit_ok      = false(N,1);           
fit_a1      = nan(N,1);             
fit_b1      = nan(N,1);
fit_c1      = nan(N,1);
fit_rsquare = nan(N,1);
fit_rmse    = nan(N,1);
fit_sIdx    = zeros(N,1);
fit_eIdx    = zeros(N,1);
for i = 1:N
    pk = energy_peak(i);                         % 峰道址
    sIdx = max(1, pk-tt);
    eIdx = min(size(energy,2), pk+tt);
    aVals = energy(i, sIdx:eIdx);               % y
    bVals = (1 : (eIdx - sIdx + 1));            % x（局部横坐标）
    fit_sIdx(i) = sIdx; fit_eIdx(i) = eIdx;
    if all(aVals == 0) || numel(bVals) < 3
        en_res(i) = 0;
        continue
    end
    try
        [cfun, gof] = fit(bVals', aVals', 'gauss1');   % a1,b1,c1
        % ======= 保留拟合参数 =======
        fit_ok(i)      = true;
        fit_a1(i)      = cfun.a1;
        fit_b1(i)      = cfun.b1;
        fit_c1(i)      = cfun.c1;
        fit_rsquare(i) = gof.rsquare;
        fit_rmse(i)    = gof.rmse;
        en_res(i) = cfun.c1 * 1.665 / pk;
    catch
        % 拟合失败，保持 NaN/0
        en_res(i) = 0;
    end
end
fitResult = struct( ...
    'ok',      fit_ok, ...
    'a1',      fit_a1, ...
    'b1',      fit_b1, ...
    'c1',      fit_c1, ...
    'rsquare', fit_rsquare, ...
    'rmse',    fit_rmse, ...
    'sIdx',    fit_sIdx, ...
    'eIdx',    fit_eIdx );
figure; plot(energy_peak,'LineWidth',1);
title(['平均能量峰值道址 = ', num2str(mean(energy_peak,'omitnan'))]);
xlabel('像素索引'); ylabel('峰道址');
res_ave = mean(en_res(en_res>0),'omitnan');
figure; plot(en_res,'LineWidth',1);
title(['平均能量分辨率 = ', num2str(res_ave)]);
xlabel('像素索引'); ylabel('能量分辨率');

%%
scall=zeros(pixel,pixel);%若有多个模块拼接 可用
for i=1:1
    for l=1:1
        id=(i-1)*4+l;
        countmap1=countmap(512*(id-1)+1:512*id,:);
        sc=zeros(pixel,pixel);
        final=final(512*512*(id-1)+1:512*512*id,:);
        for j=1:512
            for k=1:512
                idx=final((j-1)*512+k,2);
                idy=final((j-1)*512+k,1);
                sc(idx,idy)=sc(idx,idy)+countmap1(j,k);
            end
        end
        scall((i-1)*pixel+1:i*pixel,(l-1)*pixel+1:l*pixel)=sc;
    end
end
sc1=zeros(pixel);
for i=1:512
    for j=1:512
        id=(i-1)*512+j;
        sc1(final(id,1),final(id,2))=sc1(final(id,1),final(id,2))+countmap(i,j);
    end
end
figure
imagesc(sc1) %全能量计数分布
toc
%% 获取过像素能窗的计数分布（±15%）
countmap = zeros(512);
sc2=zeros(pixel);
xcoord = zeros(length(Singledata), 1);
ycoord = zeros(length(Singledata), 1);
ensum  = zeros(length(Singledata), 1);
enwin=0.15; %能峰比例
for i = 1:length(Singledata)
    ch2 = Singledata(i, 2);
    ch3 = Singledata(i, 3);
    ch4 = Singledata(i, 4);
    ch5 = Singledata(i, 5);
    s = ch2 + ch3 + ch4 + ch5;   % 避免重复 sum()
    ensum(i) = s - nn;
    xx = floor(((ch2 + ch3 - ch4 - ch5) / s + 1) * 256);
    yy = floor(((ch2 + ch5 - ch3 - ch4) / s + 1) * 256);
    % 边界判断
    if s > 2000
        if xx>=0 && yy>=0 && xx<512 && yy<512
            countmap(xx+1, yy+1) = countmap(xx+1, yy+1) + 1;
            pid=xx*512+yy+1;
            aid=(final(pid,1)-1)*pixel+final(pid,2);
            if s>energy_peak(aid)*enbin*(1-enwin)&&s<energy_peak(aid)*enbin*(1+enwin)
                sc2(ceil(aid/pixel),mod(aid-1,pixel)+1)=sc2(ceil(aid/pixel),mod(aid-1,pixel)+1)+1;
            end
        end
    end
    xcoord(i)   = xx;
    ycoord(i)   = yy;
end
figure
imagesc(sc2)
%% 可视化汇总
close all
figure
imshow(countmap,[min(countmap(:)),max(countmap(:))*0.5])
hold on 
plot(xpoint,ypoint,'r')
hold on
plot(xpoint',ypoint','r')
figure
histogram(en,1000)
figure
imagesc(sc1)
hold on;
[rows, cols] = size(sc1);
for i = 1:rows
    for j = 1:cols
        % 在位置(j,i)添加文本，注意imagesc中x对应列，y对应行
        text(j, i, sprintf('%.0f', sc1(i,j)), ...
            'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'middle', ...
            'FontSize', 8, ...
            'Color', 'red');  % 可以根据需要调整颜色
    end
end
hold off;
en_res1=reshape(en_res,[pixel,pixel]);
figure
imagesc(en_res1)
hold on;
[rows, cols] = size(en_res1);
for i = 1:rows
    for j = 1:cols
        % 在位置(j,i)添加文本，注意imagesc中x对应列，y对应行
        text(j, i, sprintf('%.2f', en_res1(i,j)), ...
            'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'middle', ...
            'FontSize', 8, ...
            'Color', 'red');  % 可以根据需要调整颜色
    end
end
title(['平均能量分辨率 = ', num2str(res_ave)]);
hold off;
energy_peak1=reshape(energy_peak,[pixel,pixel]);
figure
imagesc(energy_peak1)
hold on;
[rows, cols] = size(energy_peak1);
for i = 1:rows
    for j = 1:cols
        % 在位置(j,i)添加文本，注意imagesc中x对应列，y对应行
        text(j, i, sprintf('%.0f', energy_peak1(i,j)), ...
            'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'middle', ...
            'FontSize', 8, ...
            'Color', 'red');  % 可以根据需要调整颜色
    end
end
hold off;
%随机抽 16 个像素，叠加拟合曲线显示
valid = find(fit_ok);
if numel(valid) >= 16
    rng('shuffle');
    pick = randsample(valid,16);
else
    pick = valid;   % 不足16就全画
end

figure;
tiledlayout(4,4,'Padding','compact','TileSpacing','compact');

for k = 1:numel(pick)
    idx  = pick(k);
    sIdx = fitResult.sIdx(idx); 
    eIdx = fitResult.eIdx(idx);
    xfull = 1:M;                     % 全谱横坐标（绝对道址）
    yfull = energy(idx,:);           % 全谱

    % 用保存的参数重建拟合曲线，并映射回绝对道址
    xloc  = 1:(eIdx-sIdx+1);
    yfit  = fitResult.a1(idx) * exp(-((xloc - fitResult.b1(idx))./fitResult.c1(idx)).^2);
    xfit_abs = sIdx-1 + xloc;        % 拟合曲线对应的绝对道址
    mu_abs   = sIdx-1 + fitResult.b1(idx);  % 拟合中心的绝对道址

    nexttile;
    plot(xfull, yfull,'b.-','LineWidth',0.8,'MarkerSize',6); hold on
    plot(xfit_abs, yfit,'r-','LineWidth',2);                   % 仅峰附近画红线
    xline(mu_abs,'k:','LineWidth',1);                          % 拟合中心虚线
    hold off; grid on

    xlim([1 M]);
    % y 轴范围稍微留白
    ylim([0, max(max(yfull), max(yfit))*1.05]);

    title(sprintf('pix %d ', idx));
    xlabel('道址'); ylabel('计数');
end


%% 辅助函数
%peak点智能排序函数
function indexMatrix=BPET_area_sorting_Npixel(x,y,N)
MDS_coords=[x,y];
% ========== 3) 缩放到 [1..N] 范围内 =============
% 先把 MDS_coords 每列归一化到 [0..1], 再映射到 [1..N]
minX = min(MDS_coords(:,1));  maxX = max(MDS_coords(:,1));
minY = min(MDS_coords(:,2));  maxY = max(MDS_coords(:,2));

scaled = zeros(N*N,2);
scaled(:,1) = (MDS_coords(:,1) - minX) / (maxX - minX) * (N-1) + 1;
scaled(:,2) = (MDS_coords(:,2) - minY) / (maxY - minY) * (N-1) + 1;
% -> scaled(i,1..2) ≈ [1..N]
% (a) 先列举pixel×pixel所有格点坐标
[gridC, gridR] = meshgrid(1:N,1:N);
allGrid = [gridR(:), gridC(:)];  % 大小256×2, row,col

% (b) 计算 "点i 与 网格j" 间的代价: e.g. 欧氏距离^2
costMatrix = zeros(N*N,N*N);
for i = 1:N*N
    dx = scaled(i,1) - allGrid(:,1);  % row方向
    dy = scaled(i,2) - allGrid(:,2);  % col方向
    costMatrix(i,:) = dx.^2 + dy.^2;
end

[assignment, ~] = matchpairs(costMatrix, 1e9);
% assignment(k,:) = [i, j] 表示 "第 i 个点" 分配到 "第 j 个网格"
% 第 i 个点 => assignment(i,2) 那个网格
finalRow = zeros(N*N,1);
finalCol = zeros(N*N,1);
for k=1:N*N
    iPt = assignment(k,1);      % 第 iPt 个原始点
    jGrid = assignment(k,2);    % 分到第 jGrid 个网格
    finalRow(iPt) = allGrid(jGrid,1);
    finalCol(iPt) = allGrid(jGrid,2);
end
indexMatrix = zeros(N,N);  % 用来存"该格子的点的索引"
for i = 1:N*N
    r = finalRow(i);
    c = finalCol(i);
    indexMatrix(c,r) = i;
end
end

%交点计算函数
function [X,Y]=get_node(X1,Y1,X2,Y2)
if X1(1)==Y1(1)
    X=X1(1);
    k2=(Y2(2)-X2(2))/(Y2(1)-X2(1));
    b2=X2(2)-k2*X2(1);
    Y=k2*X+b2;
end
if X2(1)==Y2(1)
    X=X2(1);
    k1=(Y1(2)-X1(2))/(Y1(1)-X1(1));
    b1=X1(2)-k1*X1(1);
    Y=k1*X+b1;
end
if X1(1)~=Y1(1)%&&X2(1)~=Y2(1)
    k1=(Y1(2)-X1(2))/(Y1(1)-X1(1));
    k2=(Y2(2)-X2(2))/(Y2(1)-X2(1));
    b1=X1(2)-k1*X1(1);
    b2=X2(2)-k2*X2(1);
    if k1==k2
        X=[];
        Y=[];
    else
        X=(b2-b1)/(k1-k2);
        Y=k1*X+b1;
    end
end
end