clear
close all
filePattern = fullfile(pwd, '*.jpg');
jpegFiles = dir(filePattern);

para = 10; % 单位 像素/um
km = 1;  %k=?, m=myosin density
L0 = 4;  % L0 

for file = 1:length(jpegFiles)
jpegName = jpegFiles(file).name;
img = imread(jpegName);
L = length(img);

% 存储新的只含红色分量的图像
newImg = zeros(size(img), 'uint8');
redChannel = img(:,:,1);
mask = img(:,:,1) < 200 | img(:,:,2) > 50 | img(:,:,3) > 50;
redChannel(mask) = 0;
redChannel = deltwr(redChannel);

%%
newImg(:,:,1) = redChannel; % 将提取的红色分量放回新图像的红色通道
figure(1) % 显示新图像
imshow(newImg);
%% show the edge

edge_img = edge(rgb2gray(newImg));
[Y,X] = find(edge_img);
data=[X,Y];
edge_data=data;
figure(2)
plot(X, -Y, '.');
xlim([0 L]);
ylim([-L, 0]);
hold on

% 准备用于记录排序后点的容器
numdata = size(data, 1);
sortedPoints = zeros(numdata, 2); % 初始化

% 选取第一个点作为起点
currentIdx = 1; % 选取第一个点的索引
sortedPoints(1, :) = data(currentIdx, :); % 存储第一个点
data(currentIdx, :) = NaN; % 标记为已使用

% 循环排序剩余的点
for idx = 2:numdata
    lastPoint = sortedPoints(idx-1, :);
    distances = sum((data - lastPoint).^2, 2); % 计算到所有点的欧式距离平方
    [minDist, nextIdx] = min(distances); % 找到最近点的索引
    sortedPoints(idx, :) = data(nextIdx, :); % 添加到排序点列表
    data(nextIdx, :) = NaN; % 标记为已使用
end

% 绘制排序后的点
xbm = sortedPoints(:,1);
ybm = sortedPoints(:,2);
plot(xbm , -ybm, '-o');


%%  smooth
 [Km,V] = boundary(xbm,ybm,0.5);
 T=Km;
 cr = find (abs(diff(Km))<=2);
 T(cr+1, :) = [];
 plot(xbm(T),- ybm(T),'-o');
 % hold off



%%
Rd = [];
cm = colormap (cool(10*para));
    figure(3)
    hold on
    clim([0 1]);
    colormap("cool");
    colorbar
    xlim([0 L]);
    ylim([-L, 0]);
     set(gcf, 'Color', 'none');
     set(gca, 'Color', 'none');

for i= 2:length(T)-1
    a=min(T(i-1),T(i));
    b=max(T(i-1),T(i));
    pianduan = sortedPoints (a:b,:);
    x= pianduan(:,1)+0.01*rand(length(pianduan),1); 
    y= pianduan(:,2)*(-1)+0.01*rand(length(pianduan),1);

    if b-a > 30 && b-a < length(data)*0.9
    [x_c, y_c, Rc] = qlbj (x,y);
     
    cur = para/Rc;
    % R_mean(isnan(R_mean))=100;
    cur(isnan(cur))=0;
    d = norm(pianduan(1,:)-pianduan(end,:));  
    
    LL = (b-a)/para;
    lambda = km * LL/(LL+L0);
    
    if Rc < 100

    Rd =  [Rd; (b-a)/para cur Rc/para d/para Rc/d  V  lambda  lambda*para/Rc];
    
    theta = linspace(0, 2*pi, 100);
    x_circle = x_c + Rc*cos(theta);
    y_circle = y_c + Rc*sin(theta);
    plot(x_circle, y_circle, 'b-', 'LineWidth', 1);
    
    end

    else
      Rc = 100; 
      cur = 0;
      d = norm(pianduan(1,:)-pianduan(end,:));   
    end

    
     cline = floor (cur*10*para*2+1);
     if cline>10*para
         cline =10*para;
     end

    plot(x,y,'-', 'Color',cm(cline,:),'LineWidth', 4)


end

 Rd = round(Rd,2);
 filename = sprintf('result_%d.xlsx', file);
 writematrix(Rd, filename);
end


%%
function [x_c, y_c, R] = qlbj (x,y)

    A = [-2*x(:), -2*y(:), ones(numel(x),1)];
    b = -(x(:).^2 + y(:).^2);
    params = A \ b;
    x_c = params(1);
    y_c = params(2);
    R = sqrt(params(1)^2 + params(2)^2 - params(3));

end

%%
function B = deltwr(A)
    % 创建一个与原矩阵相同大小的新矩阵
    B = A;
    
    % 获取矩阵的大小
    [rows, cols] = size(A);
    
    % 像素遍历，但边界不变
    for i = 2:rows-1
        for j = 2:cols-1
            % 检查点的上下左右邻居
            if A(i-1, j) == 0 && A(i+1, j) == 0 && A(i, j-1) == 0 && A(i, j+1) == 0
                B(i, j) = 0;
            end
            if A(i-1, j) == 254 && A(i+1, j) == 254 && A(i, j-1) == 254 && A(i, j+1) == 254
                B(i, j) = 254;
            end
        end
    end
end

