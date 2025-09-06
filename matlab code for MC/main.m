clear
close

zq = readmatrix('fs.xls');
A1= zeros(size(zq,1),size(zq,2));
B1= zeros(size(zq,1),size(zq,2));
C1= zeros(size(zq,1),size(zq,2));

xq = 5:0.1:30;
yq = 5:0.1:20;
for i = 1:length(yq)
   
 for j = 1:length(xq)   % y从5到20，步长0.5
   fs = zq(i,j);
   [growth, bound,f_a] = clutch_model(fs);
   A1(i,j) = growth;
   B1(i,j) = bound;
   C1(i,j) = f_a;
 end
end


writematrix(A1, 'A1.xlsx');
writematrix(B1, 'B1.xlsx');
writematrix(C1, 'C1.xlsx');

[Xq, Yq] = meshgrid(xq, yq);

surf(Xq, Yq, B1);
view(2)



%%%%%%%%%% plotwt


A1 =readmatrix('A1.xlsx');
B1 =readmatrix('B1.xlsx');
C1 =readmatrix('C1.xlsx');
D1 = B1.*C1;

A1 =A1/400;
xq = 5:0.1:30;
yq = 5:0.1:20;
[Xq, Yq] = meshgrid(xq, yq);
%%

figure(1)
E1 = A1-Xq*0.2-Yq*0.4;
Zq= E1;

figure(1)
[X,Y]=meshgrid(linspace(5,30,2000),linspace(5,20,2000));
Z1=griddata(xq,yq,Zq,X,Y,'v4');
mesh(X,Y,Z1)
set(gca,'FontSize',12);
xlabel('major axes a (um)');
ylabel('minor axes b (um)');
zlabel('cell raduis');
view(2);

hold on 
xx = [20.22 30 14.61 19.76 10.17 15.46];
yy = [17.27 13.68 10.6 7.27 8.29 5.5];
yy1 = xx./yy;
zz = [200 200 200 200 200 200];
plot3(xx,yy,zz,'r.')
grid off
colorbar

Z2 = Zq-Yq./2-Xq./6;
hold on
contour3(Xq, Yq, Z2+20, [20, 20], 'LineWidth', 2, 'LineColor', 'r');
Z3 =  Zq-Yq-Xq./2-4;
contour3(Xq, Yq, Z3+22, [22, 22], 'LineWidth', 2, 'LineColor', 'b');

%%

figure(2)

Zq2= D1/2;
surf(Xq, Yq, Zq2);
view(2)
grid off
colorbar

[X,Y]=meshgrid(linspace(5,30,200),linspace(5,20,2000));
Z1=griddata(xq,yq,Zq2,X,Y,'v4');

mesh(X,Y,Z1)
set(gca,'FontSize',12);
xlabel('major axes a (um)');
ylabel('minor axes b (um)');
zlabel('cell raduis');
view(2);

hold on 
xx = [20.22 30 14.61 19.76 10.17 15.46];
yy = [17.27 13.68 10.6 7.27 8.29 5.5];
yy1 = xx./yy;
zz = [200 200 200 200 200 200];
plot3(xx,yy,zz,'r.')
grid off
colorbar
% set(0,'defaultfigurecolor','w') 




%%%%%%%%%% plotOE


A1 =readmatrix('A2.xlsx');
B1 =readmatrix('B2.xlsx');
C1 =readmatrix('C2.xlsx');
D1 = B1.*C1;

A1 =A1/400;
xq = 5:0.1:30;
yq = 5:0.1:20;
[Xq, Yq] = meshgrid(xq, yq);
%%

figure(1)
E1 = A1-Xq*0.2-Yq*0.4;
Zq= E1;

figure(1)
[X,Y]=meshgrid(linspace(5,30,2000),linspace(5,20,2000));
Z1=griddata(xq,yq,Zq,X,Y,'v4');
mesh(X,Y,Z1)
set(gca,'FontSize',12);
xlabel('major axes a (um)');
ylabel('minor axes b (um)');
zlabel('cell raduis');
view(2);

hold on 
xx = [20.22 30 14.61 19.76 10.17 15.46];
yy = [17.27 13.68 10.6 7.27 8.29 5.5];
yy1 = xx./yy;
zz = [200 200 200 200 200 200];
plot3(xx,yy,zz,'r.')
grid off
colorbar

Z2 = Zq-Yq./2-Xq./6;
hold on
contour3(Xq, Yq, Z2+20, [20, 20], 'LineWidth', 2, 'LineColor', 'r');
Z3 =  Zq-Yq-Xq./2-4;
contour3(Xq, Yq, Z3+22, [22, 22], 'LineWidth', 2, 'LineColor', 'b');

%%

figure(2)

Zq2= D1/2;
surf(Xq, Yq, Zq2);
view(2)
grid off
colorbar

[X,Y]=meshgrid(linspace(5,30,200),linspace(5,20,2000));
Z1=griddata(xq,yq,Zq2,X,Y,'v4');

mesh(X,Y,Z1)
set(gca,'FontSize',12);
xlabel('major axes a (um)');
ylabel('minor axes b (um)');
zlabel('cell raduis');
view(2);

hold on 
xx = [20.22 30 14.61 19.76 10.17 15.46];
yy = [17.27 13.68 10.6 7.27 8.29 5.5];
yy1 = xx./yy;
zz = [200 200 200 200 200 200];
plot3(xx,yy,zz,'r.')
grid off
colorbar
% set(0,'defaultfigurecolor','w') 




%%%%%%%%%%%%%% funcion
%%

function [growth_length, bound_integrins,f_a] = clutch_model(fsigma)



r = 10000; %10um

r0 =r;

rmax = 40000;                                                                                                                                                                                             0000;

L = 10000;                %10um

gap = 20;

nc = floor ( (L-5000)/gap); %5um 后每50nm 一个integrin                                                              

kc= 5.0;                   % stiffness of clutch; 5 pN/nm

alpha= 0.2;  % Integrin density increment rate; 0.2 pN-1; fitting parameter

fcr= 3.0;  % Threshold Reinforcement force; 3 pN

fb= 2;  % Characteristic breakage force; 1.3 pN or 2.0 pN

dt= 5;  %ms

vr_0= 0.005;  % retrograde flow velocity

vp0 = 0.01;  % unloaded poly speed of actin

Fm = 2;   % Force per myosin

nm  = 200; %5um 后每50nm 一个myosin;

ks= 10000000;  % ECM stiffnessbn  

cf = zeros(nc,1);  

cb  = ones(nc,1);
cpb    = ones(nc,1);

cx     = zeros(nc,1);

xs           = zeros(nc,1);

r0_on        =  0.001*ones(nc,1);

r0_off       =  0.0001*ones(nc,1);

%r0_off       =  0.1*r0_off;  %% OE Talin

tmin = 300 ; %min
total_steps = round(tmin * 60 * 1000 / dt);


    beta = 1;   


    for step = 1:total_steps
        bm = cb;


        if any(bm)
            f_a = sum(cf(bm)) / sum(bm);
        else
            f_a = 0;
        end

  
        r_on = r0_on .* (1 + alpha * (f_a - fcr + fsigma * beta));


        r_off = r0_off .* exp(cf ./ fb);

 
        pb = r_on ./ (r_on + r_off);
        cb = rand(nc, 1) < pb;


        cx(cb) = cx(cb) + vr_0 * dt;
        cx(~cb) = 0; xs(~cb) = 0;

        fc = kc * (cx - xs) .* double(cb);
        fs = ks * xs .* double(cb);
        delta_xs = (fc - fs) / (kc + ks);
        xs = xs + delta_xs;
        cf = kc * (cx - xs);


        cell_perimeter = 2 * pi * r;
        
        total_myosin_force = Fm * nm + Fm * nm / r * cell_perimeter;
        
        total_cf = sum(cf(cb));
        vr = vr_0 * ((total_myosin_force + fsigma - total_cf) / total_myosin_force);


        vp = vp0 * (rmax - r) / rmax;
        vs = vp - vr;
        r = r + vs * dt;
    end

    growth_length = r - r0;
    bound_integrins = sum(cb);
    
end
