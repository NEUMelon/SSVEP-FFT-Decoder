function plot_electrodes(T,angleDeg,radius,file)
% Show each recorded site without interpolating between electrodes.
x = sind(angleDeg).*radius; y = cosd(angleDeg).*radius;
g = figure('Visible','off','Color','w','Position',[30 30 1050 430]);
cleanup = onCleanup(@()close(g));
if isprop(g,'Theme'), theme(g,'light'); end
if ispc, font='Microsoft YaHei';
elseif ismac, font='PingFang SC';
else, font='Noto Sans CJK SC';
end
set(g,'DefaultAxesFontName',font,'DefaultTextFontName',font);
colors = [250 241 220;243 194 132;231 140 72;205 82 35;130 50 23]/255;
colormap(g,interp1(0:4,colors,linspace(0,4,256)));
titles = {'仅用基频幅值','完整方法'};
n = [T.Fund T.Full];
for i=1:2
    ax = axes(g,'Position',[.02+.435*(i-1) .03 .42 .90]);
    hold(ax,'on'); axis(ax,'equal'); axis(ax,'off');
    xlim(ax,[-.77 .83]); ylim(ax,[-.68 .75]);
    outline = [.61 .55 .46];
    rectangle(ax,'Position',[-.56 -.56 1.12 1.12], ...
        'Curvature',[1 1],'EdgeColor',outline,'LineWidth',1.2);
    plot(ax,[-.055 0 .055],[.557 .625 .557],'Color',outline,'LineWidth',1.2);
    scatter(ax,x,y,102,100*n(:,i)./T.Trials,'filled', ...
        'MarkerEdgeColor',[.68 .54 .41],'LineWidth',.8);
    clim(ax,[0 100]);
    mark = [10 28 62 64];
    scatter(ax,x(mark),y(mark),166,'MarkerEdgeColor',[.32 .19 .12],'LineWidth',1.3);
    for j=mark
        dx=0; dy=.075; align='center';
        if j==62, dy=-.085; end
        if j==64, dx=.064; dy=-.026; align='left'; end
        text(ax,x(j)+dx,y(j)+dy,T.Channel(j),'HorizontalAlignment',align, ...
            'FontWeight','bold','FontSize',11,'Color',[.22 .14 .10], ...
            'Margin',.3,'BackgroundColor','w');
    end
    text(ax,0,.72,titles{i},'FontWeight','bold','HorizontalAlignment','center', ...
        'FontSize',16,'Color',[.20 .15 .10]);
end
cb = colorbar(ax,'Position',[.905 .18 .018 .64]);
cb.Ticks = 0:25:100; cb.FontSize=12; cb.TickLength=0; cb.Box='off';
title(cb,'准确率 (%)','FontSize',12,'FontWeight','bold');
exportgraphics(g,file,'Resolution',175,'BackgroundColor','white','Padding',22);
end
