function plot_part1_model_comparisons
% Plot the PK inputs, all nine cell fits, and the two focused comparisons.
root = fileparts(fileparts(mfilename('fullpath')));
results = fullfile(root,'results','pk-pd');
out = fullfile(root,'figures','pk-pd');
if ~isfolder(out), mkdir(out); end

curves = readtable(fullfile(results,'curves.csv'));
obs = readtable(fullfile(root,'data','observations.csv'),'TextType','string');
modelNames = ["Plateau", "Zero unbinding", "Fitted unbinding"];
killNames = ["linear", "Hill n = 1", "fitted Hill"];
lineStyles = {':','--','-'};
pkColors = lines(3);

f = figure('Visible','off','Position',[50 50 1150 780],'Color','w');
layout = tiledlayout(f,3,3,'TileSpacing','compact','Padding','compact');
handles = gobjects(1,3);
for j = 1:9
    panel = char('a'+j-1);
    d = obs(obs.panel==string(panel),:);
    ax = nexttile(layout);
    hold(ax,'on');
    for family = 1:3
        modelId = 3*family; % Fitted Hill for each of the three PK inputs.
        q = curves(curves.panel_id==j & curves.model_id==modelId,:);
        assert(~isempty(q),'Missing curve for panel %s, model %d.',panel,modelId);
        h = plot(ax,q.time_h,q.CB_nM,'Color',pkColors(family,:), ...
            'LineWidth',1.2,'LineStyle',lineStyles{family});
        if j==1, handles(family) = h; end
    end
    markPanel(ax,panel,d);
end
xlabel(layout,'Time since dosing (h)');
ylabel(layout,'Bound drug concentration (nM)');
lgd = legend(handles,modelNames,'NumColumns',3);
lgd.Layout.Tile = 'south';
exportgraphics(f,fullfile(out,'part1_three_pk_matlab.png'),'Resolution',300);
close(f);

f = figure('Visible','off','Position',[50 50 1150 840],'Color','w');
layout = tiledlayout(f,3,3,'TileSpacing','compact','Padding','compact');
handles = gobjects(1,10);
labels = strings(1,10);
for j = 1:9
    panel = char('a'+j-1);
    d = obs(obs.panel==string(panel),:);
    ax = nexttile(layout);
    hold(ax,'on');
    for m = 1:9
        family = ceil(m/3);
        law = mod(m-1,3)+1;
        q = curves(curves.panel_id==j & curves.model_id==m,:);
        assert(~isempty(q),'Missing curve for panel %s, model %d.',panel,m);
        h = plot(ax,q.time_h,q.N,'Color',pkColors(family,:), ...
            'LineWidth',1.2,'LineStyle',lineStyles{law});
        if j==1
            handles(m) = h;
            labels(m) = modelNames(family) + " / " + killNames(law);
        end
    end
    h = plot(ax,d.time_h,d.cells,'k.','MarkerSize',9);
    if j==1
        handles(10) = h;
        labels(10) = "Observations";
    end
    markPanel(ax,panel,d);
end
xlabel(layout,'Time since dosing (h)');
ylabel(layout,'Cell count');
lgd = legend(handles,labels,'NumColumns',3);
lgd.Layout.Tile = 'south';
exportgraphics(f,fullfile(out,'part1_nine_models_matlab.png'),'Resolution',300);
close(f);
plotMatchedFits(curves,obs,[3 6 9],modelNames, ...
    fullfile(out,'part1_fit_three_cb_matlab.png'));
plotMatchedFits(curves,obs,[7 8 9],["Linear","Hill n = 1","Fitted Hill"], ...
    fullfile(out,'part1_fit_three_kill_matlab.png'));
end

function plotMatchedFits(curves,obs,modelIds,names,path)
f = figure('Visible','off','Position',[50 50 1150 780],'Color','w');
layout = tiledlayout(f,3,3,'TileSpacing','compact','Padding','compact');
handles = gobjects(1,4);
for j = 1:9
    panel = char('a'+j-1);
    d = obs(obs.panel==string(panel),:);
    panelCurves = curves(curves.panel_id==j,:);
    ax = nexttile(layout);
    hold(ax,'on');
    for k = 1:numel(modelIds)
        q = panelCurves(panelCurves.model_id==modelIds(k),:);
        assert(~isempty(q),'Missing curve for panel %s, model %d.',panel,modelIds(k));
        h = plot(ax,q.time_h,q.N,'LineWidth',1.2);
        if j==1, handles(k) = h; end
    end
    h = plot(ax,d.time_h,d.cells,'k.','MarkerSize',9);
    if j==1, handles(4) = h; end
    ylim(ax,[0,1.05*max([d.cells; panelCurves.N])]);
    markPanel(ax,panel,d);
end
xlabel(layout,'Time since dosing (h)');
ylabel(layout,'Cell count');
lgd = legend(handles,[names, "Observations"],'NumColumns',4);
lgd.Layout.Tile = 'south';
exportgraphics(f,path,'Resolution',300);
close(f);
end

function markPanel(ax,panel,d)
xline(ax,d.wash_h(1),':','Color',[0.35 0.35 0.35],'HandleVisibility','off');
title(ax,sprintf('%s | %.4g nM, %g h',panel,d.dose_nM(1),d.wash_h(1)));
xlim(ax,[0 max(d.time_h)]);
grid(ax,'on');
end
