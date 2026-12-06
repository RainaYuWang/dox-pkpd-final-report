function make_report_figures_matlab
% Plot the saved Part 1 results with MATLAB defaults.
root = fileparts(fileparts(mfilename('fullpath')));
results = fullfile(root,'results','pk-pd');
out = fullfile(root,'figures','pk-pd');
if ~isfolder(out), mkdir(out); end

d = readtable(fullfile(results,'part1_parameter_sensitivity.csv'),'TextType','string');
down = d(d.change_pct == -10,:);
up = d(d.change_pct == 10,:);
assert(isequal(down.parameter,up.parameter));
[~, order] = sort(max(abs([up.delta_sse, down.delta_sse]),[],2),'descend');

f = figure('Visible','off');
barh([up.delta_sse(order), down.delta_sse(order)]);
yticks(1:height(up));
yticklabels(up.parameter(order));
ax = gca;
ax.TickLabelInterpreter = 'none';
ax.YDir = 'reverse';
xlabel('Change in scaled SSE');
legend('+10%','-10%','Location','southeast');
exportgraphics(f,fullfile(out,'part1_sensitivity_matlab.png'),'Resolution',300);
close(f);

s = readtable(fullfile(results,'summary.csv'),'TextType','string');
f = figure('Visible','off');
hold on
family = {'Fixed plateau','Dynamic, zero unbinding','Dynamic, fitted unbinding'};
for j = 1:3
    rows = 3*(j-1)+(1:3);
    plot(s.free_parameters(rows),s.SSE(rows),'o-','DisplayName',family{j});
end
xticks(11:14);
xlabel('Number of fitted parameters');
ylabel('Scaled training SSE');
legend('Location','northeast');
exportgraphics(f,fullfile(out,'part1_parameter_count_matlab.png'),'Resolution',300);
close(f);
end
