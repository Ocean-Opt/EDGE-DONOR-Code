function G = Make_Figures(D, figDir)
%MAKE_FIGURES Rebuild Figures 1-3 and S1-S9 from the archived observations.
% G optionally returns the numerical inputs before any plotting transforms.
% Run_Analysis('figures') supplies both arguments and exports the PDFs.

names = ["EDGE-DONOR","DE1","PSO","HCLDMS-PSO","PSA", ...
         "PID-DE","FoPSA-III","MTDE","DEPA2"];
G = benchmarkPlots(D, names);
G = engineeringPlots(D, G);

% Use the same algorithm order and color key throughout the benchmark panels.
palette = [198 37 54;18 89 181;17 140 70;126 57 182;209 117 9; ...
           0 145 160;79 145 219;67 73 84;119 139 25] / 255;
engineering = [22 91 137;199 85 39;21 140 103] / 255;

% Specify page sizes in points. Each drawing owns one invisible figure.
pages = {
    'F01', [620 475], @(f) mechanism(f)
    'F02', [590 395], @(f) limited(f,G.F02,engineering)
    'F03', [630 226], @(f) allocations(f,G.F03)
    'S01', [630 400], @(f) convergence(f,G.S01,names,palette)
    'S02', [600 395], @(f) attainment(f,G.S02,names,palette)
    'S03', [605 480], @(f) contributions(f,G.S03)
    'S04', [610 475], @(f) stages(f,G.S04)
    'S05', [585 280], @(f) ranking(f,G.S05,names,palette)
    'S06', [575 515], @(f) distributions(f,G.S06,names,palette)
    'S07', [595 260], @(f) boundary(f,G.S07,engineering)
    'S08', [560 245], @(f) paired(f,G.S08,engineering)
    'S09', [600 235], @(f) pooling(f,G.S09,engineering)
};

if ~isfolder(figDir), mkdir(figDir); end
for j = 1:size(pages,1)
    fig = figure('Visible','off','Color','white','Units','points', ...
        'Position',[10 10 pages{j,2}],'DefaultAxesFontName','Arial', ...
        'DefaultAxesFontSize',9,'DefaultTextFontName','Arial');
    cleanup = onCleanup(@() close(fig));
    draw = pages{j,3};
    draw(fig);
    drawnow;
    fig.PaperUnits = 'points';
    fig.PaperSize = pages{j,2} + 12;
    fig.PaperPosition = [6 6 pages{j,2}];
    print(fig,fullfile(figDir,[pages{j,1} '.pdf']),'-dpdf','-vector');
    clear cleanup
end
end


function G = benchmarkPlots(D, names)
% S1 and S5 need intermediate errors. S3 and S4 need candidate gains.
H = load(fullfile(D.dataDir,'search_history.mat'));
ids = [1 3:30]';
T = D.cec2017;
T = T(T.Group == "Main" & T.Dimension == 30,:);
E = EdgeStats.benchmarkData(T,30,ids,names,51);
X = sortrows(T(T.Algorithm == names(1),:),{'FunctionID','RunID'});
last = permute(squeeze(H.Error(:,end,:,:)),[3 1 2]);

assert(isequal(H.FunctionID,ids) && isequal(H.FE,[360 3000:3000:300000]') && ...
    isequal(H.Seed(:),X.Seed) && all(abs(last-E) <= 8*eps(max(1,E)),'all'), ...
    'Search history does not match CEC2017 D30 runs.');

% S1. Early observations exist only for the six selected functions.
G.S01.ids = H.EarlyFunctionID;
G.S01.fe = [H.EarlyFE; H.FE];
for j = 1:numel(G.S01.ids)
    raw = [H.EarlyError(:,:,:,j), H.Error(:,:,:,ids == G.S01.ids(j))];
    count = squeeze(sum(isfinite(raw),1));
    assert(all(count == 0 | count == 51,'all'),'Partial checkpoint.');
    G.S01.med(:,:,j) = squeeze(median(raw,1));
    G.S01.band(:,:,j) = quartiles(raw(:,:,1),[0.25 0.75]).';
end

% S2. Each slice has 30 runs by nine algorithms. Misses stay in the sample.
G.S02.ids = [3 5 1 5];
G.S02.dims = [10 10 20 20];
G.S02.budget = [200000 200000 1000000 1000000];
T = D.cec2022(D.cec2022.Group == "Main",:);
for d = [10 20]
    [~, hit] = EdgeStats.benchmarkData(T,d,(1:12)',names,30);
    for j = find(G.S02.dims == d)
        G.S02.hit(:,:,j) = squeeze(hit(G.S02.ids(j),:,:));
    end
end

% S3. Divide within each run before averaging over the 51 runs.
G.S03.ids = ids;
G.S03.shares = squeeze(mean(H.Gain(:,:,2:4) ./ H.Gain(:,:,1),1));
G.S03.selection = squeeze(mean(H.Selected ./ H.PairCount,1));

% S4. Only improving runs contribute to composition. All runs contribute
% to the share of full-run gain. Give each eligible function equal weight.
G.S04.ids = ids;
parts = nan(numel(ids),5,3);
fractions = zeros(numel(ids),5);
for i = 1:numel(ids)
    for j = 1:5
        stage = squeeze(H.StageGain(:,i,j,:));
        fractions(i,j) = mean(stage(:,1) ./ H.Gain(:,i,1));
        positive = stage(stage(:,1) > 0,:);
        if ~isempty(positive)
            parts(i,j,:) = mean(positive(:,2:4) ./ positive(:,1),1);
        end
    end
end
G.S04.total = mean(fractions,1).';
G.S04.shares = squeeze(mean(parts,1,'omitnan'));
G.S04.delta = parts(:,:,1) - parts(:,:,2);

% S5. Rank unrounded checkpoint medians across algorithms for each function.
G.S05.fe = H.FE;
for j = 1:numel(H.FE)
    med = squeeze(median(H.Error(:,j,:,:),1)).';
    G.S05.ranks(j,:) = EdgeStats.meanRanks(med);
end

% S6. Use the actual terminal errors from cec2017.csv.
G.S06.ids = [12 16 26];
G.S06.errors = permute(E(ismember(ids,G.S06.ids),:,:),[2 3 1]);
end


function G = engineeringPlots(D, G)
% F2. Column order is DONOR, original L-SHADE and clipped L-SHADE.
clip = "hard_clip";
mid = "parent_midpoint";
alg = ["EDGE-DONOR","L-SHADE"];
T = D.limited_budget;
E = D.targets(D.targets.Study == "limited_budget",:);
G.F02.ids = ["RC03","RC03","RC32","RC32"];
G.F02.budget = [10000 25000 10000 25000];
cfg = alg([1 2 2]);
repair = [clip mid clip];
for j = 1:4
    for a = 1:3
        [~,t] = EdgeStats.targetGroup(T,E,G.F02.ids(j),G.F02.budget(j), ...
            cfg(a),repair(a),"1e-8");
        G.F02.hit(:,a,j) = t;
    end
end

% F3. Reconstruct Haverly 2 feed flows and check the resulting profits.
runs = [1 12];
T = D.pooling;
for j = 1:2
    row = T(T.ProblemID == "HAVERLY2" & T.Algorithm == alg(1) & ...
        T.RunID == runs(j),:);
    assert(height(row) == 1 && row.Feasible == 1,'Missing Haverly 2 run.');
    x = jsondecode(row.BestX);
    q = x(1);
    y = x(2:3);
    z = x(4:5);
    feed = [q-1; 3-q] * sum(y) / 2;
    profit = [9 15]*(y+z) - [6 16]*feed - 10*sum(z);
    assert(abs(profit-row.Profit) < 1e-8,'Haverly 2 profit mismatch.');
    G.F03(j).profit = profit;
    G.F03(j).quality = q;
    G.F03(j).products = y + z;
    G.F03(j).flows = [feed; y; z];
end

% S7-S8. Read_Data already checks paired seeds for matching RunID values.
E = D.targets(D.targets.Study == "boundary",:);
methods = [clip mid];
rc32 = nan(25,4,2);
for j = 1:2
    for a = 1:2
        [~,t] = EdgeStats.targetGroup(D.boundary,E,"RC03",100000, ...
            alg(a),methods(j),["f<=-4529","1e-8"]);
        G.S07(:,2*(j-1)+a,:) = reshape(t,25,1,2);
        [~,rc32(:,:,a)] = EdgeStats.targetGroup(D.boundary,E,"RC32", ...
            100000,alg(a),methods(j),["1e-2","1e-4","1e-6","1e-8"]);
    end
    assert(all(isfinite(rc32),'all'),'Incomplete RC32 run pairs.');
    G.S08(:,:,j) = rc32(:,:,2) - rc32(:,:,1);
end

% S9. Only these three instances have exact first-hit times throughout.
E = D.targets(D.targets.Study == "pooling",:);
ids = ["HAVERLY1","HAVERLY3","BENTAL4"];
for j = 1:3
    for a = 1:2
        [~,t] = EdgeStats.targetGroup(D.pooling,E,ids(j),100000, ...
            alg(a),"","1e-8");
        assert(all(t <= 35000),'A pooling hit exceeds the plotted range.');
        G.S09(:,a,j) = t;
    end
end
end


function q = quartiles(x, probabilities)
% Type 7 linear interpolation for each sample column.
x = sort(x,1);
pos = 1 + (size(x,1)-1) * probabilities(:);
q = x(floor(pos),:) + mod(pos,1) .* (x(ceil(pos),:) - x(floor(pos),:));
end


function layout = panels(fig, rows, cols)
layout = tiledlayout(fig,rows,cols,'TileSpacing','compact','Padding','compact');
end


function ax = panel(layout, label, varargin)
ax = nexttile(layout,varargin{:});
hold(ax,'on');
set(ax,'Box','off','TickDir','out','YGrid','on','GridAlpha',0.14, ...
    'Layer','top','XColor',[.18 .22 .28],'YColor',[.18 .22 .28]);
if strlength(label) > 0
    title(ax,label,'FontSize',10.5);
end
end


function key(ax, lines, names, cols)
lg = legend(ax,lines,names,'NumColumns',cols,'Box','off', ...
    'FontSize',8.5,'Interpreter','none');
lg.Layout.Tile = 'south';
end


function h = curves(ax, hit, budget, colors, styles, scale)
% Right-continuous empirical attainment. Include misses in the denominator.
h = gobjects(1,size(hit,2));
for j = size(hit,2):-1:1
    t = hit(:,j);
    t = sort(t(isfinite(t)));
    x = [0; repelem(t,2); budget] / 1000;
    y = repelem((0:numel(t))',2) * scale / size(hit,1);
    h(j) = plot(ax,x,y,styles(j),'Color',colors(j,:),'LineWidth',1.25);
end
xlim(ax,[0 budget/1000]);
ylim(ax,[-0.03 1.03]*scale);
yticks(ax,(0:0.25:1)*scale);
end

function convergence(fig, S, names, colors)
t = panels(fig,2,3);
styles = ["-","--","-","--","-","-","-","-","-"];
lines = gobjects(1,9);
for i = 1:6
    ax = panel(t,sprintf('(%c) F%d',96+i,S.ids(i)));
    ax.YScale = 'log';
    % Smooth only within observed intervals. Preserve all checkpoint values.
    band = [S.band(:,1,i),S.med(:,1,i),S.band(:,2,i)];
    [x,b] = smoothLog(S.fe,band);
    shade = patch(ax,[x;flipud(x)],[b(:,1);flipud(b(:,3))], ...
        .86 + .14*colors(1,:),'EdgeColor','none');
    for j = 2:9
        [u,v] = smoothLog(S.fe,S.med(:,j,i));
        lines(j) = plot(ax,u,v,styles(j),'Color',colors(j,:),'LineWidth',1);
    end
    lines(1) = plot(ax,x,b(:,2),'Color',colors(1,:),'LineWidth',1.4);
    xlim(ax,[0 300]);
    xticks(ax,0:100:300);
    ax.YMinorTick = 'off';
    ax.YMinorGrid = 'off';
end
ylabel(t,'Median best-so-far error');
xlabel(t,'Function evaluations (\times10^3)');
key(ax,[lines shade],[names "EDGE-DONOR Q1-Q3"],5);
end


function [x,y] = smoothLog(fe,values)
% A zero error is shown at 10^-16. Missing early observations are skipped.
valid = all(isfinite(values),2);
assert(all(valid(find(valid,1):end)),'Gap in convergence history.');
x = fe(valid);
y = values(valid,:);
y(y == 0) = 1e-16;
fine = [reshape(x(1:end-1).' + (0:7)'/8 .* diff(x).',[],1); x(end)];
interp = 10.^pchip(x,log10(y).',fine.').';
interp(1:8:end,:) = y;
if all(diff(interp,1,2) >= 0,'all')
    x = fine;
    y = interp;
end
x = x/1000;
end


function attainment(fig, S, names, colors)
t = panels(fig,2,2);
styles = ["-","--","-","--","-","-","-","-","-"];
for i = 1:4
    ax = panel(t,sprintf('(%c) D%d, F%d',96+i,S.dims(i),S.ids(i)));
    h = curves(ax,S.hit(:,:,i),S.budget(i),colors,styles,100);
    xticks(ax,linspace(0,S.budget(i)/1000,5));
end
xlabel(t,'Function evaluations (\times10^3)');
ylabel(t,'Target attainment rate (%)');
key(ax,h,names,5);
end


function gainBars(ax, shares)
colors = [18 97 166;245 128 37;220 224 230] / 255;
bars = bar(ax,100*shares,'stacked','EdgeColor','none');
for i = 1:3, bars(i).FaceColor = colors(i,:); end
yticks(ax,0:25:100);
legend(ax,bars,{'Q additional','U additional','Shared'}, ...
    'Location','southoutside','NumColumns',3,'Box','off','FontSize',8.5);
end


function contributions(fig, S)
t = panels(fig,2,2);
ax = panel(t,'(a) Improvement decomposition',[1 2]);
gainBars(ax,S.shares);
ylabel(ax,'Pairwise gain share (%)');
axis(ax,[.4 29.6 0 117]);
xticks(ax,1:29);
xticklabels(ax,"F"+S.ids);
xtickangle(ax,45);
groups = ["Unimodal","Multimodal","Hybrid","Composition"];
edges = [0 2 9 19 29] + .5;
for j = 1:4
    text(ax,mean(edges(j:j+1)),108,groups(j),'HorizontalAlignment','center', ...
        'FontSize',8.5);
end
xline(ax,edges(2:4),'-','Color',[.7 .75 .8],'HandleVisibility','off');

ax = panel(t,'(b) Candidate selection');
colororder(ax,[18 97 166;245 128 37] / 255);
h = plot(ax,1:29,100*S.selection,'LineWidth',1.3);
xline(ax,edges(2:4),'-','Color',[.8 .82 .85]);
axis(ax,[.4 29.6 0 45]);
tick = [1 5 10 15 20 25 29];
xticks(ax,tick);
xticklabels(ax,"F"+S.ids(tick));
ylabel(ax,'Selection rate (%)');
xlabel(ax,'Function');
legend(ax,h,{'Q selected','U selected'},'NumColumns',2, ...
    'Location','southoutside','Box','off');

ax = panel(t,'(c) Feedback selection and gain');
marks = 'os^d';
for j = 1:4
    ix = (edges(j)+.5):(edges(j+1)-.5);
    scatter(ax,100*S.selection(ix,1),100*S.shares(ix,1),24,marks(j),'filled');
end
for id = [3 7]
    ix = S.ids == id;
    text(ax,100*S.selection(ix,1)+.8,100*S.shares(ix,1)+2.5, ...
        "F"+id,'FontSize',8);
end
axis(ax,[0 43 0 70]);
ylabel(ax,'Additional gain from Q (%)');
xlabel(ax,'Selection rate of Q (%)');
legend(ax,groups,'NumColumns',2,'Location','southoutside','Box','off');
end


function stages(fig, S)
t = panels(fig,2,2);
labels = ["0-20","20-40","40-60","60-80","80-100"];
ax = panel(t,'(a) Improvement composition',1);
gainBars(ax,S.shares);
ylabel(ax,'Within-stage gain (%)');
xticks(ax,1:5);
xticklabels(ax,labels+"%");
axis(ax,[.4 5.6 0 100]);

ax = panel(t,'(b) Share of total pairwise improvement',3);
v = 100*S.total;
ax.YScale = 'log';
ax.YMinorGrid = 'off';
ax.YMinorTick = 'off';
scatter(ax,1:5,v,27,[.22 .27 .32],'filled');
for i = 1:5
    text(ax,i,v(i)*1.24,sprintf('%.3f%%',v(i)), ...
        'HorizontalAlignment','center','VerticalAlignment','bottom','FontSize',8.5);
end
xticks(ax,1:5);
xticklabels(ax,labels);
xlabel(ax,'Evaluation budget used (%)');
ylabel(ax,'Total pairwise gain (%)');
axis(ax,[.4 5.6 .035 300]);
yticks(ax,[.1 1 10 100]);
yticklabels(ax,{'0.1','1','10','100'});

ax = panel(t,'(c) Q minus U gain share',2,[2 1]);
limit = max(.8, ceil(10*max(abs(S.delta),[],'all','omitnan'))/10);
anchors = [230 106 22;255 179 106;255 255 255;114 178 239;18 75 155]/255;
colormap(ax,interp1(1:5,anchors,linspace(1,5,257)));
clim(ax,[-limit limit]);
for j = 1:29
    for i = 1:5
        value = S.delta(j,i);
        if isfinite(value)
            rgb = interp1(linspace(-limit,limit,5),anchors,value);
        else
            rgb = [.8 .82 .85];
        end
        patch(ax,i+[-.5 .5 .5 -.5],j+[-.5 -.5 .5 .5],rgb,'EdgeColor','none');
        if ~isfinite(value)
            text(ax,i,j,'NA','FontSize',8,'HorizontalAlignment','center');
        end
    end
end
yline(ax,[2.5 9.5 19.5],'-','Color',[.8 .82 .84]);
set(ax,'YDir','reverse','YGrid','off','YTick',1:29,'YTickLabel',"F"+S.ids, ...
    'XTick',1:5,'XTickLabel',labels,'TickLength',[0 0]);
axis(ax,[.5 5.5 .5 29.5]);
xtickangle(ax,35);
xlabel(ax,'Evaluation budget used (%)');
colorbar(ax);
end


function ranking(fig, S, names, colors)
t = panels(fig,1,1);
ax = panel(t,"");
styles = ["-","--","-","--","-","-","-","-","-"];
h = gobjects(1,9);
for i = 9:-1:1
    h(i) = stairs(ax,S.fe/1000,S.ranks(:,i),styles(i), ...
        'LineWidth',1+.4*(i==1),'Color',colors(i,:));
end
axis(ax,[0 300 .85 9.15]);
yticks(ax,1:9);
xlabel(ax,'Function evaluations (\times10^3)');
ylabel(ax,'Average rank');
key(ax,h,names,5);
end


function distributions(fig, S, names, colors)
t = panels(fig,3,1);
for i = 1:3
    ax = panel(t,sprintf('(%c) F%d',96+i,S.ids(i)));
    for a = 1:9
        raw = S.errors(:,a,i);
        y = log10(raw);
        y(raw == 0) = -16;
        n = numel(raw);
        rgb = colors(a,:);
        % Mirror-free kernel estimate in log space, using a Gaussian kernel.
        u = sort(y);
        bw = .9*min(std(u),diff(quartiles(u,[.25 .75]))/1.349)*n^(-.2);
        if bw > 1e-9 && u(end)-u(1) > 1e-8
            span = linspace(u(1),u(end),200).';
            density = mean(exp(-.5*((span-u.')/bw).^2),2);
            width = .315*density/max(density);
            patch(ax,[a+zeros(size(span));flipud(a+width)], ...
                [span;flipud(span)],.53+.47*rgb,'EdgeColor','none');
            plot(ax,a+width,span,'Color',rgb,'LineWidth',.8);
        else
            [v,~,idx] = unique(y);
            freq = accumarray(idx,1)/n;
            for j = 1:numel(v)
                plot(ax,a+[0 .315*freq(j)],v(j)*[1 1],'Color',rgb);
            end
        end
        offset = mod((0:n-1)'*.618033988749895+a*.177+i*.129,1);
        scatter(ax,a-.065-.24*offset,y,11,.15+.85*rgb,'filled');

        % Quartiles and whiskers are calculated on the original error scale.
        q = quartiles(raw,[.25 .5 .75]);
        fence = 1.5*(q(3)-q(1));
        lo = min(raw(raw >= q(1)-fence));
        hi = max(raw(raw <= q(3)+fence));
        v = [lo;q;hi];
        v(v == 0) = 1e-16;
        v = log10(v);
        plot(ax,[a a],v([1 5]),'k-');
        plot(ax,a+[-.04 .04],v([1 5]).'.*[1;1],'k-');
        patch(ax,a+[-.05 .05 .05 -.05],v([2 2 4 4]),'w','EdgeColor','k');
        plot(ax,a+[-.05 .05],v(3)*[1 1],'k-','LineWidth',1.1);
    end
    ylim(ax,'padded');
    xlim(ax,[.5 9.5]);
    xticks(ax,1:9);
    if i == 3
        xticklabels(ax,names);
        xtickangle(ax,20);
    else
        xticklabels(ax,{});
    end
end
ylabel(t,'log_{10}(final error)');
end

function limited(fig, S, colors)
t = panels(fig,2,2);
for j = 1:4
    ax = panel(t,sprintf('(%c) %s, budget %d',96+j,S.ids(j),S.budget(j)));
    h = curves(ax,S.hit(:,:,j),S.budget(j),colors,["-","--","-."],1);
    step = 5;
    if S.budget(j) == 10000, step = 2.5; end
    xticks(ax,0:step:S.budget(j)/1000);
end
ylabel(t,'Cumulative success rate at 10^{-8}');
xlabel(t,'Function evaluations (\times10^3)');
key(ax,h,["EDGE-DONOR","L-SHADE (original)","L-SHADE (hard clipping)"],3);
end


function boundary(fig, S, colors)
t = panels(fig,1,2);
labels = ["(a) Feasible and f \leq -4529", ...
          "(b) Feasible and |f - f_{ref}| \leq 10^{-8}"];
for i = 1:2
    ax = panel(t,labels(i));
    h = curves(ax,S(:,:,i),100000,colors([1 2 1 2],:),["-","-","--","-."],100);
    xticks(ax,0:25:100);
    h(1).Marker = 'o';
    h(2).Marker = 's';
    for j = 1:2
        h(j).MarkerIndices = 5:10:numel(h(j).XData)-1;
        h(j).MarkerSize = 3.5;
        h(j).MarkerFaceColor = 'w';
    end
    n = sum(isfinite(S(:,:,i)),1);
    text(ax,98,16,sprintf('Hard clipping   %d/25, %d/25',n(1:2)), ...
        'FontSize',8,'HorizontalAlignment','right');
    text(ax,98,8,sprintf('Parent midpoint   %d/25, %d/25',n(3:4)), ...
        'FontSize',8,'HorizontalAlignment','right');
end
ylabel(t,'Cumulative success (%)');
xlabel(t,'Function evaluations (\times10^3)');
key(ax,h,["EDGE-DONOR / hard clipping","L-SHADE / hard clipping", ...
    "EDGE-DONOR / parent midpoint","L-SHADE / parent midpoint"],2);
end


function paired(fig, S, colors)
t = panels(fig,1,2);
labels = ["(a) Hard clipping","(b) Parent midpoint"];
marks = 'os';
% Spread markers horizontally without changing the paired savings.
offset = .015*(mod(7*(0:24)',25)-12);
for j = 1:2
    ax = panel(t,labels(j));
    yline(ax,0,'Color',[.4 .45 .5]);
    for i = 1:4
        scatter(ax,i+offset,S(:,i,j)/1000,18,colors(j,:),marks(j),'filled', ...
            'MarkerEdgeColor','white','LineWidth',.3);
    end
    xticks(ax,1:4);
    xticklabels(ax,{'10^{-2}','10^{-4}','10^{-6}','10^{-8}'});
    xlim(ax,[.5 4.5]);
    ylim(ax,[-.45 1.10*max(S,[],'all')/1000]);
end
ylabel(t,'Paired evaluation savings (\times10^3)');
xlabel(t,{'Target absolute error \epsilon', ...
    'Savings = T_{L-SHADE} - T_{EDGE-DONOR}'});
end


function pooling(fig, S, colors)
t = panels(fig,1,3);
labels = ["Haverly 1","Haverly 3","Ben-Tal 4"];
for i = 1:3
    ax = panel(t,labels(i));
    h = curves(ax,S(:,:,i),35000,colors,["-","--"],100);
    xticks(ax,0:10:30);
end
ylabel(t,'Cumulative target attainment (%)');
xlabel(t,'Function evaluations (\times10^3)');
key(ax,h,["EDGE-DONOR","L-SHADE"],2);
end


function ax = canvas(fig, bounds)
ax = axes(fig,'Position',[0 0 1 1],'Visible','off','YDir','reverse');
axis(ax,bounds);
hold(ax,'on');
end


function node(ax, xy, wh, color, lines)
center = xy - wh/2;
rectangle(ax,'Position',[center wh],'Curvature',.15, ...
    'EdgeColor',color,'FaceColor',.93+.07*color,'LineWidth',.85);
for j = 1:numel(lines)
    y = xy(2) + 13*(j-(numel(lines)+1)/2);
    if startsWith(lines(j),"$")
        mode = 'latex';
    else
        mode = 'none';
    end
    text(ax,xy(1),y,lines(j),'Interpreter',mode,'FontSize',10, ...
        'HorizontalAlignment','center','Color',[.1 .15 .2]);
end
end


function arrow(ax, xy, color, dashed, width)
style = '-';
if dashed, style = '--'; end
p = xy(end,:);
v = p - xy(end-1,:);
v = v/norm(v);
perp = [-v(2) v(1)];
xy(end,:) = p - 3*v;
plot(ax,xy(:,1),xy(:,2),style,'LineWidth',width,'Color',color);
points = p - [0;5;5]*v + [0;2.2;-2.2]*perp;
patch(ax,points(:,1),points(:,2),color,'EdgeColor','none');
end


function mechanism(fig)
% F1. Construction order differs from evaluation order.
ax = canvas(fig,[0 620 0 475]);
gray = [.38 .43 .48];
blue = [.08 .33 .58];
teal = [.03 .42 .39];
purple = [.48 .23 .48];
orange = [.68 .36 .09];
node(ax,[310 23],[500 28],gray,"Population and search history at the start of the iteration");
node(ax,[390 66],[332 30],blue,"current-to-pbest/1 differential mutation");
node(ax,[117 115],[114 38],blue,"$g^t-x_i^t$");
node(ax,[390 115],[332 38],blue,["Feasible donor and full donor displacement", ...
    "$d_i^t=\Pi_\Omega(d_{i,\mathrm{raw}}^t),\qquad s_i^t=d_i^t-x_i^t$"]);
node(ax,[205 181],[320 42],teal,["Search signal", ...
    "$e_i^t=\alpha\rho_{g,i}^t(g^t-x_i^t)+\alpha\rho_{d,i}^ts_i^t$"]);
node(ax,[482 181],[196 42],blue,["Binomial crossover","$U_i^t=x_i^t+M_i^ts_i^t$"]);
node(ax,[205 249],[320 62],teal,["Historical feedback and feedback candidate", ...
    "$\delta_i^t=K_p(e_i^t-h_{i,1}^t)+K_i e_i^t+K_d(e_i^t-2h_{i,1}^t+h_{i,2}^t)$", ...
    "$Q_i^t=\Pi_\Omega(x_i^t+\omega v_i^t+\delta_i^t)$"]);
node(ax,[482 249],[196 62],purple,["Two previous search signals", ...
    "$h_{i,1}^t,\ h_{i,2}^t$","Previous actual displacement","$v_i^t$"]);
node(ax,[205 312],[165 30],gray,"$\mathbf{(1)}\quad \mathrm{Evaluate}\ f(Q_i^t)$");
node(ax,[482 312],[165 30],gray,"$\mathbf{(2)}\quad \mathrm{Evaluate}\ f(U_i^t)$");
node(ax,[310 365],[500 42],orange,["Greedy selection in the order shown", ...
    "$(x_i^t,Q_i^t,U_i^t)\quad\mathrm{Keep\ the\ first\ minimizer\ as}\ x_i^{\mathrm{sel}}$"]);
node(ax,[310 430],[500 48],orange,["Synchronous update of positions and search history", ...
    "$v_i^{\mathrm{new}}=x_i^{\mathrm{sel}}-x_i^t,\qquad (h_{i,1}^{\mathrm{new}},h_{i,2}^{\mathrm{new}})=(e_i^t,h_{i,1}^t)$"]);

paths = {[390 37;390 51],[117 37;117 96],[390 81;390 96],[117 134;117 160], ...
    [390 134;390 145;292 145;292 160],[390 145;482 145;482 160], ...
    [205 202;205 218],[205 280;205 297],[580 181;598 181;598 312;564.5 312], ...
    [205 327;205 344],[482 327;482 344],[310 386;310 406]};
for j = 1:numel(paths), arrow(ax,paths{j},gray,false,.9); end
text(ax,282,144,'$s_i^t$','Interpreter','latex','HorizontalAlignment','right');
arrow(ax,[384 249;365 249],purple,true,1);
arrow(ax,[60 430;27 430;27 23;60 23],gray,true,.8);
text(ax,14,226,'Next iteration','Rotation',90,'HorizontalAlignment','center');
end


function allocations(fig, S)
% F3. Use dashed arrows for near-zero flows and distinguish exact zeros.
ax = canvas(fig,[0 630 0 226]);
blue = [.08 .28 .42];
for j = 1:2
    shift = (j-1)*315;
    text(ax,151+shift,14,sprintf('(%c) Profit %.0f',96+j,S(j).profit), ...
        'HorizontalAlignment','center','FontWeight','bold','FontSize',11);
    pct = [3 1 2];
    for i = 1:3
        node(ax,[38+shift 51+(i-1)*61],[52 35],blue, ...
            ["$C_"+i+"$"; pct(i)+"%"]);
    end
    node(ax,[144+shift 82],[65 43],blue,["Pool"; "q = "+sprintf('%g%%',S(j).quality)]);
    for i = 1:2
        node(ax,[242+shift 51+96*(i-1)],[74 38],blue, ...
            ["Product "+i; amount(S(j).products(i))]);
    end

    paths = {[64 51;111.5 65],[64 112;111.5 99],[176.5 65;205 51], ...
        [176.5 99;205 147],[38 190.5;38 206;298 206;298 51;279 51], ...
        [64 173;205 163]};
    positions = [86 45;86 118;190 44;203 105;162 206;140 157];
    for i = 1:6
        v = S(j).flows(i);
        small = abs(v) < 1e-8;
        color = blue;
        if small, color = [.58 .62 .65]; end
        arrow(ax,paths{i}+[shift 0],color,small,max(.7,.0082*v));
        text(ax,shift+positions(i,1),positions(i,2),amount(v), ...
            'HorizontalAlignment','center','FontSize',9, ...
            'BackgroundColor','white','Interpreter','latex');
    end
end
end


function s = amount(v)
if v ~= 0 && abs(v) < 1e-8
    s = "$\approx 0$";
else
    s = "$"+sprintf('%g',v)+"$";
end
end
