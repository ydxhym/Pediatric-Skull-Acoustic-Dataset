function view_skull_HU
% VIEW_SKULL_HU 3-D view of a *_skull_HU.nrrd written by compare_aubry_coronal.
% Choose the file in the dialog. The controls under the plot redraw at once:
%   display threshold HU, step (1 = full resolution), smoothing,
%   colour by HU and the colour range. The current view angle is kept.
% The file is raw little-endian float in the aligned RAS frame, NaN outside bone.
[f,p] = uigetfile({'*_skull_HU.nrrd','Skull HU NRRD (*_skull_HU.nrrd)';'*.nrrd','NRRD (*.nrrd)'}, ...
    '选择 *_skull_HU.nrrd');
if isequal(f,0), return; end
file = fullfile(p,f);

fid = fopen(file,'r','ieee-le');
assert(fid>=0,'Cannot open: %s',file);
while true
    s = fgetl(fid);
    assert(ischar(s),'NRRD header has no terminating blank line.');
    if isempty(s), break; end
    if startsWith(s,'sizes:'), sz = sscanf(s(7:end),'%d').'; end
    if startsWith(s,'space directions:'), D = reshape(sscanf(regexprep(s(18:end),'[(),]',' '),'%f'),3,3); end
    %% 
    if startsWith(s,'space origin:'), o = sscanf(regexprep(s(14:end),'[(),]',' '),'%f'); end
end
V = reshape(fread(fid,prod(sz),'*single'),sz); fclose(fid);
range = [min(V(:)) max(V(:))];               % min/max ignore NaN

fig = figure('Color','w','Name',f,'Position',[100 80 1100 800]);
ax  = axes('Parent',fig,'Position',[.06 .2 .82 .74]);
axis(ax,'equal'); axis(ax,'vis3d'); view(ax,3);
xlabel(ax,'R (mm)'); ylabel(ax,'A (mm)'); zlabel(ax,'S (mm)');
light = camlight(ax,'headlight');
surfaceHandle = [];

% ---- controls ----
row1 = .095; row2 = .03;
label([.02 row1 .12 .04],'显示阈值 HU');
thrBox = uicontrol(fig,'Style','edit','Units','normalized','Position',[.14 row1+.005 .08 .04], ...
    'String','200','Callback',@(~,~)redraw());
label([.24 row1 .06 .04],'step');
stepMenu = uicontrol(fig,'Style','popupmenu','Units','normalized','Position',[.30 row1+.005 .07 .04], ...
    'String',{'1','2','3','4'},'Value',2,'Callback',@(~,~)redraw());
smoothBox = uicontrol(fig,'Style','checkbox','Units','normalized','Position',[.40 row1+.005 .10 .04], ...
    'String','平滑表面','Value',1,'BackgroundColor','w','Callback',@(~,~)redraw());
colorBox = uicontrol(fig,'Style','checkbox','Units','normalized','Position',[.02 row2+.005 .12 .04], ...
    'String','按 HU 着色','Value',0,'BackgroundColor','w','Callback',@(~,~)redraw());
label([.15 row2 .10 .04],'颜色范围 HU');
lowBox = uicontrol(fig,'Style','edit','Units','normalized','Position',[.25 row2+.005 .07 .04], ...
    'String','200','Callback',@(~,~)redraw());
highBox = uicontrol(fig,'Style','edit','Units','normalized','Position',[.33 row2+.005 .07 .04], ...
    'String','1800','Callback',@(~,~)redraw());
uicontrol(fig,'Style','pushbutton','Units','normalized','Position',[.52 row1 .12 .05], ...
    'String','重置视角','Callback',@(~,~)resetView());
status = uicontrol(fig,'Style','text','Units','normalized','Position',[.52 row2 .46 .04], ...
    'BackgroundColor','w','HorizontalAlignment','left', ...
    'String',sprintf('文件 HU 范围 %.0f ～ %.0f。拖动旋转，滚轮缩放。',range));

r = rotate3d(fig);
r.ActionPostCallback = @(~,~)camlight(light,'headlight');
r.Enable = 'on';
redraw();

    function label(pos,txt)
        uicontrol(fig,'Style','text','Units','normalized','Position',pos, ...
            'String',txt,'BackgroundColor','w','HorizontalAlignment','right');
    end

    function resetView()
        view(ax,3); camlight(light,'headlight');
    end

    function redraw()
        thr = str2double(thrBox.String);
        low = str2double(lowBox.String); high = str2double(highBox.String);
        if ~isfinite(thr) || ~isfinite(low) || ~isfinite(high) || low>=high
            status.String = '请输入有效数字，且颜色范围下限要小于上限。';
            return;
        end
        step = stepMenu.Value;
        status.String = '正在重画...'; drawnow;
        S = V(1:step:end,1:step:end,1:step:end);
        B = single(S>=thr);                  % NaN >= thr is false
        if smoothBox.Value, B = smooth3(B,'box',3); end
        fv = isosurface(B,0.5);
        if isempty(fv.vertices)
            status.String = sprintf('阈值 %.0f HU 以上没有体素，请调低阈值。',thr);
            return;
        end
        if colorBox.Value
            % Surface points sit on the bone/NaN border; take the nearby bone HU.
            H = S; H(isnan(H)) = 0;
            c = isocolors(imdilate(H,ones(3,3,3)),fv.vertices);
        end
        fv.vertices = ((fv.vertices(:,[2 1 3])-1)*step)*D.' + o.';

        [az,el] = view(ax);
        firstDraw = isempty(surfaceHandle);
        delete(surfaceHandle);
        if colorBox.Value
            surfaceHandle = patch(ax,fv,'FaceVertexCData',c,'FaceColor','interp','EdgeColor','none');
            colormap(ax,jet); colorbar(ax); caxis(ax,[low high]);
        else
            surfaceHandle = patch(ax,fv,'FaceColor',[0.89 0.86 0.80],'EdgeColor','none', ...
                'AmbientStrength',0.4,'DiffuseStrength',0.8,'SpecularStrength',0.2);
            colorbar(ax,'off');
        end
        lighting(ax,'gouraud');
        if ~firstDraw, view(ax,az,el); end
        camlight(light,'headlight');
        title(ax,sprintf('%s | 阈值 %.0f HU | step %d',f,thr,step),'Interpreter','none');
        status.String = sprintf('文件 HU 范围 %.0f ～ %.0f；%d 个面。拖动旋转，滚轮缩放。', ...
            range,size(fv.faces,1));
    end
end
