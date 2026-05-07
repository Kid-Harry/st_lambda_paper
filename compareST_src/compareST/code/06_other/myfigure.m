function H = myfigure(varargin)
%MYFIGURE Create figure window and set a figure mode.
%
%   MYFIGURE(hf, figurewidth, fontsize, linewidth);
%   MYFIGURE(hf, figurewidth, fontsize);
%   MYFIGURE(hf, figurewidth, linewidth);
%   MYFIGURE(figurewidth, fontsize); if figurewidth <=7 or >=35, gcf = figurewidth and figurewidth = fontsize.
%   MYFIGURE(figurewidth, linewidth);  % fontsize=figurewidth
%   MYFIGURE(hf);  makes hf the current figure
%                  "figurewidth" and "fontsize" is set to default.   figurewidth = 12 and fontsize = 12
%                  if hf==0, the figure is docked. if hf<0, figure(|hf|) will be docked.
%   MYFIGURE; by itself, creates a new figure window.
%   MYFIGURE(...,'figwidth',figurewidth,'fontsize',fontsize,'linewidth',linewidth,'axeslinewidth',axeslinewidth,'axescolor',axescolor);
%   H = MYFIGURE(...);   with output arguments returns a handle in H.
%
%   if eps figure is required, using MYFIGURE(8,8) is OK..
%
%   See also colorblack, figure.

%   Copyright 2007 by Shefeng Yan
%   Institute of Acoustics, Chinese Academy of Sciences
%   Date: 18-Jan-2007

[reg,prop]=parseparams(varargin);
nargs=length(reg);
hf=[];figurewidth=[];fontsize=[];linewidth=[];fontname='';isdock=0;alinewidth=[];
switch nargs
    case 1  % varargin: hf
        hf=reg{1};
        
    case 2  % varargin: figurewidth,fontsize
        [figurewidth,fontsize]=deal(reg{1:2});
        if fontsize<=3    % varargin: figurewidth,linewidth
            linewidth=fontsize;
            fontsize=figurewidth;
        end;
        if figurewidth>=35 || figurewidth<=6  % varargin: hf,figurewidth
            hf=figurewidth;
            figurewidth=fontsize;
        end;
    case 3  % varargin: hf,figurewidth,fontsize
        [hf,figurewidth,fontsize]=deal(reg{1:3});
        if fontsize<=3    % varargin: hf,figurewidth,linewidth
            linewidth=fontsize;
            fontsize=figurewidth;
        end;
    case 4  % varargin: hf,figurewidth,fontsize,linewidth
        [hf,figurewidth,fontsize,linewidth]=deal(reg{1:4});
end;

usedip=zeros(1,length(prop));
for ip=1:2:length(prop)
    property=prop{ip};
    valu=prop{ip+1};
    if strcmpi(property,'figwidth')
        figurewidth=valu;
        usedip(ip)=1;usedip(ip+1)=1;
    end;
    if strcmpi(property,'fontsize')
        fontsize=valu;
        usedip(ip)=1;usedip(ip+1)=1;
    end;
    if strcmpi(property,'linewidth')
        linewidth=valu;
        usedip(ip)=1;usedip(ip+1)=1;
    end;
    if strcmpi(property,'axeslinewidth')
        alinewidth=valu;
        usedip(ip)=1;usedip(ip+1)=1;
    end;
    if strcmpi(property,'fontname')
        fontname=valu;
        usedip(ip)=1;usedip(ip+1)=1;
    end;
end;
prop=prop(usedip==0);
if isempty(fontname),fontname='times';end;

if isempty(hf),hf=nan;end;
newfig=0;
if isnan(hf)
    hf=figure(prop{:});
    newfig=1;
elseif hf==0
    hf=figure(prop{:});set(hf,'windowstyle','docked');
    newfig=1;
else
    if hf<0,hf=-hf;isdock=1;end;
    if ~any(get(0,'Children')==hf)
        newfig=1;
    end;
    figure(hf);
    if ~isempty(prop);set(gcf,prop{:});end;
    if isdock,set(hf,'windowstyle','docked');end;
    if ~isempty(get(gcf,'Children'))
        hold on;
    end;
end;

if newfig
    if isempty(figurewidth)
        if ispc
            figurewidth=12;
        elseif ismac
            figurewidth=18;
        end;
    end;
    if isempty(fontsize)
        fontsize=figurewidth;
    end;
    if isempty(linewidth)
        if figurewidth<12
            linewidth=1;
        else
            linewidth=1.5;
        end;
    end;
    if isempty(alinewidth),alinewidth=0.5*ceil(linewidth);end;
    
    thisunit=get(gcf,'Units');
    set(gcf,'Units','centimeters');
    if figurewidth && ~strcmpi(get(gcf,'windowstyle'),'docked');
        position_old=get(gcf,'Position');
        oldbottomcenter=position_old(1)+position_old(3)/2;
        position_new=position_old;
        position_new(1)=oldbottomcenter-figurewidth/2;
        position_new(3)=figurewidth;
        position_new(4)=figurewidth*0.75;
        position_new(2)=min(position_new(2),position_old(2)+position_old(4)-position_new(4));
        set(gcf,'Position',position_new);
    end;
    set(gcf,'Units',thisunit);
        set(gcf,'DefaultAxesColorOrder',mycolor(1:8));
        % set(gcf,'DefaultAxesLineStyleOrder', '-|--|:|-.');
        % set(gcf,'DefaultAxesLineStyleOrder', '-|--|:|-.|-*|--o|:d|-.s');
    if fontsize
        set(gcf,'DefaultTextFontSize', fontsize,'DefaultAxesFontSize', fontsize);
    end;
    set(gcf,'DefaultTextFontName',fontname);
    set(gcf,'DefaultAxesFontName',fontname);
    set(gcf,'DefaultLineLineWidth',linewidth);
    set(gcf,'DefaultAxeslinewidth',alinewidth);
    set(gcf,'DefaultAxesColor', 'none');    
    set(gcf,'color','w');
else
    if ~isempty(figurewidth)
        thisunit=get(gcf,'Units');
        set(gcf,'Units','centimeters');
        if figurewidth && ~strcmpi(get(gcf,'windowstyle'),'docked');
            position_old=get(gcf,'Position');
            oldbottomcenter=position_old(1)+position_old(3)/2;
            position_new=position_old;
            position_new(1)=oldbottomcenter-figurewidth/2;
            position_new(3)=figurewidth;
            position_new(4)=figurewidth*0.75;
            position_new(2)=min(position_new(2),position_old(2)+position_old(4)-position_new(4));
            set(gcf,'Position',position_new);
        end;
        set(gcf,'Units',thisunit);
    end;
    if ~isempty(fontsize)
        set(gcf,'DefaultTextFontSize', fontsize,'DefaultAxesFontSize', fontsize);
        axeshandle=get(gcf,'children');
        for ind=1:length(axeshandle)
            ah=axeshandle(ind);
            set(ah,'fontsize',fontsize);
            set(get(ah,'xlabel'),'fontsize',fontsize);
            set(get(ah,'ylabel'),'fontsize',fontsize);
            set(get(ah,'zlabel'),'fontsize',fontsize);
            set(get(ah,'title'),'fontsize',fontsize);
            set(findobj(ah,'type','text'),'fontsize',fontsize);
        end;

    end;
    if ~isempty(fontname)
        set(gcf,'DefaultTextFontName',fontname);
        set(gcf,'DefaultAxesFontName',fontname);
        
        axeshandle=get(gcf,'children');
        for ind=1:length(axeshandle)
            ah=axeshandle(ind);
            set(ah,'FontName',fontname);
            set(get(ah,'xlabel'),'FontName',fontname);
            set(get(ah,'ylabel'),'FontName',fontname);
            set(get(ah,'zlabel'),'FontName',fontname);
            set(get(ah,'title'),'FontName',fontname);
            set(findobj(ah,'type','text'),'fontname',fontname);
        end;
    end;
    if ~isempty(linewidth)
        linehandle=findobj(gca,'type','line');
        set(linehandle,'linewidth',linewidth);
        set(gcf,'DefaultLineLineWidth',linewidth);
    end;
    if ~isempty(alinewidth)
        set(gca,'LineWidth',alinewidth);
        set(gcf,'DefaultAxeslinewidth',alinewidth);
    end;
end;
if nargout>0, H = hf; end;
