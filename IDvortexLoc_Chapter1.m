function [ xLoc, yLoc, numrotation]=IDvortexLoc_Chapter1(x,y,Vx,Vy)

% IDvortex location finder
% Detects a vortex location in Vx and Vy avg velocity fields
%   supply:
%       x,y coordinate vectors (mm) and Vx and Vy fields (m/s)
%   returns:
%       vortex position in true coordinates (e.g. mm) as opposed to
%       position in the vector.

% Based on the paper
% Combining PIV, POD and vortex identification algorithms for the study of
% unsteady turbulent swirling flows
% Laurent Graftieaux, Marc Michard and Nathalie Grosjean
% Ecole Centrale de Lyon

% Version #: 1.3, 2015-11-25
% sebastian@email.arizona.edu

%% Settings
MatLabSettings_Chapter1

% TroubleShooting
% Plot the Gamma1 field. Good to check if the found vortex is clearly
% visible and the only one.
% Displaying qualifying locations
% In general: qualifying locations should be few / in a small area.

% Avg area side: n i
%s an odd number
% default is 11, sometimes as high as 21 was necessary
n=3;

if SETTINGS.IDvortex.TroubleShooting==true
    SETTINGS.IDvortex.mute=false;
end

%% Calculations


done=false;
while done==false
    side = (n-1)/2;
    Gamma1=0*Vx;
    for thisx=(side+1):length(x)-(side+1)
        for thisy=(side+1):length(y)-(side+1)
            if ~(Vx(thisy,thisx)==0 && Vy(thisy,thisx)==0) % == 0 where img cropped
                CenterLocation = [x(thisx) y(thisy)];
                m=1;
                s=zeros(1,(n*n)-1);
                for AAx=thisx-side:thisx+side
                    for AAy=thisy-side:thisy+side
                        if ~(AAx==thisx && AAy==thisy)
                            mLocation = [x(AAx) y(AAy)];
                            P = CenterLocation-mLocation;
                            U = [Vx(AAy,AAx) Vy(AAy,AAx)];
                            s(m)=(P(1)*U(2)-P(2)*U(1)) / (norm(P)*norm(U));
                            m=m+1;
                        end
                    end
                end
                Gamma1(thisy,thisx)=mean(s);
            end
        end
    end
    
    [xMesh, yMesh] = meshgrid(x,y);

    
    
    if SETTINGS.IDvortex.TroubleShooting==true
        figure('name',['Gamma1 field, n=' num2str(n)]); surf(xMesh,yMesh,Gamma1);
        xlabel('x (mm)'); ylabel('y (mm)')
        if isfield(SETTINGS.IDvortex,'xlim')
            xlim(SETTINGS.IDvortex.xlim)
        end
        if isfield(SETTINGS.IDvortex,'ylim')
            ylim(SETTINGS.IDvortex.ylim)
        end
    end
    
    % Find all Gamma1>0.95:
    t=SETTINGS.IDvortex.LocThreshold;
    vl = find(abs(Gamma1)>t);
    if isempty(vl)
        disp(['IDvortexLoc: No Gamma1>' num2str(t) ' found. Trying Gamma1>' num2str(t-0.05)])
        t=t-0.05;
        vl = find(abs(Gamma1)>t);
    end

       
            % --- Connected-component vortex identification ---
BW = abs(Gamma1) > t;          % thresholded Gamma1
CC = bwconncomp(BW);           % find contiguous regions

if CC.NumObjects == 0
    % no vortex found
    xLoc = NaN;
    yLoc = NaN;
    numrotation = NaN;
    done = true;
    return
end

xLoc = zeros(1, CC.NumObjects);
yLoc = zeros(1, CC.NumObjects);
numrotation = zeros(1, CC.NumObjects);

for k = 1:CC.NumObjects
    idx = CC.PixelIdxList{k};

    % strongest Gamma1 inside this vortex region
    [~, m] = max(abs(Gamma1(idx)));
    peakIdx = idx(m);

    [row, col] = ind2sub(size(Gamma1), peakIdx);

    xLoc(k) = x(col);
    yLoc(k) = y(row);

    if Gamma1(peakIdx) > 0
        numrotation(k) = -1;
    else
        numrotation(k) = 1;
    end
end

%Troubleshooting, plotting identified gamma 1 peaks
    % figure;
    % imagesc(x, y, Gamma1);
    % set(gca, 'YDir', 'normal');
    % axis equal tight;
    % colorbar;
    % hold on;
    % 
    % plot(xLoc, yLoc, 'rx', ...
    %     'MarkerSize', 12, ...
    %     'LineWidth', 2);
    % 
    % title('Gamma1 field with detected vortex cores');
    % xlabel('x (mm)');
    % ylabel('y (mm)');



done = true;


        end
    end

