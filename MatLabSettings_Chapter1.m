% Settings
%   Adjust settings in here
%   They will be loaded in subfunctions as well

% ...

% IDvortex
SETTINGS.IDvortex.TroubleShooting=false; %change this to true if want the gamma1 and outline figures displayed
SETTINGS.IDvortex.xlim=[0 .009];
SETTINGS.IDvortex.ylim=[0 .009];
SETTINGS.IDvortex.mute=true;
SETTINGS.IDvortex.quick=true; % quick mode: don't try other AA sizes
SETTINGS.IDvortex.LocThreshold = 0.85; % should be 0.95 according to Grafiteaux

%% Troubleshooting - delete % to unlock code
% %heatmap of vortexcores and plots where they have been ided in VortexLoc
% figure;
% imagesc(Gamma1); colorbar; title('Gamma1 Field with Selected Peaks');
% hold on;
% [y_idx, x_idx] = ind2sub(size(Gamma1), vl);
% plot(x_idx, y_idx, 'ro');  % Mark found vortex locations

%%
%figure; histogram(Gamma1(:), 100); title('Gamma1 Distribution');
%xlabel('Gamma1'); ylabel('Count');
%% heatmap of where your LocThreshold is and the cores being ided by it
% threshold_vis = 0.90;
% threshold_vis2 = -0.90
% [yy, xx] = find(Gamma1 > threshold_vis | Gamma1 < threshold_vis2);
% figure; imagesc(Gamma1); colorbar;
% hold on; plot(xx, yy, 'go'); title(['Gamma1 > ' num2str(threshold_vis)]);
