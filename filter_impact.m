clear
clc
tic                                                 
%% %%%%%%%%%%%% (c)2026, Ahmed Aldohbeyb  %%%%%%%%%%%%%%
%%%%%%%%%%% 
load(" ")                                           % load the raw data (V in mV and t in ms)
min_time_bwn_APs = 8;                               % minimum time separating two APs to better separate each AP
V = Vr;                                             % Vr is the membrane potential recording (raw data) (mV) 
dt =t(2)-t(1);                                      % time step from raw data
dt_spline = 1e-3;                                   % time step (for interpolation) in ms    
ts = 0:dt_spline:min_time_bwn_APs;                  % time vector for each AP
L = floor(0.5*min_time_bwn_APs/dt);                 % length time vector for the interpolated data ms 
[pks,locs_V] = findpeaks(V,'MinPeakHeight'...
   ,0,'MinPeakDistance',round(min_time_bwn_APs/dt)); % find the APs peaks index
N = length(pks);                                   % number of APs in a one spike train 
    %% separate each AP (raw data)
    for j=1:N
        E(:,j)= V(locs_V(j)-L:locs_V(j)+L);          % separate each AP by "L" ms before & after the peak
    end
    te = t(1:length(E(:,1)));                        % time vector for E (each AP "raw")
    %% Interpolate each AP and its derivatives, choose the smoothing method and window size  
    W = 200;                                        % window size 
    for j=1:N
        Vss(:,j)= spline(te,E(:,j),ts) ;              % spline fit for E (mV) 
        Vs(:,j)=smoothdata(Vss(:,j),'movmean',W);      % smooth the AP trace after the interpolation
        dVs(:,j)=diff(Vs(:,j))/dt_spline; 
        d2Vs(:,j)=diff(Vs(:,j),2)/dt_spline^2;
    end 
    targeted_dV = 25;                    % The selected dV/dt value (criterion level) for phase slope 
    [MV MVI] =max(Vs);                   % Find the spikes peaks and indices
    for j =1:N
        U_limit(j) = MVI(j) + round(2/dt_spline); 
        L_limit(j) = MVI(j) - round(2/dt_spline); 
        [MAX(j) MaxIndex(j)]= max(d2Vs(L_limit(j):U_limit(j),j));          % Find the max d^2V/dt^2 within the chosen limit 
        Norm_d2V(:,j) = (d2Vs(L_limit(j):U_limit(j),j)./MAX(j));           % Normalized d^2V/dt^2 to
    end
    T_norm = ts(1:length(Norm_d2V));                                       % Time corresponds to d^2V/dt^2 selected portion
    for j= 1:N
        FW(j)=1./fwhm(T_norm,Norm_d2V(:,j));                                           % AP rapidity (IFWd2, 1/ms)
        dV_ind=find(dVs(:,j)>=targeted_dV,1,'first');                                  % find the index where dV/dt >= criterion level 
        PS(j) = (dVs(dV_ind+1,j)-dVs(dV_ind-1,j))/(Vs(dV_ind+1,j)-Vs(dV_ind-1,j));     % AP rapidity (Phase Slope,  1/ms)
        Thrshold(j) = Vs(dV_ind,j);                                                    % AP threshold (mV)
        V_Thr_to_peak = (Vs(:,j)-Thrshold(j));                                         % AP trace from the threshold potential 
        AP_A(j) = max(V_Thr_to_peak);                                                  % AP amplitude (mV)
        AP_W(j)= fwhm(ts(),V_Thr_to_peak);                                             % AP width (ms)
    end
   toc
