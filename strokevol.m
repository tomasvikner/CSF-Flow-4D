function SV_metrics = strokevol(WF, HR)
    % STROKEVOL Calculates Stroke Volume from a WF struct and Heart Rate
    % Inputs:
    %   WF - struct saved from the GUI (contains WF.flow, WF.PC1)
    %   HR - Heart rate in beats per minute (bpm)
    
    % Ensure flow and pc1 are vertical columns of numbers
    flow_rate = WF.flow(:); % This is in ml/s
    pc1 = WF.PC1(:); 
    num_frames = length(flow_rate);
    
    % 1. Calculate time step (dt)
    % duration of one cardiac cycle in seconds = 60 / HR
    cycle_duration = 60 / HR; 
    dt = cycle_duration / num_frames; % seconds per frame
    
    % 2. Use PC1 to correct arbitrary phase/sign inversions from MRI
    % PCA arbitrarily assigns a positive or negative sign. 
    % We ensure the main flow matches the principal component's direction.
    if corr(flow_rate, pc1) < 0
        pc1 = -pc1; % Flip PC1 so it aligns positively with flow
    end
    
    % 3. Calculate Stroke Volumes (integration over time)
    % We separate the fluid moving forward from the fluid moving backward
    forward_flow = flow_rate(flow_rate > 0);
    reverse_flow = flow_rate(flow_rate < 0);
    
    % Integrate (Sum * dt) to get Volume in mL 
    forward_SV = sum(forward_flow) * dt;
    reverse_SV = sum(reverse_flow) * dt; 
    net_SV     = sum(flow_rate) * dt;
    
    % For CSF (Brain fluid), stroke volume is usually reported as Oscillatory SV:
    oscillatory_SV = (abs(forward_SV) + abs(reverse_SV)) / 2;
    
    % Save metrics into output structure to hand back to the main script
    SV_metrics.forward = forward_SV;
    SV_metrics.reverse = reverse_SV;
    SV_metrics.net = net_SV;
    SV_metrics.oscillatory = oscillatory_SV;
    SV_metrics.dt = dt;
end