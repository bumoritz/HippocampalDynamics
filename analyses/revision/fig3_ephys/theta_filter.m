function x_theta = theta_filter(x, fs)
%THETA_FILTER Apply the original zero-phase 4–8 Hz Butterworth filter.

    if nargin < 2
        error('Usage: x_theta = theta_filter(x, fs)');
    end

    if size(x, 2) > 1 && size(x, 1) == 1
        x = x';
    end

    low_cutoff  = 4;
    high_cutoff = 8;
    filter_order = 4;  % 4?Butterworth???

    [b, a] = butter(filter_order, [low_cutoff, high_cutoff] / (fs / 2), 'bandpass');

    x_theta = filtfilt(b, a, double(x));

end
