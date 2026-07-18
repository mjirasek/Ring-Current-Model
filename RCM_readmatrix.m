function data = RCM_readmatrix(filename,blank_to_zero)
if nargin < 2
    blank_to_zero = false;
end
data = readmatrix(filename);
if blank_to_zero
    data(isnan(data)) = 0;
end
end
