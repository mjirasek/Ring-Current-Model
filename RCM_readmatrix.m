function data = RCM_readmatrix(filename)
data = readmatrix(filename);
data(isnan(data)) = 0;
end
