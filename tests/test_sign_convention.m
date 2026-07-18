function tests = test_sign_convention
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
repo_dir = fileparts(fileparts(mfilename('fullpath')));
addpath(repo_dir);
testCase.TestData.repo_dir = repo_dir;
end

function testExtraMspecOutputDoesNotChangeRcgfComponents(testCase)
repo_dir = testCase.TestData.repo_dir;
xyz = read_xyz_coords(fullfile(repo_dir,'example_porphyrin.xyz'));
conn = readmatrix(fullfile(repo_dir,'example_porphyrin_connectivity.csv'));
idx = readmatrix(fullfile(repo_dir,'example_porphyrin_atom_numbers.csv'));
idx(isnan(idx)) = 0;

[x1,y1,z1] = RCM(xyz,conn,idx,0.7);
[x2,y2,z2,M_spec] = RCM(xyz,conn,idx,0.7);

verifyEqual(testCase,x2,x1);
verifyEqual(testCase,y2,y1);
verifyEqual(testCase,z2,z1);
verifySize(testCase,M_spec,[2*size(conn,1),7]);
end

function testPathCentreReferenceDetectsReversedCurrent(testCase)
M_spec = [ ...
    1  1  0  0   0  1  0; ...
    1  0  1  0  -1  0  0; ...
    1 -1  0  0   0 -1  0; ...
    1  0 -1  0   1  0  0];

[sign_factor,reference_value] = RCM_sign_reference(M_spec,0,0,1);
[reverse_sign,reverse_value] = RCM_sign_reference( ...
    [M_spec(:,1),M_spec(:,5:7),M_spec(:,2:4)],0,0,1);

verifyGreaterThan(testCase,reference_value,0);
verifyLessThan(testCase,reverse_value,0);
verifyEqual(testCase,sign_factor,1);
verifyEqual(testCase,reverse_sign,-1);
end

function testReadmatrixCompatibilityConvertsBlanksToZero(testCase)
repo_dir = testCase.TestData.repo_dir;
idx = readmatrix(fullfile(repo_dir,'example_porphyrin_atom_numbers.csv'));
idx(isnan(idx)) = 0;

verifyEqual(testCase,idx(7,1),0);
verifyEqual(testCase,idx(7,2),0);
verifyEqual(testCase,idx(7,3),24);
end

function xyz = read_xyz_coords(filename)
raw = readcell(filename,'FileType','text');
xyz = cell2mat(raw(3:end,2:4));
end
