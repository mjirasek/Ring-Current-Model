function [sign_factor,reference_value,reference_point] = ...
    RCM_sign_reference(M_spec,Ax,Ay,Az)
% Sign reference from the scalar RCGF at the RCM path centre.

start_points = M_spec(:,2:4);
end_points = M_spec(:,5:7);
mid_points = 0.5*(start_points+end_points);
lengths = sqrt(sum((end_points-start_points).^2,2));
weights = abs(M_spec(:,1)).*lengths;

if sum(weights) > 0
    reference_point = sum(mid_points.*weights,1)/sum(weights);
else
    reference_point = mean(mid_points,1);
end

x = reference_point(1);
y = reference_point(2);
z = reference_point(3);
Bx = 0;
By = 0;
Bz = 0;

for j = 1:size(M_spec,1)
    a1 = M_spec(j,5)-M_spec(j,2);
    a2 = M_spec(j,2);
    b1 = M_spec(j,6)-M_spec(j,3);
    b2 = M_spec(j,3);
    c1 = M_spec(j,7)-M_spec(j,4);
    c2 = M_spec(j,4);
    weight = M_spec(j,1);

    [Bxt,Byt,Bzt] = unit3d(a1,a2,b1,b2,c1,c2,1,x,y,z);
    [Bxb,Byb,Bzb] = unit3d(a1,a2,b1,b2,c1,c2,0,x,y,z);

    Bx = Bx + weight*(Bxt-Bxb);
    By = By + weight*(Byt-Byb);
    Bz = Bz + weight*(Bzt-Bzb);
end

reference_value = (Ax*Bx+Ay*By+Az*Bz)/3;
sign_factor = 1;
if reference_value < 0
    sign_factor = -1;
end
end
