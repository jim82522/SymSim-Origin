function r = rotate_vector2D(v,theta)
%% ROTATE_VECTOR2D Rotate a 2D vector a given degree theta
r = [cos(theta) -sin(theta); sin(theta) cos(theta)]*v;
end