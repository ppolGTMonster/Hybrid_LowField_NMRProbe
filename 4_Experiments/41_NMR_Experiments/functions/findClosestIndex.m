function[i] = findClosestIndex(vector,goal)
% find closest position in vector to wanted goal value and return the index

[~,i] = min(abs(vector-goal));
end