function[i] = findClosestIndex(vector,goal)
    [~,i] = min(abs(vector-goal));
end