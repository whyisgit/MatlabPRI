% MATLAB版 roundn
% 用途：按指定位数进行十进制舍入（仿照原项目 C++ 的 roundn）
% 映射：SignalSorting/include/SignalSorting/utilities.hpp:122
% 典型使用位置：
%   - 脉宽集合：SignalSorting/src/prianalysis.cpp:89
%   - 载频集合：SignalSorting/src/prianalysis.cpp:90
%   - 抖动舍入：SignalSorting/src/prianalysis.cpp:194
%   - 特征分箱：SignalSorting/src/utilities.cpp:52-53, 200, 225, 250-264
function y = roundn(x,n)
f = 10.^(-n);
y = round(x.*f)./f;
